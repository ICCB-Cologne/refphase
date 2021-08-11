#' Update the copy number in a region
#'
#' Estimates the new copy number for a region by training a classifier on other
#' segments and looking for the most similar BAF and logR.
#'
#' If we pass in has_ai, then we only consider copy numbers that have allelic
#' imbalance (has_ai = TRUE), or that are balanced (has_ai = FALSE). If has_ai
#' is NA, then we allow all copy numbers.
#'
#' @inheritParams update_cn
#' @param has_ai a logical scalar or NA. Whether we should only estimate copy
#'   numbers that have allelic imbalance (TRUE), are balanced (FALSE), or both
#'   (NA)
#' @param train_segs which segments to train the classifier on. "same" is
#'   segments from the same sample as the segment we are predicing the cn of,
#'   "cross" is idetical to "same", but also includes segments from other
#'   samples that directly overlap the region we are predicting, "all" is all
#'   segments from all samples
#' @importFrom e1071 naiveBayes
update_cn_nbayes <- function(sample_idx, seg_idx, segs, snps, samples, has_ai, train_segs = "cross") {
  allowed_variants <- c("same", "cross", "all")

  if (!train_segs %in% allowed_variants) {
    message("The cn_subtype has to be one of: ", paste(allowed_variants, sep = ", "), ". You specified: ", train_segs, ". Exiting.")
    quit(save = FALSE)
  }

  samp_snps <- snps[[sample_idx]]
  samp_segs_orig <- segs[[sample_idx]]
  seg_to_correct <- samp_segs_orig[seg_idx]

  # Filtered sample segments, removing the segment that we are updating
  samp_segs <- samp_segs_orig[-seg_idx]

  samp_segs <- per_segment_baf_logr(samp_segs, samp_snps)

  # Generate a distribution of BAFs and logrs that have the same ai status as
  # the phasing data indicates
  samp_segs_ai <- mcols(samp_segs)$cn_a != mcols(samp_segs)$cn_b

  # NA means that allelic imbalance could not confidently be determined
  if (is.na(has_ai)) {
    segs_to_fit <- samp_segs
  } else {
    segs_to_fit <- samp_segs[samp_segs_ai == has_ai]
  }

  cn_min <- pmin(mcols(segs_to_fit)$cn_a, mcols(segs_to_fit)$cn_b)
  cn_max <- pmax(mcols(segs_to_fit)$cn_a, mcols(segs_to_fit)$cn_b)
  segs_to_fit_cn <- paste0(cn_max, "_", cn_min)

  # If there is only one possible copy number, we return it immediately
  if (length(unique(segs_to_fit_cn)) == 1) {
    return(mcols(segs_to_fit)[1, c("cn_a", "cn_b")])
  }

  training_data <- NULL

  # Always add regions from the same sample to the training set
  for (s_idx in seq_len(length(segs_to_fit))) {
    mean_baf <- mcols(segs_to_fit[s_idx])$mean_baf
    mean_logr <- mcols(segs_to_fit[s_idx])$mean_logr
    training_data <- rbind(training_data, data.frame(cn_class = segs_to_fit_cn[[s_idx]], baf = mean_baf, logr = mean_logr))
  }

  if (train_segs == "cross") {
    # Include data from segments in other samples that overlap the segment we are
    # trying to update
    for (samp_id in seq_len(nrow(samples))) {
      if (samp_id == sample_idx) {
        next
      }

      other_snps <- snps[[samp_id]]
      other_seg <- segs[[samp_id]][seg_idx]

      cn_min <- pmin.int(mcols(other_seg)$cn_a, mcols(other_seg)$cn_b)
      cn_max <- pmax.int(mcols(other_seg)$cn_a, mcols(other_seg)$cn_b)
      cn <- paste0(cn_max, "_", cn_min)

      other_snps <- subsetByOverlaps(other_snps, other_seg)
      mean_logr <- mean(mcols(other_snps)$logr, na.rm = TRUE)

      # Since this is overlapping a region whose CN is being re-estimated, we
      # know that in all samples this region has been reference phased.
      # Therefore we use the phased BAFs:
      # Just keep the phased positions
      other_snps <- other_snps[mcols(other_snps)$phasing %in% c("a", "b")]
      a_mean <- mean(mcols(other_snps[mcols(other_snps)$phasing == "a"])$baf, na.rm = TRUE)
      b_mean <- mean(mcols(other_snps[mcols(other_snps)$phasing == "b"])$baf, na.rm = TRUE)
      mean_baf <- mean(c(0.5 + abs(0.5 - a_mean), 0.5 + abs(0.5 - b_mean)))

      training_data <- rbind(training_data, data.frame(cn_class = cn, baf = mean_baf, logr = mean_logr))
    }
  } else if (train_segs == "all") {
    # Include all data from segments in other samples (not just those that
    # overlap the segment we are trying to update)
    for (samp_id in seq_len(nrow(samples))) {
      # We already have data from this sample, skip it
      if (samp_id == sample_idx) {
        next
      }

      other_snps <- snps[[samp_id]]
      other_seg <- segs[[samp_id]]

      other_seg <- per_segment_baf_logr(other_seg, other_snps)
      other_seg_ai <- mcols(other_seg)$cn_a != mcols(other_seg)$cn_b

      # NA means that allelic imbalance could not confidently be determined
      if (is.na(has_ai)) {
        segs_to_fit <- other_seg
      } else {
        segs_to_fit <- other_seg[other_seg_ai == has_ai]
      }

      cn_min <- pmin.int(mcols(segs_to_fit)$cn_a, mcols(segs_to_fit)$cn_b)
      cn_max <- pmax.int(mcols(segs_to_fit)$cn_a, mcols(segs_to_fit)$cn_b)
      cn <- paste0(cn_max, "_", cn_min)
      # cn <- paste0(mcols(segs_to_fit)$cn_a, "_", mcols(segs_to_fit)$cn_b)

      training_data <- rbind(training_data, data.frame(
        cn_class = cn,
        baf = mcols(segs_to_fit)$mean_baf,
        logr = mcols(segs_to_fit)$mean_logr
      ))
    }
  }

  fit <- e1071::naiveBayes(cn_class ~ ., data = training_data)

  # Now we prepare the test data
  snps_to_correct <- subsetByOverlaps(snps[[sample_idx]], seg_to_correct)

  mean_logr <- mean(mcols(snps_to_correct)$logr, na.rm = TRUE)

  # Just keep the phased positions
  snps_to_correct_phased <- samp_snps[mcols(snps_to_correct)$phasing %in% c("a", "b")]

  a_mean <- mean(mcols(snps_to_correct_phased[mcols(snps_to_correct_phased)$phasing == "a"])$baf, na.rm = TRUE)
  b_mean <- mean(mcols(snps_to_correct_phased[mcols(snps_to_correct_phased)$phasing == "b"])$baf, na.rm = TRUE)
  mean_baf <- mean(c(0.5 + abs(0.5 - a_mean), 0.5 + abs(0.5 - b_mean)))

  # Eliminate the prior since it is completely overpowering
  fit$apriori[] <- 1 / length(fit$apriori)

  test_data <- data.frame(
    baf = mean_baf,
    logr = mean_logr
  )

  # If there is only one possible copy number, we return it immediately
  if (nrow(na.omit(test_data)) < 1) {
    return(mcols(segs_to_fit)[1, c("cn_a", "cn_b")])
  }

  cn_classes <- stats::predict(fit, as.data.frame(na.omit(test_data)))
  predicted_cn_class <- names(which.max(table(cn_classes)))

  as.integer(strsplit(predicted_cn_class, "_")[[1]])
}
