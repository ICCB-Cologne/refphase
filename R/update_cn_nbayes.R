#' Update the copy number in a region
#'
#' @param train_segs Which samples to train the classifier on (self = the same
#' sample that the segment we are updating is on, cross = same as self but also
#' include segments overlapping the segment we are updating in all other
#' samples, all = use all segments)
#' @importFrom e1071 naiveBayes
update_cn_nbayes <- function(sample_idx, seg_idx, segs, snps, samples, has_ai, train_segs = "self") {
  samp_snps <- snps[[sample_idx]]
  samp_segs_orig <- segs[[sample_idx]]
  seg_to_correct <- samp_segs_orig[seg_idx]

  # Filtered sample segments, removing the segment that we are updating
  samp_segs <- samp_segs_orig[-seg_idx]

  samp_segs <- per_segment_baf_logr(samp_segs, samp_snps)

  # Generate a distribution of BAFs and logrs that have the same AI status as
  # the phasing data indicates
  samp_segs_ai <- mcols(samp_segs)$cn_a != mcols(samp_segs)$cn_b

  # NA means that allelic imbalance could not confidently be determined
  if (is.na(has_ai)) {
    segs_to_fit <- samp_segs
  } else {
    segs_to_fit <- samp_segs[samp_segs_ai == has_ai]
  }
  segs_to_fit_cn <- paste0(mcols(segs_to_fit)$cn_a, "_", mcols(segs_to_fit)$cn_b)

  # If there is only one possible copy number, we return it immediately
  if (length(unique(segs_to_fit_cn)) == 1) {
    return(mcols(segs_to_fit)[1, c("cn_a", "cn_b")])
  }

  training_data <- NULL

  #  if (train_segs == "self") {
  for (seg_idx in seq_len(length(segs_to_fit))) {
    mean_baf <- mcols(segs_to_fit[seg_idx])$mean_baf
    mean_logr <- mcols(segs_to_fit[seg_idx])$mean_logr
    training_data <- rbind(training_data, data.frame(cn_class = segs_to_fit_cn[[seg_idx]], baf = mean_baf, logr = mean_logr))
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

      cn <- paste0(mcols(other_seg)$cn_a, "_", mcols(other_seg)$cn_b)
      ov <- findOverlaps(other_seg, other_snps)

      training_data <- rbind(training_data, data.frame(
        cn_class = cn,
        baf = abs(0.5 - mcols(other_snps[subjectHits(ov)])$baf),
        logr = mcols(other_snps[subjectHits(ov)])$logr
      ))
    }
  } else if (train_segs == "all") {
    # Include all data from segments in other samples (not just those that
    # overlap the segment we are trying to update)
    for (samp_id in seq_len(nrow(samples))) {
      if (samp_id == sample_idx) {
        next
      }
      other_snps <- snps[[samp_id]]
      other_seg <- segs[[samp_id]]
      other_seg_ai <- mcols(other_seg)$cn_a != mcols(other_seg)$cn_b

      # NA means that allelic imbalance could not confidently be determined
      if (is.na(has_ai)) {
        segs_to_fit <- other_seg
      } else {
        segs_to_fit <- other_seg[other_seg_ai == has_ai]
      }

      cn <- paste0(mcols(segs_to_fit)$cn_a, "_", mcols(segs_to_fit)$cn_b)
      ov <- findOverlaps(segs_to_fit, other_snps)

      training_data <- rbind(training_data, data.frame(
        cn_class = cn[queryHits(ov)],
        baf = 0.5 + abs(0.5 - mcols(other_snps[subjectHits(ov)])$baf),
        logr = mcols(other_snps[subjectHits(ov)])$logr
      ))
    }
  }

  message("training data:")
  print(training_data)

  message("has_ai: ", has_ai)
  message("training classes:")
  print(unique(training_data$cn_class))

  fit <- e1071::naiveBayes(cn_class ~ ., data = training_data)

  print(fit)

  mean_logr <- mean(mcols(samp_snps)$logr, na.rm = TRUE)

  # Just keep the phased positions
  samp_snps <- samp_snps[mcols(samp_snps)$phasing %in% c("a", "b")]

  a_mean <- mean(mcols(samp_snps[mcols(samp_snps)$phasing == "a"])$baf, na.rm = TRUE)
  b_mean <- mean(mcols(samp_snps[mcols(samp_snps)$phasing == "b"])$baf, na.rm = TRUE)
  mean_baf <- mean(c(0.5 + abs(0.5 - a_mean), 0.5 + abs(0.5 - b_mean)))

  # Eliminate the prior since it is completely overpowering
  fit$apriori[] <- 1

  # ov2 <- findOverlaps(seg_to_correct, samp_snps)
  # baf = mcols(samp_snps[subjectHits(ov2)])$baf),

  # test_data <- data.frame(
  #  baf = mcols(samp_snps[subjectHits(ov2)])$baf),
  #  logr = mcols(samp_snps[subjectHits(ov2)])$logr
  # )

  test_data <- data.frame(
    baf = mean_baf,
    logr = mean_logr
  )

  message("Test data:")
  print(test_data)

  # If there is only one possible copy number, we return it immediately
  if (nrow(na.omit(test_data)) < 1) {
    return(mcols(segs_to_fit)[1, c("cn_a", "cn_b")])
  }

  cn_classes <- stats::predict(fit, na.omit(test_data))
  predicted_cn_class <- names(which.max(table(cn_classes)))

  as.integer(strsplit(predicted_cn_class, "_")[[1]])
}
