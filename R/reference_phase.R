#' Identify a reference sample for reference phasing
#'
#' Tries to identify the best reference sample for each segment that we are
#' going to phase. Depending on the input data and parameters, this will either
#' return a GRanges object with all segments in the input joint segmentation
#' (all segments will be reference phased), or just a subset of ranges (only
#' some regions will be reference phased).
#'
#' @param segs GRangesList with segmentations for each sample
#' @param snps list of GPos objects, one for each sample
#' @param needs_input_ai a logical scalar. If TRUE we only reference phase the
#'   segments that have allelic imbalance in the input segmentation. If FALSE
#'   we identify a reference sample in all segments.
#' @return GRanges object with only the regions that will be reference phased,
#'   and the reference sample's index as metadata to each segment
identify_reference <- function(segs, snps, needs_input_ai = TRUE) {
  message("Identifying reference samples for each phaseable segment.")

  seg_with_ref <- segs[[1]]
  mcols(seg_with_ref) <- NA

  # Calculate the mean BAF for all segments of all samples
  for (samp_id in names(snps)) {
    segs[[samp_id]] <- per_segment_baf_logr(segs[[samp_id]], snps[[samp_id]])
  }

  # For each segment, first select all regions with known ai from the input
  # segmentation
  mean_baf <- sapply(segs, function(seg) {
    mcols(seg)$mean_baf
  })
  # Edge case of only a single segment, mainly for testing.
  if (!is.matrix(mean_baf)) {
    mean_baf <- t(as.matrix(mean_baf))
  }

  # For each segment, first select all regions with known ai from the input
  # segmentation
  cn_ratio <- sapply(segs, function(seg) {
    cn <- GenomicRanges::mcols(seg)
    cn$cn_major / (cn$cn_major + cn$cn_minor)
  })
  # Edge case of only a single segment, mainly for testing.
  if (!is.matrix(cn_ratio)) {
    cn_ratio <- t(as.matrix(cn_ratio))
  }

  # Deal with 0-0 regions specially
  zero_regions <- is.nan(cn_ratio)
  cn_ratio[zero_regions] <- 0.5
  mean_baf[zero_regions] <- -Inf

  # Remove segments where no sample has ai in the input segmentation
  if (needs_input_ai) {
    has_ai <- apply(cn_ratio != 0.5, 1, any)
    # Avoid choosing samples that are balanced
    mean_baf[cn_ratio == 0.5] <- -Inf
    # Completely remove segments that only have balanced samples
    mean_baf <- mean_baf[has_ai, , drop = FALSE]
    seg_with_ref <- seg_with_ref[has_ai]
    cn_ratio <- cn_ratio[has_ai, , drop = FALSE]
  }

  max_mean_baf <- names(segs)[apply(mean_baf, 1, which.max)]

  mcols(seg_with_ref) <- data.frame(reference_idx = max_mean_baf, stringsAsFactors = FALSE)
  # Only return segments that have a reference
  seg_with_ref <- seg_with_ref[!is.na(mcols(seg_with_ref)$reference_idx)]

  seg_with_ref
}


#' Use the reference segments that are provided to phase SNPs in other samples
#'
#' @param ref_seg Single segmentation with the reference sample indicated in
#'   the metadata column "reference_idx"
#' @param snps Unphased SNPs
#' @param baf_threshold Threshold for calling a SNP on the a allele (>
#'   threshold) or b allele (<= threshold)
#' @return snps with additional phasing metadata column indicating "a", "b", or
#'   "none"
phase_snps <- function(ref_seg, snps, baf_threshold = 0.5) {
  # Initialize all SNPs to being unphased
  for (i in seq_along(snps)) {
    GenomicRanges::mcols(snps[[i]])$phasing <- "none"
  }

  new_phasing <- vector("list", length(snps))
  names(new_phasing) <- names(snps)
  for (samp_idx in names(snps)) {
    new_phasing[[samp_idx]] <- rep("none", times = length(snps[[samp_idx]]))
  }
  for (seg_idx in seq_len(length(ref_seg))) {
    seg <- ref_seg[seg_idx]
    reference_idx <- GenomicRanges::mcols(seg)$reference_idx

    ov <- GenomicRanges::findOverlaps(snps[[reference_idx]], seg)
    snp_idx <- S4Vectors::queryHits(ov)
    snp_idx_het <- snp_idx[GenomicRanges::mcols(snps[[reference_idx]][snp_idx])$germline_zygosity == "het"]
    ref_snps_in_seg <- snps[[reference_idx]][snp_idx_het]
    ref_baf <- GenomicRanges::mcols(ref_snps_in_seg)$baf
    # is_het <- GenomicRanges::mcols(snps[[reference_idx]][snp_idx][het_idx])$germline_zygosity == "het"

    if (is.na(baf_threshold)) {
      baf_threshold <- mean(ref_baf, na.rm = TRUE)
    }

    # Phase the reference segment
    cur_reference_phasing <- ifelse(ref_baf > baf_threshold, "a", "b")
    GenomicRanges::mcols(snps[[reference_idx]][snp_idx_het])$phasing <- 

    # Apply phasing to other samples
    for (cur_sample in names(snps)) {
      if (cur_sample == reference_idx) {
        new_phasing[[cur_sample]][snp_idx_het] <- cur_reference_phasing
      } else {
        ov <- GenomicRanges::findOverlaps(snps[[cur_sample]], ref_snps_in_seg)
        new_phasing[[cur_sample]][S4Vectors::queryHits(ov)] <- cur_reference_phasing[S4Vectors::subjectHits(ov)]
      }
      }
  }
  for (cur_sample in names(snps)) {
    GenomicRanges::mcols(snps[[cur_sample]])$phasing <- new_phasing[[cur_sample]]
  }

  snps
}


#' In reference phased regions, phase the copy numbers and change them where
#' necessary
#'
#' Also update copy numbers if necessary:
#' 1) region is originally called balanced but phasing shows allelic imbalance
#' 2) region is originally called unbalanced but phasing shows no allelic imbalance
#'
#' @param ref_seg GRanges with only the regions that will be reference phased,
#'   including the index of the reference sample
#' @param segs GRangesList with the joint segmentation for all samples
#' @param snps list with a GPos per sample, including baf, logr and
#'   germline_zygosity
#' @param samples Sample data spreadsheet including estimated purity and ploidy
#'   of each sample
#' @param cn_method Copy number re-estimation method to use
#' @param cn_subtype Variant of the copy number method to use
#' @param effect_size_threshold Minimum effect size before we call a region as
#'   having allelic imbalance, in additional to a dip test p-value < 0.05
#' @param reestimate_all Should the copy number be re-estimated for all samples
#'   that are reference phased, or only the ones where the input segmentation
#'   disagrees with the results of checking for ai in the phased SNPs? (default
#'   = TRUE, re-estimate all samples in each region that has a reference).
#' @param reestimate_reference_sample Try to re-estimate the reference segment
#'   itself
#' @param allow_negatives logical to indicate if negative copy number states allowed
#' @return GRangesList copy number segmentation with phased copy numbers "cn_a"
#'   and "cn_b"
#'
phase_cn <- function(ref_seg, segs, snps, samples, cn_method, cn_subtype,
                     effect_size_threshold = 0.7, reestimate_all = TRUE,
                     reestimate_reference_sample = TRUE, allow_negatives = FALSE) {
  logdebug("Using phased SNPs to update copy numbers and identify MSai events")
  # Default the phased copy numbers to the original CNs
  for (sample_idx in seq_along(segs)) {
    mcols(segs[[sample_idx]])$cn_a <- mcols(segs[[sample_idx]])$cn_major
    mcols(segs[[sample_idx]])$cn_b <- mcols(segs[[sample_idx]])$cn_minor

    # We don't need these anymore
    mcols(segs[[sample_idx]])$cn_major <- NULL
    mcols(segs[[sample_idx]])$cn_minor <- NULL
    # mcols(segs[[sample_idx]])$is_msai <- FALSE
    mcols(segs[[sample_idx]])$is_LOH <- FALSE
    mcols(segs[[sample_idx]])$mirrored_vs_ref <- FALSE
    mcols(segs[[sample_idx]])$any_ai <- FALSE
    mcols(segs[[sample_idx]])$diptest_pvalue <- NA
    mcols(segs[[sample_idx]])$ai_pvalue <- NA
    mcols(segs[[sample_idx]])$effect_size <- NA
    mcols(segs[[sample_idx]])$is_ai <- FALSE
    mcols(segs[[sample_idx]])$is_reference <- TRUE
    mcols(segs[[sample_idx]])$was_cn_updated <- FALSE
    mcols(segs[[sample_idx]])$heterozygous_SNP_number <- NA
    mcols(segs[[sample_idx]])$homozygous_SNP_number <- NA
  }

  # First figure out which segments we need to check (only those that were
  # reference phased)
  ov <- findOverlaps(ref_seg, segs[[1]])
  segs_to_check <- subjectHits(ov)
  reference_idx <- mcols(ref_seg)$reference_idx

  # Mark which sample was the reference
  # Todo not sure why we're using the double square brackets here? Change to single.
  for (i in seq_len(length(segs[[1]]))) {
    if (! i %in% segs_to_check) {
      mcols(segs[[reference_idx[[i]]]][segs_to_check[[i]]])$is_reference <- FALSE
    }
  }

  # Do dip test for all segments
  ntests <- length(snps) * length(segs[[1]])
  for (sample_idx in seq_along(snps)) {
    heterozygous_SNP_number <- rep(0, length(segs[[1]]))
    homozygous_SNP_number <- rep(0, length(segs[[1]]))
    diptest_pvalue <- rep(0, length(segs[[1]]))
    for (seg_idx in seq_along(segs[[sample_idx]])) {
      samp_seg <- segs[[sample_idx]][seg_idx]
      seg_snps <- subsetByOverlaps(snps[[sample_idx]], samp_seg)
      # Get the BAF and phasing at heterozygous positions
      is_het <- mcols(seg_snps)$germline_zygosity == "het"
      baf <- mcols(seg_snps[is_het])$baf

      dip_results <- check_dip(baf, ntests = ntests)
      diptest_pvalue[seg_idx] <- dip_results$pvalue

      # TODO: EC to move this code?
      # Store number of heterozygous SNPs for the segment
      heterozygous_SNP_number[seg_idx] <- sum(is_het)
      # Store number of homozygous SNPs for the segment
      homozygous_SNP_number[seg_idx] <- sum(!is_het)
    }
    mcols(segs[[sample_idx]])$heterozygous_SNP_number <- heterozygous_SNP_number
    mcols(segs[[sample_idx]])$homozygous_SNP_number <- homozygous_SNP_number
    mcols(segs[[sample_idx]])$diptest_pvalue <- diptest_pvalue
  }

  for (sample_idx in seq_along(snps)) {
    # message(paste0("Re-estimating copy number using phasing for ", , " of ", length(segs_to_check), " total segments\n"))
    any_ai_vals <- rep(FALSE, length(segs[[1]]))
    ai_pvalue_vals <- rep(NA, length(segs[[1]]))
    effect_size_vals <- rep(NA, length(segs[[1]]))
    is_ai_vals <- rep(FALSE, length(segs[[1]]))
    for (seg_idx in segs_to_check) {
      # Skip the reference itself
      # if (mcols(segs[[sample_idx]][seg_idx])$is_reference) #EC commented out 31 Oct 2020
      #  next #EC commented out 31 Oct 2020

      samp_seg <- segs[[sample_idx]][seg_idx]
      seg_snps <- subsetByOverlaps(snps[[sample_idx]], samp_seg)

      # Get the BAF and phasing at heterozygous positions
      is_het <- mcols(seg_snps)$germline_zygosity == "het"
      baf <- mcols(seg_snps[is_het])$baf
      phasing <- mcols(seg_snps[is_het])$phasing

      # Check for ai
      ai_phased <- check_ai(baf, phasing, ntests = ntests)
      ai_effect_size <- effect_size(baf, phasing)
      ai_and_effect <- !is.na(ai_phased$has_ai) & ai_phased$has_ai & abs(ai_effect_size) > effect_size_threshold
      ai_orig <- mcols(samp_seg)$cn_a != mcols(samp_seg)$cn_b

      # Save some information for later
      any_ai_vals[seg_idx] <- ai_phased$has_ai # EC changed from is_ai
      ai_pvalue_vals[seg_idx] <- ai_phased$pvalue
      effect_size_vals[seg_idx] <- ai_effect_size
      is_ai_vals[seg_idx] <- ai_and_effect # EC changed to this Dec 2020#Should we allow NA??

      # Don't do anything if we can't reasonably calculate an ai p-value
      if (!is.na(ai_phased$has_ai)) {
        if (!mcols(segs[[sample_idx]][seg_idx])$is_reference) { # EC added Dec 2020

          # If the original segmentation and the phased SNPs don't agree on whether
          # there is ai in this region, we need to re-estimate the copy numbers in
          # the region
          if (xor(ai_and_effect, ai_orig) | reestimate_all) {
            suggested_cn <- update_cn(sample_idx, seg_idx, segs, snps, samples, ai_and_effect, cn_method, cn_subtype, allow_negatives)
            if (suggested_cn[[1]] != mcols(samp_seg)$cn_a | suggested_cn[[2]] != mcols(samp_seg)$cn_b) {
              logdebug("-- Changing CN of segment:")
              logdebug(paste("  Segment:", seqnames(samp_seg), start(samp_seg), "-", end(samp_seg)))
              logdebug(paste0("  Old copy number: ", mcols(samp_seg)$cn_a, "/", mcols(samp_seg)$cn_b))
              logdebug(paste0("  New copy number: ", suggested_cn[[1]], "/", suggested_cn[[2]]))
              mcols(segs[[sample_idx]][seg_idx])$was_cn_updated <- TRUE
              mcols(segs[[sample_idx]][seg_idx])$cn_a <- suggested_cn[[1]]
              mcols(segs[[sample_idx]][seg_idx])$cn_b <- suggested_cn[[2]]
            }
          }
        }

        # using LOH calls to reassign additional allelic imbalance and MSAI
        # TODO: Do we want this outside the 'if we can't reasonably calculate an ai p-value' bracket?
        if (((round(mcols(segs[[sample_idx]][seg_idx])$cn_b) <= 0) & (round(mcols(segs[[sample_idx]][seg_idx])$cn_a) > 0)) |
            ((round(mcols(segs[[sample_idx]][seg_idx])$cn_a) <= 0) & (round(mcols(segs[[sample_idx]][seg_idx])$cn_b) > 0))) {
          ai_and_effect <- TRUE # consider changing this EC Feb2021
          mcols(segs[[sample_idx]][seg_idx])$is_ai <- TRUE
          mcols(segs[[sample_idx]][seg_idx])$is_LOH <- TRUE
        }

        if (!is.na(ai_phased$has_ai)) {
          if (ai_and_effect | reestimate_all) {
            is_bandswitch <- mean(baf[phasing == "a"]) < mean(baf[phasing == "b"])

            if (is_bandswitch) {
              # if (mcols(segs[[sample_idx]][seg_idx])$is_ai == TRUE) {
              mcols(segs[[sample_idx]][seg_idx])$mirrored_vs_ref <- TRUE
              # }#end  if (mcols(segs[[sample_idx]][seg_idx])$is_ai == TRUE) {
              if (mcols(segs[[sample_idx]][seg_idx])$cn_a > mcols(segs[[sample_idx]][seg_idx])$cn_b) {
                tmp <- mcols(segs[[sample_idx]][seg_idx])$cn_b
                mcols(segs[[sample_idx]][seg_idx])$cn_b <- mcols(segs[[sample_idx]][seg_idx])$cn_a
                mcols(segs[[sample_idx]][seg_idx])$cn_a <- tmp
              }
            }
          }
        }
      }
    }
    GenomicRanges::mcols(segs[[sample_idx]])$any_ai <- any_ai_vals
    GenomicRanges::mcols(segs[[sample_idx]])$ai_pvalue <- ai_pvalue_vals
    GenomicRanges::mcols(segs[[sample_idx]])$effect_size <- effect_size_vals
    GenomicRanges::mcols(segs[[sample_idx]])$is_ai <- is_ai_vals
    # for (sample_idx in seq_along(snps)) {
    #  if (mcols(segs[[sample_idx]][seg_idx])$is_msai == TRUE) {
    #    for (sample_idx_2 in seq_along(snps)) {
    #      if (mcols(segs[[sample_idx_2]][seg_idx])$is_ai == TRUE) {
    #        mcols(segs[[sample_idx_2]][seg_idx])$is_msai = TRUE
    #      }
    #    }
    #  }
    # }
  }

  # Force re-calculation of copy numbers for the sample that is the reference
  # TODO: This needs testing still
  for (i in seq_along(segs_to_check)) {
    sample_idx <- reference_idx[[i]]
    samp_seg <- segs[[reference_idx[[i]]]][segs_to_check[[i]]]

    if (reestimate_reference_sample) {
      has_dip <- mcols(samp_seg)$diptest_pvalue < 0.05

      suggested_cn <- update_cn(sample_idx, segs_to_check[[i]], segs, snps, samples, has_dip, cn_method, cn_subtype, allow_negatives)
      if (suggested_cn[[1]] != mcols(samp_seg)$cn_a | suggested_cn[[2]] != mcols(samp_seg)$cn_b) {
        mcols(samp_seg)$was_cn_updated <- TRUE
        mcols(samp_seg)$cn_a <- suggested_cn[[1]]
        mcols(samp_seg)$cn_b <- suggested_cn[[2]]
      }
    }
    if (((round(mcols(samp_seg)$cn_b) <= 0) & (round(mcols(samp_seg)$cn_a) > 0)) |
        ((round(mcols(samp_seg)$cn_a) <= 0) & (round(mcols(samp_seg)$cn_b) > 0))) {
      mcols(samp_seg)$is_ai <- TRUE
      mcols(samp_seg)$is_LOH <- TRUE
    }
  }
  segs
}

#' Check if a set of phased BAFs suggests there is allelic imbalance in a
#' region
#'
#' @param baf a vector of BAF values
#' @param phasing a character vector the same length as baf, indicating phasing
#'   information ("a", "b" or "none")
#' @return list
#' \itemize{
#'   \item{"has_ai"}{logical if p-value is < 0.05}
#'   \item{"pvalue"}{the p-value of the statistical test being used}
#' }
check_ai <- function(baf, phasing, ntests = 1) {

  # Default to unknown (NA) if there are not enough values to check
  if (!any(phasing == "a") | !any(phasing == "b")) {
    return(list(has_ai = NA, pvalue = Inf))
  }

  wt <- stats::wilcox.test(baf[phasing == "a"], baf[phasing == "b"], exact = FALSE)
  wt$p.value <- wt$p.value * ntests

  list(has_ai = wt$p.value < 0.05, pvalue = wt$p.value)
}


#' @importFrom diptest dip.test
check_dip <- function(baf, max_values = 10000, ntests = 1) {
  result <- suppressWarnings(diptest::dip.test(baf))
  result$p.value <- result$p.value * ntests

  list(has_dip = result$p.value < 0.05, pvalue = result$p.value, statistic = result$statistic[["D"]])
}


#' Return the effect size (Cohen's d)
#'
#' @inheritParams check_ai
#' @return a numeric value. The larger the value, the greater the effect
effect_size <- function(baf, phasing) {

  # We need at least two values from each group to calculate the standard
  # deviation
  if (length(phasing == "a") < 2 | length(phasing == "b") < 2) {
    return(0)
  }

  m_a <- mean(baf[phasing == "a"])
  m_b <- mean(baf[phasing == "b"])

  sd_a <- sd(baf[phasing == "a"])
  sd_b <- sd(baf[phasing == "b"])
  sd_pooled <- sqrt((sd_a^2 + sd_b^2) / 2)

  d <- (m_a - m_b) / sd_pooled

  # Correction for small sample sizes < 50
  n <- length(baf)
  if (n < 50) {
    d <- d * ((n - 3) / (n - 2.25)) * sqrt((n - 2) / n)
  }
  d
}
