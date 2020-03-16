#' Reference phase the SNPs and copy numbers.
#'
#' This involves three main steps:
#' 1) For each segment, identify a sample to be used as the reference (or none,
#' if there is no AI detected in this region in any sample)
#' 2) Phase SNPs in the reference using their BAF, and copy that phasing to all
#' other samples
#' 3) Use the newly phased SNPs to look for regions that have MSAI events, or
#' that need to have their copy number updated because of the information
#' revealed by the reference phased SNPs
#'
#' @return a list with phased copy number segmentations and snps
reference_phase <- function(sample, segs, snps) {
  # Identify the reference sample for each segment
  seg_with_reference <- identify_reference(segs, snps)

  phased_snps <- phase_snps(seg_with_reference, snps)

  # Use phased snps to phase copy numbers and identify regions that need to
  # have their copy numbers altered
  phased_segs <- phase_cn(seg_with_reference, segs, phased_snps)

  # FIXME: Do we do this here?
  # Test if there is AI
  # Test if there is MSAI

  list(segs = phased_segs, snps = phased_snps)
}


#' Returns a segmentation with a metadata column indicating the index of the
#' reference sample for each segment. NA = no reference.
identify_reference <- function(segs, snps) {
  # For each segment, first select all regions with known AI from the input
  # segmentation
  cn_ratio <- sapply(segs, function(seg) {
    cn <- GenomicRanges::mcols(seg)
    cn$A / (cn$A + cn$B)
  })

  # FIXMe: this happens when we have 0-0 regions, decide what to do with them
  cn_ratio[is.na(cn_ratio)] <- 0

  max_cn_ratio <- apply(cn_ratio, 1, which.max)
  has_ai <- apply(cn_ratio > 0.5, 1, any)

  # Blank out samples with no AI
  max_cn_ratio[!has_ai] <- NA

  seg <- segs[[1]]
  GenomicRanges::mcols(seg) <- data.frame(reference_idx = max_cn_ratio)

  # Only return segments that have a reference
  seg <- seg[!is.na(GenomicRanges::mcols(seg)$reference_idx)]

  seg
}


#' Use the reference segments that are provided to phase SNPs in other samples
#'
#' @param ref_seg Single segmentation with the reference sample indicated in the metadata column "reference_idx"
#' @param snps Unphased SNPs
#' @return snps with additional phasing metadata column indicating "a", "b", or "none"
phase_snps <- function(ref_seg, snps, baf_threshold = 0.5) {

  # Initialize all SNPs to being unphased
  for (i in seq_along(snps))
    mcols(snps[[i]])$phasing <- "none"

  for (seg_idx in seq_len(length(ref_seg))) {
    seg <- ref_seg[seg_idx]
    reference_idx <- mcols(seg)$reference_idx

    ov <- GenomicRanges::findOverlaps(snps[[reference_idx]], seg)
    snp_idx <- S4Vectors::queryHits(ov)
    ref_baf <- mcols(snps[[reference_idx]][snp_idx])$baf
    is_het <- mcols(snps[[reference_idx]][snp_idx])$germline_zygosity == "het"

    # Phase the reference segment
    mcols(snps[[reference_idx]][snp_idx])$phasing[is_het & ref_baf > baf_threshold] <- "a"
    mcols(snps[[reference_idx]][snp_idx])$phasing[is_het & ref_baf <= baf_threshold] <- "b"

    # Apply phasing to other samples
    ref_snps_in_seg <- IRanges::subsetByOverlaps(snps[[reference_idx]], seg)
    for (samp_idx in seq_along(snps)) {
      if (samp_idx == reference_idx)
        next

      ov <- findOverlaps(snps[[samp_idx]], ref_snps_in_seg)
      mcols(snps[[samp_idx]][S4Vectors::queryHits(ov)])$phasing <- mcols(ref_snps_in_seg[S4Vectors::subjectHits(ov)])$phasing
    }
  }
  snps
}


#' In reference phased regions, phase the copy numbers
#'
#' Also update copy numbers if necessary:
#' 1) region is originally called balanced but phasing shows allelic imbalance
#' 2) region is originally called unbalanced but phasing shows no allelic imbalance
#'
#' @return copy number segmentation with phased copy numbers "cpn_a" and "cpn_b"
phase_cn <- function(ref_seg, segs, snps) {

  # Default the phased copy numbers to the original CNs
  for (sample_idx in seq_along(segs)) {
    mcols(segs[[sample_idx]])$cpn_a <- mcols(segs[[sample_idx]])$A
    mcols(segs[[sample_idx]])$cpn_b <- mcols(segs[[sample_idx]])$B
  }

  # First figure out which segments we need to check (only those that were
  # reference phased)
  segs_to_check <- subjectHits(findOverlaps(ref_seg, segs[[1]]))

  for (seg_idx in segs_to_check) {
    for (sample_idx in seq_along(snps)) {
      samp_seg <- segs[[sample_idx]][seg_idx]

      seg_snps <- subsetByOverlaps(snps[[sample_idx]], samp_seg)

      # Get the BAF and phasing at heterozygous positions
      is_het <- mcols(seg_snps)$germline_zygosity == "het"
      baf <- mcols(seg_snps[is_het])$baf
      phasing <- mcols(seg_snps[is_het])$phasing

      # Check for AI
      ai_phased <- check_ai(baf, phasing)
      ai_orig <- mcols(samp_seg)$cpn_a != mcols(samp_seg)$cpn_b

      # If the original segmentation and the phased SNPs don't agree on whether
      # there is AI in this region, we need to re-estimate the copy numbers in
      # the region
      if (xor(ai_phased, ai_orig)) {
        message("Changing CN of segment:")
        print(samp_seg)
        suggested_cn <- update_cn(samp_seg, ai_phased, segs[[sample_idx]], snps[[sample_idx]])
        message("Old copy number: ", mcols(samp_seg)$cpn_a, "/", mcols(samp_seg)$cpn_b)
        message("New copy number: ", suggested_cn[[1]], "/", suggested_cn[[2]])
        mcols(segs[[sample_idx]][seg_idx])$cpn_a <- suggested_cn[[1]]
        mcols(segs[[sample_idx]][seg_idx])$cpn_b <- suggested_cn[[2]]
      }

      if (ai_phased) {
        is_bandswitch <- mean(baf[phasing == "a"]) < mean(baf[phasing == "b"])
        if (is_bandswitch) {
          tmp <- mcols(segs[[sample_idx]][seg_idx])$cpn_b
          mcols(segs[[sample_idx]][seg_idx])$cpn_b <- mcols(segs[[sample_idx]][seg_idx])$cpn_a
          mcols(segs[[sample_idx]][seg_idx])$cpn_a <- tmp
        }
      }
    }
  }

  segs
}

#' Check if a set of phased BAFs suggests there is allelic imbalance in a
#' region
#'
#' @return boolean with TRUE if AI is present in this region
check_ai <- function(baf, phasing) {
  # Default to FALSE if there are not enough values to check
  if (!any(phasing == "a") | !any(phasing == "b"))
    return(FALSE)

  wt  <- stats::wilcox.test(baf[phasing == "a"], baf[phasing == "b"])
  wt$p.value < 0.05
}

#' Update the copy number in a region
#'
#' @importFrom e1071 naiveBayes
update_cn <- function(seg_to_correct, has_ai, samp_segs, samp_snps) {

  # Generate a distribution of BAFs and logrs that have the same AI status as
  # the phasing data indicates
  samp_segs_ai <- mcols(samp_segs)$cpn_a != mcols(samp_segs)$cpn_b
  segs_to_fit <- samp_segs[samp_segs_ai == has_ai]
  segs_to_fit_cn <- paste0(mcols(segs_to_fit)$cpn_a, "_", mcols(segs_to_fit)$cpn_b)

  if (length(unique(segs_to_fit_cn)) == 1) {
    return(mcols(segs_to_fit)[1, c("cpn_a", "cpn_b")])
  }

  data <- NULL
  ov <- findOverlaps(segs_to_fit, samp_snps)
  training_data <- data.frame(cn_class = segs_to_fit_cn[queryHits(ov)],
    baf = abs(0.5 - mcols(samp_snps[subjectHits(ov)])$baf),
    logr = mcols(samp_snps[subjectHits(ov)])$logr)

  fit <- e1071::naiveBayes(cn_class ~ ., data = training_data)

  ov2 <- findOverlaps(seg_to_correct, samp_snps)

  test_data <- data.frame(
    baf = abs(0.5 - mcols(samp_snps[subjectHits(ov2)])$baf),
    logr = mcols(samp_snps[subjectHits(ov2)])$logr)

  cn_classes <- predict(fit, na.omit(test_data))

  predicted_cn_class <- names(which.max(table(cn_classes)))

  as.integer(strsplit(predicted_cn_class, "_")[[1]])
}
