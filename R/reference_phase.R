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


#' @param ref_seg Single segmentation with the reference sample indicated in the metadata column "reference_idx"
#' @param snps Unphased SNPs
#' @return snps with additional phasing metadata column indicating "a", "b", or "none"
phase_snps <- function(ref_seg, snps) {

  # Initialize all SNPs to being unphased
  for (i in seq_along(snps))
    GenomicRanges::mcols(snps[[i]])$phasing <- "none"

  # Skip seqments that have no reference
  #segs_with_ref <- ref_seg[!is.na(GenomicRanges::mcols(ref_seg)$reference_idx)]
  for (seg_idx in seq_len(length(ref_seg))) {
    seg <- ref_seg[seg_idx]
    reference_idx <- GenomicRanges::mcols(seg)$reference_idx

    ov <- GenomicRanges::findOverlaps(snps[[reference_idx]], seg)
    snp_idx <- S4Vectors::queryHits(ov)
    ref_baf <- GenomicRanges::mcols(snps[[reference_idx]][snp_idx])$baf
    is_het <- GenomicRanges::mcols(snps[[reference_idx]][snp_idx])$germline_zygosity == "het"

    # Phase the reference segment
    GenomicRanges::mcols(snps[[reference_idx]][snp_idx])$phasing[is_het & ref_baf > 0.5] <- "a"
    GenomicRanges::mcols(snps[[reference_idx]][snp_idx])$phasing[is_het & ref_baf <= 0.5] <- "b"

    # Apply phasing to other samples
    ref_snps_in_seg <- IRanges::subsetByOverlaps(snps[[reference_idx]], seg)
    for (samp_idx in seq_along(snps)) {
      if (samp_idx == reference_idx)
        next

      ov <- GenomicRanges::findOverlaps(snps[[samp_idx]], ref_snps_in_seg)
      GenomicRanges::mcols(snps[[samp_idx]][S4Vectors::queryHits(ov)])$phasing <- GenomicRanges::mcols(ref_snps_in_seg[S4Vectors::subjectHits(ov)])$phasing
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
    GenomicRanges::mcols(segs[[sample_idx]])$cpn_a <- GenomicRanges::mcols(segs[[sample_idx]])$A
    GenomicRanges::mcols(segs[[sample_idx]])$cpn_b <- GenomicRanges::mcols(segs[[sample_idx]])$B
  }

  # First figure out which segments we need to check (only those that were
  # reference phased)
  segs_to_check <- S4Vectors::subjectHits(GenomicRanges::findOverlaps(ref_seg, segs[[1]]))

  for (seg_idx in seq_along(segs_to_check)) {
    for (sample_idx in seq_along(snps)) {
      samp_seg <- segs[[sample_idx]][seg_idx]

      snp_idx <- GenomicRanges::findOverlaps(samp_seg, snps[[sample_idx]])

      # Get the BAF and phasing at heterozygous positions
      is_het <- GenomicRanges::mcols(snps[[sample_idx]])$germline_zygosity == "het"
      baf <- GenomicRanges::mcols(snps[[sample_idx]][is_het])$baf
      phasing <- GenomicRanges::mcols(snps[[sample_idx]][is_het])$phasing

      # Check for AI
      has_ai <- check_ai(baf, phasing)

      if (has_ai) {
        is_bandswitch <- mean(baf[phasing == "a"]) < mean(baf[phasing == "b"])
        if (is_bandswitch) {
          GenomicRanges::mcols(segs[[sample_idx]][seg_idx])$cpn_a <- GenomicRanges::mcols(segs[[sample_idx]][seg_idx])$B
          GenomicRanges::mcols(segs[[sample_idx]][seg_idx])$cpn_b <- GenomicRanges::mcols(segs[[sample_idx]][seg_idx])$A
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
  wt  <- wilcox.test(baf[phasing == "a"], baf[phasing == "b"])
  wt$p.value > 0.05
}
