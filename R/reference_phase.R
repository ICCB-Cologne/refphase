reference_phase <- function(sample, segs, snps) {
  # Identify the reference sample for each segment
  seg_with_reference <- identify_reference(segs, snps)

  phased_snps <- phase_snps(seg_with_reference, snps)

#  str(seg_with_reference)
#
#  # Apply reference phasing
  phased_segs <- segs # FIXME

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
  seg
}


#' returns snps with additional phasing column indicating "a", "b", or "none"
phase_snps <- function(ref_seg, snps) {

  # Initialize all SNPs to being unphased
  for (i in seq_along(snps))
    GenomicRanges::mcols(snps[[i]])$phasing <- "none"

  # Skip seqments that have no reference
  segs_with_ref <- ref_seg[!is.na(GenomicRanges::mcols(ref_seg)$reference_idx)]
  for (seg_idx in seq_len(length(segs_with_ref))) {
    seg <- segs_with_ref[seg_idx]
    reference_idx <- GenomicRanges::mcols(seg)$reference_idx

    ov <- GenomicRanges::findOverlaps(snps[[reference_idx]], seg)
    snp_idx <- S4Vectors::queryHits(ov)
    ref_baf <- GenomicRanges::mcols(snps[[reference_idx]][snp_idx])$baf
    is_het <- GenomicRanges::mcols(snps[[reference_idx]][snp_idx])$germline_zygosity == "het"



    # Phase the reference segment
    GenomicRanges::mcols(snps[[reference_idx]][snp_idx])$phasing[is_het & ref_baf > 0.5] <- "a"
    GenomicRanges::mcols(snps[[reference_idx]][snp_idx])$phasing[is_het & ref_baf <= 0.5] <- "b"

    #browser()

    # Apply phasing to other samples
    #ref_snps_in_seg <- IRanges::subsetByOverlap(snps[[reference_idx]], seg)

    #ref_snps$phasing <- "none"
    #ref_snps$phasing[ref_snps$germline_zygosity == "het" && ref_snps$baf > 0.5] <- "a"
    #ref_snps$phasing[ref_snps$germline_zygosity == "het" && ref_snps$baf <= 0.5] <- "b"

    #for (samp_idx in seq_along(snps)) {
    #  if (samp_idx == reference_idx)
    #    next

    #  findOverlaps(re


    #}
  }
  snps
}
