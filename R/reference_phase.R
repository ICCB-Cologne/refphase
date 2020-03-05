reference_phase <- function(sample, segs, snps) {
  # Identify the reference sample for each segment
  seg_with_reference <- identify_reference(segs, snps)

  str(seg_with_reference)

  # Apply reference phasing
  phased_segs <- segs # FIXME

  # FIXME: Do we do this here?
  # Test if there is AI
  # Test if there is MSAI

  phased_segs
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
