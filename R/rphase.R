#' Reference phase the segmentations
#'
#' @import S4Vectors IRanges GenomicRanges methods
#' @param exp A list containing, for each sample: a copy number segmentation, per-SNP baf + logR, and some data about each sample such as purity and ploidy
#' @return Segmentations that have been reference phased
#' @export
rphase <- function(exp) {
  # Optional: validate input. This should be done when loading the input but
  # might also want something here

  # Create a joint segmentation (~= union of break points)
  joint_segs <- joint_segmentation(exp$segs)

  # Reference phase and re-estimate copy numbers
  phased <- reference_phase(exp$sample_data, joint_segs, exp$snps)

  # Return results
  list(joint_segs = joint_segs, phased_segs = phased$segs, phased_snps = phased$snps)
}
