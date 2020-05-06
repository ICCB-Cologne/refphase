#' Reference phase the segmentations
#'
#' @import S4Vectors IRanges GenomicRanges methods
#' @param exp A list containing, for each sample: a copy number segmentation,
#' per-SNP baf + logR, and some data about each sample such as purity and
#' ploidy
#' @return Segmentations that have been reference phased
#' @export
rphase <- function(exp, merge_min_width = 1e6, max_merge_width = 1e6, gap_fill_width = 2e6) {
  # Optional: validate input. This should be done when loading the input but
  # might also want something here
  validate_input(exp)

  # Create a joint segmentation (~= union of break points)
  joint_segs <- joint_segmentation(exp$segs)

  # Merge small segs and fill gaps
  joint_segs <- merge_small_segments(joint_segs, merge_min_width, max_merge_width)
  joint_segs <- merge_gaps(joint_segs, gap_fill_width)

  # Reference phase and re-estimate copy numbers
  phased <- reference_phase(exp$sample_data, joint_segs, exp$snps)

  # Return results
  list(joint_segs = joint_segs, phased_segs = phased$segs, phased_snps = phased$snps)
}
