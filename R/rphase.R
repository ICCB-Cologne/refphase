#' Reference phase the segmentations
#'
#' @param exp A list containing, for each sample: a copy number segmentation, per-SNP baf + logR, and some data about each sample such as purity and ploidy
#' @return Segmentations that have been reference phased
#' @export
rphase <- function(exp) {
  # Optional: validate input. This should be done when loading the input but
  # might also want something here

  # Create a joint segmentation (union of break points)

  # Reference phase and re-estimate copy numbers

  # Return results
}
