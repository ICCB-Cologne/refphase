#' Update the copy number in a region
#'
#' @param sample_idx Index of the sample whose copy number we are re-estimating
#' @param seg_idx Index of the segment whose copy number we are re-estimating
#' @param segs Segmentations for all samples
#' @param snps SNP data for all samples
#' @param samples Sample data including ploidy and purity
#' @param has_dip a logical scalar. Is the BAF bimodal. Currently not used in
#'   this function.
#' @param cn_method method to use for estimating the copy number ("ascat" or "nbayes")
#' @param cn_subtype subtype of the cn_method to use. Depends on the cn_method.
#' @param allow_negatives logical to indicate allowing of negative copy number states
#' @return two numeric values, the first is the a allele copy number, the
#'   second is the b allele copy number
update_cn <- function(sample_idx, seg_idx, segs, snps, samples,
                      has_dip, cn_method, cn_subtype, allow_negatives = FALSE) {
  suggested_cn <- c(-1, -1)

  if (cn_method == "nbayes") {
    suggested_cn <- update_cn_nbayes(sample_idx, seg_idx, segs, snps, samples, has_dip, train_segs = cn_subtype)
  } else if (cn_method == "ascat") {
    if (cn_subtype == "raw") {
      suggested_cn <- update_cn_ascatraw(sample_idx, seg_idx, segs, snps, samples, has_dip)
    } else {
      suggested_cn <- update_cn_ascat(sample_idx, seg_idx, segs, snps, samples, has_dip)
    }
  } else if (cn_method == "none") {
    suggested_cn <- c(mcols(segs[[sample_idx]][seg_idx])[[1]], mcols(segs[[sample_idx]][seg_idx])[[2]])
  } else {
    loginfo("Copy number estimation method not recognized: ", cn_method)
    quit(save = FALSE)
  }

  if (allow_negatives == FALSE) {
    if (any(suggested_cn < 0)) {
      logdebug("Copy number estimate is < 0, setting it to 0")
      suggested_cn[suggested_cn < 0] <- 0
    }
  }

  suggested_cn
}
