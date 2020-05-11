#' Update the copy number in a region
update_cn <- function(seg_to_correct, has_ai, samp_segs, samp_snps, samples, cn_method) {

  suggested_cn <- c(-1, -1)

  if (cn_method == "nbayes") {
    message("Updating CNs using method: nbayes")
    suggested_cn <- update_cn_nbayes(seg_to_correct, has_ai, samp_segs, samp_snps, samples)
  } else if (cn_method == "ascat") {
    message("Updating CNs using method: ascat")
    suggested_cn <- update_cn_ascat(seg_to_correct, has_ai, samp_segs, samp_snps, samples)
  } else if (cn_method == "ascatraw") {
    message("Updating CNs using method: ascat w/ raw non-integer copy numbers")
    suggested_cn <- update_cn_ascatraw(seg_to_correct, has_ai, samp_segs, samp_snps, samples)
  } else {
    message("Copy number estimation method not recognized: ", cn_method)
    quit(save = FALSE)
  }

  suggested_cn
}
