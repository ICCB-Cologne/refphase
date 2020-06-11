#' Update the copy number in a region
update_cn <- function(sample_idx, seg_idx, segs, snps, samples, has_dip, cn_method, cn_subtype) {
  suggested_cn <- c(-1, -1)

  if (cn_method == "nbayes") {
    message("Updating CNs using method: nbayes")
    suggested_cn <- update_cn_nbayes(sample_idx, seg_idx, segs, snps, samples, has_dip, train_segs = cn_subtype)
  } else if (cn_method == "ascat") {
    message("Updating CNs using method: ascat")
    if (cn_subtype == "raw") {
      suggested_cn <- update_cn_ascatraw(sample_idx, seg_idx, segs, snps, samples, has_dip)
    } else {
      suggested_cn <- update_cn_ascat(sample_idx, seg_idx, segs, snps, samples, has_dip)
    }
  } else {
    message("Copy number estimation method not recognized: ", cn_method)
    quit(save = FALSE)
  }

  suggested_cn
}
