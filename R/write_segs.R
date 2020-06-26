#' Write a copy number segmentation to a stanrdardized tsv format
#'
#' @param segs copy number segmentation
#' @param file filename to save the file. Output is done using
#'   readr::write_tsv, which automatically compresses outputs with the
#'   appropriate extension (.gz, .bz2 or .xz currently) See readr::write_tsv for
#'   details
#' @importFrom readr write_tsv
write_segs <- function(segs, file) {

  # "from" = "to"
  columns_to_rename <- c(
    "group_name" = "sample_id",
    "seqnames" = "chrom",
    "start" = "start",
    "end" = "end"
  )

  d <- as.data.frame(segs)
  d <- rename(d, columns_to_rename)

  columns_to_save <- c(
    "sample_id",
    "chrom",
    "start",
    "end",
    "cn_a",
    "cn_b",
    "was_cn_updated",
    "is_msai",
    "is_ai",
    "is_reference",
    "ai_pvalue",
    "effect_size",
    "diptest_pvalue"
  )

  d_filt <- d[, columns_to_save]
  invisible(write_tsv(d_filt, path = file))
}
