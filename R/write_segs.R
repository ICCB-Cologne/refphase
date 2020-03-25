#' Write a copy number segmentation to a stanrdardized tsv format
#'
#' @param segs copy number segmentation
#' @param file filename to save the file
write_segs <- function(segs, file) {

  columns_to_rename <- c(
    "group_name" = "sample_id",
    "seqnames" = "chr",
    "start" = "startpos",
    "end" = "endpos")

  d <- as.data.frame(segs)
  d <- rename(d, columns_to_rename)

  columns_to_save <- c(
    "sample_id",
    "chr",
    "startpos",
    "endpos",
    "cpn_a",
    "cpn_b",
    "is_msai",
    "is_ai",
    "is_reference",
    "ai_pvalue",
    "effect_size"
  )

  print(colnames(d))
  print(columns_to_save)
  d_filt <- d[,columns_to_save]
  invisible(write.table(d_filt, file = file, row.names = FALSE, sep = "\t", quote = FALSE))
}
