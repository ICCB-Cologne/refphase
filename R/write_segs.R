#' Write a copy number segmentation to one of two standardized tsv formats 
#'
#' @param segs copy number segmentation
#' @param cn_events Optional: copy number events output
#' @param file filename to save the file. Output is done using
#'   readr::write_tsv, which automatically compresses outputs with the
#'   appropriate extension (.gz, .bz2 or .xz currently) See readr::write_tsv for
#'   details
#' @param output_format Options: "summary" (default), "full" for reduced or full output of data excluding and including copy number event calls
#' @importFrom readr write_tsv
#' @export

write_segs <- function(segs, cn_events = NULL, file, output_format = "summary") { 

  # "from" = "to"
  columns_to_rename <- c(
    "group_name" = "sample_id",
    "seqnames" = "chrom"
  )
  
  d <- as.data.frame(segs)
  d <- rename(d, columns_to_rename)
  
  if (output_format == "summary") {

    columns_to_save <- c(
      "sample_id",
      "chrom",
      "start",
      "end",
      "cn_a",
      "cn_b",
      "was_cn_updated",
      "is_ai",
      "is_msai",
      "msai_mirrored_vs_ref",
      "is_reference",
      "ai_pvalue",
      "effect_size",
      "diptest_pvalue"
    )

  }
  
  if (output_format == "full") { 
    
    d <- merge(x=d,y=cn_events,by.x=c("sample_id","chrom","start","end"),by.y=c("sample_id","seqnames","start","end"))
    
    columns_to_save <- c(
      "sample_id",
      "purity",
      "ploidy",
      "chrom",
      "start",
      "end",
      "cn_a",
      "cn_b",
      "was_cn_updated",
      "is_ai",
      "is_msai",
      "msai_mirrored_vs_ref",
      "is_reference",
      "ai_pvalue",
      "effect_size",
      "diptest_pvalue",
      "amplification_logRthreshold",
      "gain_logRthreshold",
      "loss_logRthreshold",
      "amplification_logRthreshold_diploid",
      "gain_logRthreshold_diploid",
      "loss_logRthreshold_diploid",
      "meanlogR",
      "is_relative_amplification_mean",
      "is_relative_gain_mean",
      "is_relative_loss_mean",
      "is_absolute_amplification_mean",
      "is_absolute_gain_mean",
      "is_absolute_loss_mean",
      "is_relative_amplification_ttest",
      "is_relative_gain_ttest",
      "is_relative_loss_ttest",
      "is_absolute_amplification_ttest",
      "is_absolute_gain_ttest",
      "is_absolute_loss_ttest",
      "is_LOH",
      "is_homozygous_deletion"
    )
    
  }
  
  d_filt <- d[, columns_to_save]
  #invisible(write_tsv(d_filt, file = savefile))
  write.table(d_filt, file = file, sep ='\t', quote=FALSE, row.names=FALSE)
}