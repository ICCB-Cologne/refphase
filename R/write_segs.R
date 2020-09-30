#' Write a copy number segmentation to a stanrdardized tsv format
#'
#' @param segs copy number segmentation
#' @param sample_data Sample table with purity and ploidy information
#' @param file filename to save the file. Output is done using
#'   readr::write_tsv, which automatically compresses outputs with the
#'   appropriate extension (.gz, .bz2 or .xz currently) See readr::write_tsv for
#'   details
#' @importFrom readr write_tsv
write_segs <- function(segs, sample_data, file) {

  d <- as.data.frame(segs)
  
  sample_data.subset <- sample_data[,c("sample_id","purity","ploidy")]
  d <- merge(sample_data.subset,d,by.x="sample_id",by.y="group_name",all.y=TRUE) 
  
  # setting logR thresholds according to Nature paper
  d$amplification_logRthreshold <- log2((2*(1-d$purity)+(d$purity*d$ploidy*2))/(2*(1-d$purity)+(d$purity*d$ploidy)))
  d$gain_logRthreshold <- log2((2*(1-d$purity)+(d$purity*d$ploidy*1.25))/(2*(1-d$purity)+(d$purity*d$ploidy)))
  d$loss_logRthreshold <- log2((2*(1-d$purity)+(d$purity*d$ploidy*0.75))/(2*(1-d$purity)+(d$purity*d$ploidy)))
  
  # incorporating information about whether segments are amplified, gained or lost according to thresholds
  for (i in 1:nrow(d)) {
    data_sample <- as.data.frame(results$phased_snps[[d$sample_id[i]]])[,c("seqnames","pos","logr")] 
    data_seg <- data_sample[which(data_sample$seqnames == d$seqnames[i] & data_sample$pos > d$start[i] & data_sample$pos < d$end[i]),] # consider applying IRanges::subsetByOverlaps 
    d$meanlogR[i] <- mean(data_seg$logr)
    
    d$amplification_called[i] <- (d$meanlogR[i] > d$amplification_logRthreshold[i])
    d$gain_called[i] <- (d$amplification_logRthreshold[i] > d$meanlogR[i] & d$meanlogR[i] > d$gain_logRthreshold[i])
    d$loss_called[i] <- (d$loss_logRthreshold[i] > d$meanlogR[i])
  }
  
  # "from" = "to"
  columns_to_rename <- c(
    #"group_name" = "sample_id",
    "seqnames" = "chrom"
  )

  d <- rename(d, columns_to_rename)
  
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
    "is_msai",
    "is_ai",
    "is_reference",
    "ai_pvalue",
    "effect_size",
    "diptest_pvalue",
    "amplification_logRthreshold",
    "gain_logRthreshold",
    "loss_logRthreshold",
    "meanlogR",
    "amplification_called",
    "gain_called",
    "loss_called"
  )

  d_filt <- d[, columns_to_save]
  invisible(write_tsv(d_filt, path = file))
}
