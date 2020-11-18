#' Optional function: Calculate logR thresholds 
#'
#' @param segs copy number segmentation
#' @param sample_data Sample table with purity and ploidy information
calc_logRthresholds <- function(segs, sample_data) {
  
  segs.df <- as.data.frame(segs)
  segs.df.subset <- segs.df[,c("group_name","seqnames","start","end","width","cn_a","cn_b")]
  
  sample_data.subset <- sample_data[,c("sample_id","purity","ploidy")]
  segs.df.subset <- merge(sample_data.subset,segs.df.subset,by.x="sample_id",by.y="group_name",all.y=TRUE) 
  
  # setting logR thresholds according to Nature paper
  segs.df.subset$amplification_logRthreshold <- log2((2*(1-segs.df.subset$purity)+(segs.df.subset$purity*segs.df.subset$ploidy*2))/(2*(1-segs.df.subset$purity)+(segs.df.subset$purity*segs.df.subset$ploidy)))
  segs.df.subset$gain_logRthreshold <- log2((2*(1-segs.df.subset$purity)+(segs.df.subset$purity*segs.df.subset$ploidy*1.25))/(2*(1-segs.df.subset$purity)+(segs.df.subset$purity*segs.df.subset$ploidy)))
  segs.df.subset$loss_logRthreshold <- log2((2*(1-segs.df.subset$purity)+(segs.df.subset$purity*segs.df.subset$ploidy*0.75))/(2*(1-segs.df.subset$purity)+(segs.df.subset$purity*segs.df.subset$ploidy)))
  
  # merge segs.df back into the original format
  segs.df.subset
}
  
  