#' Calculate logR-based thresholds for copy number event calls
#'
#' @param segs GRangesList with one segmentation per sample, the phased
#' output segmentations of each sample from the reference_phase step
#' @param sample_data Sample table with purity and ploidy information
calc_logRthresholds <- function(segs, sample_data) {
  
  # TODO: Consider retaining as GRangesList object or providing optional argument to output in this format #EC 20201119
  segs_df <- as.data.frame(segs)
  segs_df_subset <- segs_df[,c("group_name","seqnames","start","end","width","cn_a","cn_b","is_ai","msai_mirrored_vs_ref","is_msai")] # columns of interest 
  
  sample_data_subset <- sample_data[,c("sample_id","purity","ploidy")] # columns of interest
  
  segs_df_subset <- merge(sample_data_subset,segs_df_subset,by.x="sample_id",by.y="group_name",all.y=TRUE) 
  
  # setting logR thresholds according to Watkins et al. 2020 Nature paper 
  #TO DO: Consider writing a function for RHS with three arguments - ploidy, purity and changing number - 2, 1.25, 0.75 here #EC 20201119
  segs_df_subset$amplification_logRthreshold <- log2((2*(1-segs_df_subset$purity)+(segs_df_subset$purity*segs_df_subset$ploidy*2))/(2*(1-segs_df_subset$purity)+(segs_df_subset$purity*segs_df_subset$ploidy)))
  segs_df_subset$gain_logRthreshold <- log2((2*(1-segs_df_subset$purity)+(segs_df_subset$purity*segs_df_subset$ploidy*1.25))/(2*(1-segs_df_subset$purity)+(segs_df_subset$purity*segs_df_subset$ploidy)))
  segs_df_subset$loss_logRthreshold <- log2((2*(1-segs_df_subset$purity)+(segs_df_subset$purity*segs_df_subset$ploidy*0.75))/(2*(1-segs_df_subset$purity)+(segs_df_subset$purity*segs_df_subset$ploidy)))
  
  segs_df_subset$amplification_logRthreshold_diploid <- log2((2*(1-segs_df_subset$purity)+(segs_df_subset$purity*2*2))/(2*(1-segs_df_subset$purity)+(segs_df_subset$purity*2)))
  segs_df_subset$gain_logRthreshold_diploid <- log2((2*(1-segs_df_subset$purity)+(segs_df_subset$purity*2*1.25))/(2*(1-segs_df_subset$purity)+(segs_df_subset$purity*2)))
  segs_df_subset$loss_logRthreshold_diploid <- log2((2*(1-segs_df_subset$purity)+(segs_df_subset$purity*2*0.75))/(2*(1-segs_df_subset$purity)+(segs_df_subset$purity*2)))
  
  segs_df_subset
}
  
  