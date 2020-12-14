#' Calling copy number events based on calculated logR thresholds
#' Details: Copy number events called are amplifications, gains and losses, as well as LOH and homozygous deletions 
#' These are called against purity-ploidy derived thresholds (relative) and diploid state (absolute)
#'
#' @param sample_data Sample table with purity and ploidy information
#' @param segs copy number segmentation from reference_phase step
#' @param snps phased snps
call_cn_events <- function(segs, snps, sample_data) {
  
  segs_with_thresholds <- calc_logRthresholds(segs,sample_data)

  # Calling amplifications, gains and losses according to thresholds
  # TO DO: Consider applying IRanges::subsetByOverlaps as an alternative approach, and/or using a different apply function for efficiency # EC 20201119
  
  for (i in 1:nrow(segs_with_thresholds)) {
    
    snps_sample <- as.data.frame(snps[[segs_with_thresholds$sample_id[i]]])[,c("seqnames","pos","logr")] 
    segment_snps <- snps_sample[which((snps_sample$seqnames == segs_with_thresholds$seqnames[i]) 
                                      & (snps_sample$pos >= segs_with_thresholds$start[i]) & (snps_sample$pos <= segs_with_thresholds$end[i])),] 
    segs_with_thresholds$meanlogR[i] <- mean(segment_snps$logr)
    
    # Method 1: Comparing segment mean logR to purity,ploid-derived thresholds (defined as relative events)
    
    segs_with_thresholds$is_relative_amplification_mean[i] <- (segs_with_thresholds$meanlogR[i] >= segs_with_thresholds$amplification_logRthreshold[i])
    segs_with_thresholds$is_relative_gain_mean[i] <- (segs_with_thresholds$meanlogR[i] >= segs_with_thresholds$gain_logRthreshold[i])
    segs_with_thresholds$is_relative_loss_mean[i] <- (segs_with_thresholds$loss_logRthreshold[i] >= segs_with_thresholds$meanlogR[i])
  
    # Method 2: Comparing segment mean logR to to the diploid state (defined as absolute events)
    
    segs_with_thresholds$is_absolute_amplification_mean[i] <- (segs_with_thresholds$meanlogR[i] >= segs_with_thresholds$amplification_logRthreshold_diploid[i])
    segs_with_thresholds$is_absolute_gain_mean[i] <- (segs_with_thresholds$meanlogR[i] >= segs_with_thresholds$gain_logRthreshold_diploid[i])
    segs_with_thresholds$is_absolute_loss_mean[i] <- (segs_with_thresholds$loss_logRthreshold_diploid[i] >= segs_with_thresholds$meanlogR[i])
    
    # Method 3: Comparing segment logR values using a t-test approach for each segment, as in Watkins et al. Nature 2020 paper
    # The log2[R] values within a segment are then compared to each of these thresholds using a one-tailed Student's t-test
    # Events are called if higher than the threshold when amplifications and gains are examined and lower when losses are examined with a P < 0.01 threshold. 
    # An amplification, gain or loss passing its respective threshold in a sample is considered to be clonal within that sample. 
  
    if (nrow(segment_snps)  > 1) { # deals with cases for which 0 or 1 snps are contained within a segment, meaning t-test cannot be applied
      
      relative_amplification_ttest_pval <- t_test_with_error_handling(segment_snps$logr,mu=segs_with_thresholds$amplification_logRthreshold[i],alternative="greater")$p.value 
      relative_gain_ttest_pval <- t_test_with_error_handling(segment_snps$logr,mu=segs_with_thresholds$gain_logRthreshold[i],alternative="greater")$p.value 
      relative_loss_ttest_pval <- t_test_with_error_handling(segment_snps$logr,mu=segs_with_thresholds$loss_logRthreshold[i],alternative="less")$p.value 
  
      segs_with_thresholds$is_relative_amplification_ttest[i] <- (relative_amplification_ttest_pval < 0.01) 
      segs_with_thresholds$is_relative_gain_ttest[i] <- (relative_gain_ttest_pval < 0.01)
      segs_with_thresholds$is_relative_loss_ttest[i] <- (relative_loss_ttest_pval < 0.01)
    
    } else {
      
      segs_with_thresholds$is_relative_amplification_ttest[i] <- NA
      segs_with_thresholds$is_relative_gain_ttest[i] <- NA
      segs_with_thresholds$is_relative_loss_ttest[i] <- NA
    
    }
    
    ### Method 4: Using the t-test approach to call events compared to diploid state (absolute events)
    
    if (nrow(segment_snps)  > 1) { 
      
      absolute_amplification_ttest_pval <- t_test_with_error_handling(segment_snps$logr,mu=segs_with_thresholds$amplification_logRthreshold_diploid[i],alternative="greater")$p.value 
      absolute_gain_ttest_pval <- t_test_with_error_handling(segment_snps$logr,mu=segs_with_thresholds$gain_logRthreshold_diploid[i],alternative="greater")$p.value 
      absolute_loss_ttest_pval <- t_test_with_error_handling(segment_snps$logr,mu=segs_with_thresholds$loss_logRthreshold_diploid[i],alternative="less")$p.value 
      
      segs_with_thresholds$is_absolute_amplification_ttest[i] <- (absolute_amplification_ttest_pval < 0.01) 
      segs_with_thresholds$is_absolute_gain_ttest[i] <- (absolute_gain_ttest_pval < 0.01)
      segs_with_thresholds$is_absolute_loss_ttest[i] <- (absolute_loss_ttest_pval < 0.01)
      
    } else {
      
      segs_with_thresholds$is_absolute_amplification_ttest[i] <- NA
      segs_with_thresholds$is_absolute_gain_ttest[i] <- NA
      segs_with_thresholds$is_absolute_loss_ttest[i] <- NA
      
    }
    
    ### LOH event calls
    segs_with_thresholds$is_LOH[i] <- ifelse((((round(segs_with_thresholds$cn_b[i]) == 0) & (round(segs_with_thresholds$cn_a[i]) !=0)) |
                                             ((round(segs_with_thresholds$cn_a[i]) == 0) & (round(segs_with_thresholds$cn_b[i]) !=0)))
                                              ,TRUE,FALSE) 
    
    ### Homozygous deletion calls
    segs_with_thresholds$is_homozygous_deletion[i] <- ifelse((round(segs_with_thresholds$cn_b[i]) == 0) & (round(segs_with_thresholds$cn_a[i]) ==0),TRUE,FALSE) 
    
  }#end  for (i in 1:nrow(segs_with_thresholds)) 
  
  return(segs_with_thresholds) 
  
}#end call_cn_events <- function
