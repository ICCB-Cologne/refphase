#' Calling copy number events based on calculated logR thresholds
#'
#' @param sample_data Sample table with purity and ploidy information
#' @param segs copy number segmentation
#' @param snps phased snps
call_cn_events <- function(segs,snps,sample_data) {
  
  d <- calc_logRthresholds(segs,sample_data)
  
  ### incorporating information about whether segments are amplified, gained or lost according to thresholds
  
  ### Method 1: benchmarking against the mean logR for each segment 
  
  for (i in 1:nrow(d)) {
    
    data_sample <- as.data.frame(snps[[d$sample_id[i]]])[,c("seqnames","pos","logr")] 
    data_seg <- data_sample[which(data_sample$seqnames == d$seqnames[i] & data_sample$pos >= d$start[i] & data_sample$pos <= d$end[i]),] # consider applying IRanges::subsetByOverlaps 
    d$meanlogR[i] <- mean(data_seg$logr)
    
    d$amplification_called_mean[i] <- (d$meanlogR[i] > d$amplification_logRthreshold[i])
    d$gain_called_mean[i] <- (d$meanlogR[i] > d$gain_logRthreshold[i])
    d$loss_called_mean[i] <- (d$loss_logRthreshold[i] > d$meanlogR[i])
  
    ### Method 2: Calling amplifications, gains and losses compared to the diploid state
    # TO DO: EC to check thresholds 20/10/2020
    
    d$amplification_called_meanversusdiploid[i] <- (d$meanlogR[i] > log2(2))
    d$gain_called_meanversusdiploid[i] <- (d$meanlogR[i] > log2(1.25))
    d$loss_called_meanversusdiploid[i] <- (log2(0.75) > d$meanlogR[i])
    
    ### Method 3: using a t-test approach for each segment, as in Watkins et al. Nature 2020 paper
  
    ###The log2[R] values within a segment are then compared to each of these thresholds using a one-tailed Student's t-test
    ### Events are called if higher than the threshold when amplifications and gains are examined and lower when losses are examined with a P < 0.01 threshold. 
    ### An amplification, gain or loss passing its respective threshold in a sample is considered to be clonal within that sample. 
  
    if (nrow(data_seg)  > 1) { 
      ampttest_pval <- t.test(data_seg$logr,mu=d$amplification_logRthreshold[i],alternative="greater")$p.value 
      gainttest_pval <- t.test(data_seg$logr,mu=d$gain_logRthreshold[i],alternative="greater")$p.value 
      lossttest_pval <- t.test(data_seg$logr,mu=d$loss_logRthreshold[i],alternative="less")$p.value 
  
      d$amplification_called_ttest[i] <- (ampttest_pval < 0.01) 
      d$gain_called_ttest[i] <- ((gainttest_pval < 0.01))
      d$loss_called_ttest[i] <- (lossttest_pval < 0.01)
    
      } else {
      
      d$amplification_called_ttest[i] <- NA
      d$gain_called_ttest[i] <- NA
      d$loss_called_ttest[i] <- NA
    
      }
    
    ### Method 4: using a t-test approach for each segment, as above, but compared to diploid state
    # TO DO: EC to check thresholds 20/10/2020
    
    if (nrow(data_seg)  > 1) { 
      ampttestvsdiploid_pval <- t.test(data_seg$logr,mu=log2(2),alternative="greater")$p.value 
      gainttestvsdiploid_pval <- t.test(data_seg$logr,mu=log2(1.25),alternative="greater")$p.value 
      lossttestvsdiploid_pval <- t.test(data_seg$logr,mu=log2(0.75),alternative="less")$p.value 
      
      d$amplification_called_ttestvsdiploid[i] <- (ampttestvsdiploid_pval < 0.01) 
      d$gain_called_ttestvsdiploid[i] <- ((gainttestvsdiploid_pval < 0.01))
      d$loss_called_ttestvsdiploid[i] <- (lossttestvsdiploid_pval < 0.01)
      
    } else {
      
      d$amplification_called_ttestvsdiploid[i] <- NA
      d$gain_called_ttestvsdiploid[i] <- NA
      d$loss_called_ttestvsdiploid[i] <- NA
      
    }
    
    ### Adding in LOH event calls
    
    d$LOH_called[i] <- ifelse((round(d$cn_b[i]) == 0) & (round(d$cn_a[i]) !=0),TRUE,FALSE) 
    
    ### Adding in homozygous deletion calls
    
    d$homodel_called[i] <- ifelse((round(d$cn_b[i]) == 0) & (round(d$cn_a[i]) ==0),TRUE,FALSE) 
    
  }
  
  return(d) # returning the whole dataframe at end
  
}
