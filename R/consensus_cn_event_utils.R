#' Consensus copy number event calling utility functions
#' @param cn_event_calls Dataframe with copy number event calls at a sample level
#' @param consensus_events Dataframe with consensus event calls based on segment level data

# Function initialising a dataframe with consensus information on each segment
create_consensus_dataframe <- function(cn_event_calls) {
  
  consensus_events <- cn_event_calls[!duplicated(cn_event_calls[c("seqnames","start","end")]),c("seqnames","start","end","width")]
  
  consensus_events$is_relative_amplification_mean_clonal <- FALSE ; consensus_events$is_absolute_amplification_mean_clonal <- FALSE
  consensus_events$is_relative_amplification_mean_subclonal <- FALSE ; consensus_events$is_absolute_amplification_mean_subclonal <- FALSE
  consensus_events$is_relative_amplification_mean_subclonalproportion <- NA ; consensus_events$is_absolute_amplification_mean_subclonalproportion <- NA
  consensus_events$is_relative_gain_mean_clonal <- FALSE ; consensus_events$is_absolute_gain_mean_clonal <- FALSE
  consensus_events$is_relative_gain_mean_subclonal <- FALSE ; consensus_events$is_absolute_gain_mean_subclonal <- FALSE
  consensus_events$is_relative_gain_mean_subclonalproportion <- NA ; consensus_events$is_absolute_gain_mean_subclonalproportion <- NA
  consensus_events$is_relative_loss_mean_clonal <- FALSE ; consensus_events$is_absolute_loss_mean_clonal <- FALSE
  consensus_events$is_relative_loss_mean_subclonal <- FALSE ; consensus_events$is_absolute_loss_mean_subclonal <- FALSE
  consensus_events$is_relative_loss_mean_subclonalproportion <- NA ; consensus_events$is_absolute_loss_mean_subclonalproportion <- NA
  
  consensus_events$is_relative_amplification_ttest_clonal <- FALSE ; consensus_events$is_absolute_amplification_ttest_clonal <- FALSE
  consensus_events$is_relative_amplification_ttest_subclonal <- FALSE ; consensus_events$is_absolute_amplification_ttest_subclonal <- FALSE
  consensus_events$is_relative_amplification_ttest_subclonalproportion <- NA ; consensus_events$is_absolute_amplification_ttest_subclonalproportion <- NA
  consensus_events$is_relative_gain_ttest_clonal <- FALSE ; consensus_events$is_absolute_gain_ttest_clonal <- FALSE
  consensus_events$is_relative_gain_ttest_subclonal <- FALSE ; consensus_events$is_absolute_gain_ttest_subclonal <- FALSE
  consensus_events$is_relative_gain_ttest_subclonalproportion <- NA ; consensus_events$is_absolute_gain_ttest_subclonalproportion <- NA
  consensus_events$is_relative_loss_ttest_clonal <- FALSE ; consensus_events$is_absolute_loss_ttest_clonal <- FALSE
  consensus_events$is_relative_loss_ttest_subclonal <- FALSE ; consensus_events$is_absolute_loss_ttest_subclonal <- FALSE
  consensus_events$is_relative_loss_ttest_subclonalproportion <- NA ; consensus_events$is_absolute_loss_ttest_subclonalproportion <- NA
  
  consensus_events$is_LOH_clonal <- FALSE 
  consensus_events$is_LOH_subclonal <- FALSE 
  consensus_events$is_LOH_subclonalproportion <- NA 
  consensus_events$is_homozygous_deletion_clonal <- FALSE 
  consensus_events$is_homozygous_deletion_subclonal <- FALSE 
  consensus_events$is_homozygous_deletion_subclonalproportion <- NA 
  consensus_events$is_ai_clonal <- FALSE 
  consensus_events$is_ai_subclonal <- FALSE 
  consensus_events$is_ai_subclonalproportion <- NA 
  
  consensus_events$is_msai <- FALSE
  
  consensus_events
}

# Function to calculate consensus events
calc_consensus <- function(x) {
  frequencytable <- ddply(cn_event_calls, .(cn_event_calls[,x], cn_event_calls$seqnames, cn_event_calls$start), nrow)
  colnames(frequencytable) <- c("event","chrom","start","frequency")
  
  for (i in 1:nrow(frequencytable)) {
    if ((frequencytable[,"event"][i] == TRUE) & (frequencytable[,"frequency"][i] == sample_number) & (!is.na(frequencytable[,"event"][i]))) {
      clonalitycall <- paste0(x,"_clonal")
      consensus_events[which((consensus_events$seqnames == frequencytable$chrom[i]) & 
                               (consensus_events$start == frequencytable$start[i])),clonalitycall] <- TRUE
    } else if ((frequencytable[,"event"][i] == TRUE) & (frequencytable[,"frequency"][i] != sample_number) & (!is.na(frequencytable[,"event"][i]))) {
      clonalitycall <- paste0(x,"_subclonal")
      consensus_events[which((consensus_events$seqnames == frequencytable$chrom[i]) & 
                               (consensus_events$start == frequencytable$start[i])),clonalitycall] <- TRUE
      subclonalityprop <- paste0(x,"_subclonalproportion")
      consensus_events[which((consensus_events$seqnames == frequencytable$chrom[i]) & 
                               (consensus_events$start == frequencytable$start[i])),subclonalityprop] <- ((frequencytable[,"frequency"][i])/sample_number)
    } 
  }
  consensus_events
}

# Function duplicating information without msai into the msai calls column in advance of processing
duplicate_calls_to_msai_columns <- function(consensus_events) {
  
  consensus_events$is_relative_amplification_mean_clonal_msai <- consensus_events$is_relative_amplification_mean_clonal 
  consensus_events$is_absolute_amplification_mean_clonal_msai <- consensus_events$is_absolute_amplification_mean_clonal
  consensus_events$is_relative_amplification_mean_subclonal_msai <- consensus_events$is_relative_amplification_mean_subclonal 
  consensus_events$is_absolute_amplification_mean_subclonal_msai <- consensus_events$is_absolute_amplification_mean_subclonal
  consensus_events$is_relative_gain_mean_clonal_msai <- consensus_events$is_relative_gain_mean_clonal 
  consensus_events$is_absolute_gain_mean_clonal_msai <- consensus_events$is_absolute_gain_mean_clonal
  consensus_events$is_relative_gain_mean_subclonal_msai <- consensus_events$is_relative_gain_mean_subclonal  
  consensus_events$is_absolute_gain_mean_subclonal_msai <- consensus_events$is_absolute_gain_mean_subclonal
  consensus_events$is_relative_loss_mean_clonal_msai <- consensus_events$is_relative_loss_mean_clonal 
  consensus_events$is_absolute_loss_mean_clonal_msai <- consensus_events$is_absolute_loss_mean_clonal
  consensus_events$is_relative_loss_mean_subclonal_msai <- consensus_events$is_relative_loss_mean_subclonal
  consensus_events$is_absolute_loss_mean_subclonal_msai <- consensus_events$is_absolute_loss_mean_subclonal
  
  consensus_events$is_relative_amplification_ttest_clonal_msai <- consensus_events$is_relative_amplification_ttest_clonal 
  consensus_events$is_absolute_amplification_ttest_clonal_msai <- consensus_events$is_absolute_amplification_ttest_clonal
  consensus_events$is_relative_amplification_ttest_subclonal_msai <- consensus_events$is_relative_amplification_ttest_subclonal 
  consensus_events$is_absolute_amplification_ttest_subclonal_msai <- consensus_events$is_absolute_amplification_ttest_subclonal
  consensus_events$is_relative_gain_ttest_clonal_msai <- consensus_events$is_relative_gain_ttest_clonal 
  consensus_events$is_absolute_gain_ttest_clonal_msai <- consensus_events$is_absolute_gain_ttest_clonal
  consensus_events$is_relative_gain_ttest_subclonal_msai <- consensus_events$is_relative_gain_ttest_subclonal  
  consensus_events$is_absolute_gain_ttest_subclonal_msai <- consensus_events$is_absolute_gain_ttest_subclonal
  consensus_events$is_relative_loss_ttest_clonal_msai <- consensus_events$is_relative_loss_ttest_clonal 
  consensus_events$is_absolute_loss_ttest_clonal_msai <- consensus_events$is_absolute_loss_ttest_clonal
  consensus_events$is_relative_loss_ttest_subclonal_msai <- consensus_events$is_relative_loss_ttest_subclonal
  consensus_events$is_absolute_loss_ttest_subclonal_msai <- consensus_events$is_absolute_loss_ttest_subclonal
  
  consensus_events$is_LOH_clonal_msai <- consensus_events$is_LOH_clonal_msai 
  consensus_events$is_LOH_subclonal_msai <- consensus_events$is_LOH_subclonal_msai
  consensus_events$is_ai_clonal_msai <- consensus_events$is_ai_clonal_msai
  consensus_events$is_ai_subclonal_msai <- consensus_events$is_ai_subclonal_msai
  
  consensus_events
  
}

### Redefining clonal events as subclonal if the segment has MSAI
clonality_change_with_msai <- function(x) {
  clonalcall <- paste0(x,"_clonal_msai")
  subclonalcall <- paste0(x,"_subclonal_msai")
  for (i in 1:nrow(consensus_events)) {
    if ((consensus_events$is_msai[i] == TRUE) & (consensus_events[,clonalcall][i] == TRUE)) {
      consensus_events[,clonalcall][i] <- FALSE
      consensus_events[,subclonalcall][i] <- TRUE 
    }
  }
  consensus_events
}
