#' Consensus copy number event calling utility functions
#' @param cn_event_calls Dataframe with copy number event calls at a sample level
#' @param consensus_events Dataframe with consensus event calls based on segment level data

# Function initialising a dataframe with consensus information on each segment
create_consensus_dataframe <- function(cn_event_calls) {
  
  events <- cn_event_calls[!duplicated(cn_event_calls[c("seqnames","start","end")]),c("seqnames","start","end","width")]
  
  events$is_relative_amplification_mean_clonal <- FALSE ; events$is_absolute_amplification_mean_clonal <- FALSE
  events$is_relative_amplification_mean_subclonal <- FALSE ; events$is_absolute_amplification_mean_subclonal <- FALSE
  events$is_relative_amplification_mean_subclonal_prop <- NA ; events$is_absolute_amplification_mean_subclonal_prop <- NA
  events$is_relative_gain_mean_clonal <- FALSE ; events$is_absolute_gain_mean_clonal <- FALSE
  events$is_relative_gain_mean_subclonal <- FALSE ; events$is_absolute_gain_mean_subclonal <- FALSE
  events$is_relative_gain_mean_subclonal_prop <- NA ; events$is_absolute_gain_mean_subclonal_prop <- NA
  events$is_relative_loss_mean_clonal <- FALSE ; events$is_absolute_loss_mean_clonal <- FALSE
  events$is_relative_loss_mean_subclonal <- FALSE ; events$is_absolute_loss_mean_subclonal <- FALSE
  events$is_relative_loss_mean_subclonal_prop <- NA ; events$is_absolute_loss_mean_subclonal_prop <- NA
  
  events$is_relative_amplification_ttest_clonal <- FALSE ; events$is_absolute_amplification_ttest_clonal <- FALSE
  events$is_relative_amplification_ttest_subclonal <- FALSE ; events$is_absolute_amplification_ttest_subclonal <- FALSE
  events$is_relative_amplification_ttest_subclonal_prop <- NA ; events$is_absolute_amplification_ttest_subclonal_prop <- NA
  events$is_relative_gain_ttest_clonal <- FALSE ; events$is_absolute_gain_ttest_clonal <- FALSE
  events$is_relative_gain_ttest_subclonal <- FALSE ; events$is_absolute_gain_ttest_subclonal <- FALSE
  events$is_relative_gain_ttest_subclonal_prop <- NA ; events$is_absolute_gain_ttest_subclonal_prop <- NA
  events$is_relative_loss_ttest_clonal <- FALSE ; events$is_absolute_loss_ttest_clonal <- FALSE
  events$is_relative_loss_ttest_subclonal <- FALSE ; events$is_absolute_loss_ttest_subclonal <- FALSE
  events$is_relative_loss_ttest_subclonal_prop <- NA ; events$is_absolute_loss_ttest_subclonal_prop <- NA
  
  events$is_LOH_clonal <- FALSE 
  events$is_LOH_subclonal <- FALSE 
  events$is_LOH_subclonal_prop <- NA 
  events$is_homozygous_deletion_clonal <- FALSE 
  events$is_homozygous_deletion_subclonal <- FALSE 
  events$is_homozygous_deletion_subclonal_prop <- NA 
  events$is_ai_clonal <- FALSE 
  events$is_ai_subclonal <- FALSE 
  events$is_ai_subclonal_prop <- NA 
  
  events$is_msai <- FALSE

  #Let's add the parallel evolution events here to maitain the pattern and keep it separate from the plotting
  events$is_parallel_LOH <- FALSE
  events$is_parallel_gain <- FALSE
  events$is_parallel_loss <- FALSE
  events$is_parallel_amp <- FALSE
  #This is necessary because we may have a situation where there is a parallel gain between two samples but also a separate parallel amp
  #Beteen another two further separate samples.
  events$is_strict_parallel_gain <- FALSE

  
  events
}#end create_consensus_dataframe <- function

# Function to calculate consensus events
calc_consensus <- function(event_type, sample_cn_events, events_df, num_samples) {
  frequency_table <- ddply(sample_cn_events, .(sample_cn_events[,event_type], sample_cn_events$seqnames, sample_cn_events$start), nrow)
  colnames(frequency_table) <- c("event","chrom","start","frequency")
  
  for (j in 1:nrow(frequency_table)) {

    if ((frequency_table[,"event"][j] == TRUE) & (frequency_table[,"frequency"][j] == num_samples) & (!is.na(frequency_table[,"event"][j]))) {
      clonalitycall <- paste0(event_type,"_clonal")
      events_df[which((events_df$seqnames == frequency_table$chrom[j]) & 
                               (events_df$start == frequency_table$start[j])),clonalitycall] <- TRUE
    } else if ((frequency_table[,"event"][j] == TRUE) & (frequency_table[,"frequency"][j] != num_samples) & (!is.na(frequency_table[,"event"][j]))) {
      clonalitycall <- paste0(event_type,"_subclonal")
      events_df[which((events_df$seqnames == frequency_table$chrom[j]) & 
                               (events_df$start == frequency_table$start[j])),clonalitycall] <- TRUE
      subclonalityprop <- paste0(event_type,"_subclonal_prop")
      events_df[which((events_df$seqnames == frequency_table$chrom[j]) & 
                               (events_df$start == frequency_table$start[j])),subclonalityprop] <- ((frequency_table[,"frequency"][j]) / num_samples)
    }

  }#end for (j in 1:nrow(frequency_table)) 
  events_df
}#end calc_consensus <- function

#' Function to calculate parallel consensus events
#' 
#' @param event_type Sample information containing sample_id and segmentation path
#' @param sample_cn_events
#' @param events_df
#' @return 
#' 
calc_consensus_parallel <- function(event_type, sample_cn_events, phased_segs, events_df) {

  #So to do this I need to match up the segments with the phasing information to the cn events






}#end calc_consensus_parallel <- function

# Function duplicating information without msai into the msai calls column in advance of processing
duplicate_calls_to_msai_columns <- function(events) {
  
  events$is_relative_amplification_mean_clonal_msai <- events$is_relative_amplification_mean_clonal 
  events$is_absolute_amplification_mean_clonal_msai <- events$is_absolute_amplification_mean_clonal
  events$is_relative_amplification_mean_subclonal_msai <- events$is_relative_amplification_mean_subclonal 
  events$is_absolute_amplification_mean_subclonal_msai <- events$is_absolute_amplification_mean_subclonal
  events$is_relative_gain_mean_clonal_msai <- events$is_relative_gain_mean_clonal 
  events$is_absolute_gain_mean_clonal_msai <- events$is_absolute_gain_mean_clonal
  events$is_relative_gain_mean_subclonal_msai <- events$is_relative_gain_mean_subclonal  
  events$is_absolute_gain_mean_subclonal_msai <- events$is_absolute_gain_mean_subclonal
  events$is_relative_loss_mean_clonal_msai <- events$is_relative_loss_mean_clonal 
  events$is_absolute_loss_mean_clonal_msai <- events$is_absolute_loss_mean_clonal
  events$is_relative_loss_mean_subclonal_msai <- events$is_relative_loss_mean_subclonal
  events$is_absolute_loss_mean_subclonal_msai <- events$is_absolute_loss_mean_subclonal
  
  events$is_relative_amplification_ttest_clonal_msai <- events$is_relative_amplification_ttest_clonal 
  events$is_absolute_amplification_ttest_clonal_msai <- events$is_absolute_amplification_ttest_clonal
  events$is_relative_amplification_ttest_subclonal_msai <- events$is_relative_amplification_ttest_subclonal 
  events$is_absolute_amplification_ttest_subclonal_msai <- events$is_absolute_amplification_ttest_subclonal
  events$is_relative_gain_ttest_clonal_msai <- events$is_relative_gain_ttest_clonal 
  events$is_absolute_gain_ttest_clonal_msai <- events$is_absolute_gain_ttest_clonal
  events$is_relative_gain_ttest_subclonal_msai <- events$is_relative_gain_ttest_subclonal  
  events$is_absolute_gain_ttest_subclonal_msai <- events$is_absolute_gain_ttest_subclonal
  events$is_relative_loss_ttest_clonal_msai <- events$is_relative_loss_ttest_clonal 
  events$is_absolute_loss_ttest_clonal_msai <- events$is_absolute_loss_ttest_clonal
  events$is_relative_loss_ttest_subclonal_msai <- events$is_relative_loss_ttest_subclonal
  events$is_absolute_loss_ttest_subclonal_msai <- events$is_absolute_loss_ttest_subclonal
  
  events$is_LOH_clonal_msai <- events$is_LOH_clonal
  events$is_LOH_subclonal_msai <- events$is_LOH_subclonal
  events$is_ai_clonal_msai <- events$is_ai_clonal
  events$is_ai_subclonal_msai <- events$is_ai_subclonal
  
  events
  
}

### Redefining clonal events as subclonal if the segment has MSAI
clonality_change_with_msai <- function(x,events_df) {
  clonalcall <- paste0(x,"_clonal_msai")
  subclonalcall <- paste0(x,"_subclonal_msai")
  for (j in 1:nrow(events_df)) {
    if ((events_df$is_msai[j] == TRUE) & (events_df[,clonalcall][j] == TRUE) & (!is.na(events_df[,clonalcall][j]))) {
      events_df[,clonalcall][j] <- FALSE
      events_df[,subclonalcall][j] <- TRUE 
    }
  }#end for (j in 1:nrow(events_df)) {
  events_df
}#end clonality_change_with_msai <- function
