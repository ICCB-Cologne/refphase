#' Creating patient-level copy number event calls from sample-level calls
#' @param cn_event_calls Dataframe with copy number event calls at a sample level
#' @param sample_number Number of samples for that patient
#TODO: Add plyr to environment #EC 20201119
library(plyr) 

call_consensus_cn_events <- function(cn_event_calls, sample_number) {
  
  # initialising a dataframe with consensus information on each segment
  consensus_events <- create_consensus_dataframe(cn_event_calls)
  
  # events vector to apply consensus functions to
  events_vector <- c("is_relative_amplification_mean","is_absolute_amplification_mean","is_relative_gain_mean","is_absolute_gain_mean","is_relative_loss_mean","is_absolute_loss_mean",
                     "is_relative_amplification_ttest","is_absolute_amplification_ttest","is_relative_gain_ttest","is_absolute_gain_ttest","is_relative_loss_ttest","is_absolute_loss_ttest",
                      "is_ai","is_LOH","is_homozygous_deletion")
  
  for (i in events_vector) {

    consensus_events <- calc_consensus(x=i,sample_cn_events=cn_event_calls,events_df = consensus_events, samples = sample_number)

  }
  
  # Defining MSAI events on a patient level

  msai_frequency_table <- ddply(cn_event_calls, .(cn_event_calls$is_msai, cn_event_calls$seqnames, cn_event_calls$start), nrow)
  colnames(msai_frequency_table) <- c("is_msai","chrom","start","frequency")
  
  for (i in 1:nrow(msai_frequency_table)) {

    if ((msai_frequency_table$is_msai[i] == TRUE)) {

      consensus_events[which((consensus_events$seqnames == msai_frequency_table$chrom[i]) & (consensus_events$start == msai_frequency_table$start[i])),]$is_msai <- TRUE

      }

  }
  
  consensus_events <- duplicate_calls_to_msai_columns(consensus_events)
  
  events_vector_msai <- c("is_relative_amplification_mean","is_absolute_amplification_mean","is_relative_gain_mean","is_absolute_gain_mean","is_relative_loss_mean","is_absolute_loss_mean",
                     "is_relative_amplification_ttest","is_absolute_amplification_ttest","is_relative_gain_ttest","is_absolute_gain_ttest","is_relative_loss_ttest","is_absolute_loss_ttest",
                     "is_ai","is_LOH")
  
  for (i in events_vector_msai) {

    consensus_events <- clonality_change_with_msai(x=i,events_df=consensus_events)

  }
  
consensus_events
}

