#' Creating patient-level copy number event calls from sample-level calls
#' @param cn_event_calls Dataframe with copy number event calls at a sample level
#' @param sample_number Number of samples for that patient
#TODO: Add plyr to environment #EC 20201119
library(plyr) 

call_consensus_cn_events <- function(phased_segs_cn_event_calls, sample_number) {
  
  # initialising a dataframe with consensus information on each segment
  consensus_events <- create_consensus_dataframe(phased_segs_cn_event_calls)
  
  # events vector to apply consensus functions to
  events_vector <- c("is_relative_amplification_mean","is_absolute_amplification_mean","is_relative_gain_mean","is_absolute_gain_mean","is_relative_loss_mean","is_absolute_loss_mean",
                     "is_relative_amplification_ttest","is_absolute_amplification_ttest","is_relative_gain_ttest","is_absolute_gain_ttest","is_relative_loss_ttest","is_absolute_loss_ttest",
                      "is_ai","is_LOH","is_homozygous_deletion")
  
  for (event_type_entry in events_vector) {

    consensus_events <- calc_consensus(event_type = event_type_entry, 
                                       sample_cn_events = phased_segs_cn_event_calls,
                                       events_df = consensus_events,
                                       num_samples = sample_number)

  }#end  for (event_type_entry in events_vector) {
      #Let's add the parallel evolution events here to maitain the pattern and keep it separate from the plotting
  # events$is_parallel_LOH <- FALSE
  # events$is_parallel_gain <- FALSE
  # events$is_parallel_loss <- FALSE
  # events$is_parallel_amp <- FALSE
  #This is necessary because we may have a situation where there is a parallel gain between two samples but also a separate parallel amp
  # #Beteen another two further separate samples.
  # events$is_strict_parallel_gain <- FALSE
  # parallel_events_vector = c("is_parallel_LOH", "is_parallel_gain", "is_parallel_loss", "is_parallel_amp", "is_strict_parallel_gain")
  # phased_segs_with_cn_event_calls

  # parallel_summary_events =  phased_segs_with_cn_event_calls %>%
  #   group_by(seqnames, start, end) %>%
  #   summarize()
  #   mutate(maj_cn_a_LOH = is_LOH 
  #          maj_cn_b_LOH = 
  #          maj_cn_a_gain =
  #          maj_cn_b_gain =
  #          maj_cn_a_loss =
           
           
  #           parallel_LOH = length(is_LOH
    #So now we want to 




  
                  

  # for (event_type_entry in parallel_events_vector) {

  #   calc_consensus_parallel(event_type = event_type_entry,
  #                           sample_cn_events = cn_event_calls,
  #                           phased_segs = phased_segs, 
  #                           events_df = consensus_events) 


  # }#end for (event_type_entry in parallel_events_vector) {

  
  # Defining MSAI events on a patient level

  msai_frequency_table <- ddply(phased_segs_cn_event_calls, .(phased_segs_cn_event_calls$is_msai, phased_segs_cn_event_calls$seqnames, phased_segs_cn_event_calls$start), nrow)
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

