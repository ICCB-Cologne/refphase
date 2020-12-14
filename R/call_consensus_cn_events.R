#' Creating patient-level copy number event calls from sample-level calls
#' @param cn_event_calls Dataframe with copy number event calls at a sample level
#' @param sample_number Number of samples for that patient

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

  #Todo refactor the events_vectors and the dataframe of events below to be a single dataframe 
  cn_event_category_cols_df <- data.frame(relative_mean_test = c("is_relative_amplification_mean",
  "is_relative_gain_mean",
  "is_relative_loss_mean"),
  absolute_mean_test = c("is_absolute_amplification_mean",
  "is_absolute_gain_mean",
  "is_absolute_loss_mean"),
  relative_ttest = c("is_relative_amplification_ttest",
  "is_relative_gain_ttest",
  "is_relative_loss_ttest"),
  absolute_ttest = c("is_absolute_amplification_ttest",
  "is_absolute_gain_ttest",
  "is_absolute_loss_ttest"),
  stringsAsFactors = FALSE)
  rownames(cn_event_category_cols_df) <- c("amplification", "gain", "loss")
  
  # Defining MSAI events on a patient level

  msai_frequency_table <- plyr::ddply(phased_segs_cn_event_calls, plyr::.(phased_segs_cn_event_calls$is_msai, phased_segs_cn_event_calls$seqnames, phased_segs_cn_event_calls$start), nrow)
  colnames(msai_frequency_table) <- c("is_msai","chrom","start","frequency")
  
  for (i in 1:nrow(msai_frequency_table)) {

    if ((msai_frequency_table$is_msai[i] == TRUE)) {

      consensus_events[which((consensus_events$seqnames == msai_frequency_table$chrom[i]) & (consensus_events$start == msai_frequency_table$start[i])),]$is_msai <- TRUE

      }

  }#end for (i in 1:nrow(msai_frequency_table)) {
  
  consensus_events <- initialise_msai_columns(consensus_events)
  
  events_vector_msai <- c("is_relative_amplification_mean","is_absolute_amplification_mean","is_relative_gain_mean","is_absolute_gain_mean","is_relative_loss_mean","is_absolute_loss_mean",
                     "is_relative_amplification_ttest","is_absolute_amplification_ttest","is_relative_gain_ttest","is_absolute_gain_ttest","is_relative_loss_ttest","is_absolute_loss_ttest",
                     "is_ai","is_LOH")
  
  for (i in events_vector_msai) {

    consensus_events <- accounting_for_msai(x=i,events_df=consensus_events)

  }#end for (i in events_vector_msai) {


  #Adding parallel evolution information 
  consensus_events <- calc_consensus_parallel(modifiable_events_df = consensus_events, phased_segs_cn_event_calls, cn_event_category_cols_df)
  
  #Creating a consensus column combining loss and LOH information to match the Watkins et al. 2020 Nature paper loss definition
  consensus_events <- combine_loss_and_LOH_calls(consensus_events)
  
  consensus_events

}#end call_consensus_cn_events <- function

