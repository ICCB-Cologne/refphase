#' Derive patient-level copy number event summary
#'
#' @param phased_segs_cn_event_calls Dataframe containing sample level cn event calls
#' @return patient_summary with a list of segments per patient and event summary considering and not considering MSAI
make_group_summaries_list <- function(phased_segs_cn_event_calls) {

  sample_number <- length(unique(phased_segs_cn_event_calls$sample_id)) 
  consensus_events <- call_consensus_cn_events(phased_segs_cn_event_calls, sample_number=sample_number) 
  heterogeneity_scores <- events_by_genome_proportion(consensus_events)
  
  patient_summary <- list(consensus_events,heterogeneity_scores,sample_number)  
  
  patient_summary

}#end make_patient_summary <- function
