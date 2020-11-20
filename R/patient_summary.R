## Derive patient summary

patient_summary <- function(cn_event_calls) {

  sample_number <- length(unique(cn_event_calls$sample_id)) 
  consensus_events <- call_consensus_cn_events(cn_event_calls,sample_number=sample_number) 
  heterogeneity_scores <- events_by_genome_proportion(consensus_events)
  
  patient_summary <- list(consensus_events,heterogeneity_scores,sample_number)  
  
  patient_summary
}
