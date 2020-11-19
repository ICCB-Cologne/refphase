## Derive patient summary

patient_summary <- function(cn_event_calls,segs) {
  
  consensus_events <- call_consensus_cn_events(cn_event_calls,segs) 
  heterogeneityscores <- events_by_genome_proportion(consensus_events)
  regionnumber <- length(segs)
  
  summarylist <- list(consensus_events,heterogeneityscores,regionnumber)  
  
  summarylist
}
