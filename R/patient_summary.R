## Derive patient summary

patient_summary <- function(cn_event_calls,segs) {
  
  consensus_events <- call_consensus_cn_events(cn_event_calls,segs) 
  heterogeneityscore <- proportion_genome(consensus_events)

  summarylist <- list(consensus_events,heterogeneityscore)  

}