#' plot refphase object
#'
#' @param refobj refphase output object
#' @import graphics GenomicRanges
#' @method plot RefphaseOutput
#' @export

plot.RefphaseOutput = function(refobj, cn_event_type='relative', cn_event_test='mean') {
  plot_genome(refobj$sample_data, refobj$phased_snps, refobj$phased_segs, refobj$cn_event_calls, refobj$patient_summary, 
                     cn_event_type=cn_event_type, cn_event_test=cn_event_test)
}