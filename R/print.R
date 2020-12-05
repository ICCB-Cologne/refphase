#' print refphase object
#'
#' @param refobj refphase output object
#' @method print RefphaseOutput
#' @export

print.RefphaseOutput = function(refobj, cn_event_type='relative', cn_event_test='mean') {
  text = c(
    sprintf("Refphase output for run %s with unique ID: %s", refobj$name, refobj$hash), 
    sprintf("%d samples: %s", nrow(refobj$sample_data), paste(refobj$sample_data$sample_id, collapse=', ')),
    sprintf("%d segments", length(results$phased_segs[[1]])))
  cat(text, sep='\n')
}