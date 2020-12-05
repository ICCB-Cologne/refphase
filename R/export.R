#' plot refphase object
#'
#' @param refobj refphase output object
#' @import readr
#' @export

export = function(refobj, output_folder, output_format='summary') {
  if (class(refobj)!='RefphaseOutput') {
    stop('Not a refphase output object.')
  }
  prefix = .name_to_prefix(refobj$name)
  message('Writing SNPs.')
  write_snps(refobj$phased_snps, file=sprintf('%s/%s_refphase_snps.tsv', output_folder, prefix))
  message('Writing segments.')
  write_segs(refobj$phased_segs, refobj$cn_event_calls, file=sprintf('%s/%s_refphase_segments.tsv', output_folder, prefix), output_format=output_format)
}