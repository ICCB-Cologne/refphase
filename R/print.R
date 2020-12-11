#' print refphase object
#'
#' @param refobj refphase output object
#' @method print RefphaseOutput
#' @export

print.RefphaseOutput = function(refobj, cn_event_type='relative', cn_event_test='mean') {
  nsamples = nrow(refobj$sample_data)
  nchromosomes = length(seqlevelsInUse(refobj$phased_segs[[1]]))
  nsegments = length(refobj$phased_segs[[1]])
  maxcn = 0
  maxidx = 0
  maxsamp = 0
  maxsampname = ""
  for (i in 1:length(refobj$phased_segs)) {
    totalcn = mcols(refobj$phased_segs[[i]])$cn_a + mcols(refobj$phased_segs[[i]])$cn_b
    maxtmpcn = max(totalcn)
    if (maxtmpcn > maxcn) {
      maxcn = maxtmpcn
      maxidx = which.max(totalcn)
      maxsamp = i
      maxsampname = names(refobj$phased_segs)[i]
    }
  }
  maxobj = refobj$phased_segs[[maxsamp]][maxidx,]
    
  text = c(
    sprintf("Refphase output for run %s with unique ID: %s", refobj$name, refobj$hash), 
    sprintf("%d samples: %s", nsamples, paste(refobj$sample_data$sample_id, collapse=', ')),
    sprintf("%d chromosome(s), %d segments", nchromosomes, nsegments),
    sprintf("Highest CN=%d in sample %s (chr. %s:%d-%d)", maxcn, maxsampname, seqnames(maxobj), start(maxobj), end(maxobj)))
  cat(text, sep='\n')
}