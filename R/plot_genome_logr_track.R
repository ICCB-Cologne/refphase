plot_genome_logr_track <- function(data_sample, segs_sample, chrom_info, cn_event_calls, samplename, cn_event_type = "relative") {

  par(mar = c(0.5, 5, 1, 0.5), xaxs = "i")
  pos <- GenomicRanges::mcols(data_sample)$abs_pos
  logr <- GenomicRanges::mcols(data_sample)$logr
  plot(pos, logr, ylab = "logR", xaxt = "n", col = grDevices::adjustcolor("darkgrey", 0.2), pch = ".", ylim = c(-2, 2),cex.axis=0.7) #ylim was -3,3

  fit <- stats::loess(logr ~ pos, span = 0.001)

  points(x = pos, y = stats::predict(fit, pos), col = "black", pch = ".")
  abline(v = chrom_info$start, lty = 2, col = "black")
  plot_cn_text(x = chrom_info$center, y = 1.5, labels = chrom_info$label, cex = 0.5)
  
  if (cn_event_type == "relative") {
  
    abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "amplification_logRthreshold"]), lty = 2, col = "darkred") # line for logR amplifications
    abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "gain_logRthreshold"]), lty = 2, col = "red") # line for logR gains
    abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "loss_logRthreshold"]), lty = 2, col = "blue") # line for logR losses
  
  } else if (cn_event_type == "absolute") {
    
    abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "amplification_logRthreshold_diploid"]), lty = 2, col = "darkred") # line for logR amplifications
    abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "gain_logRthreshold_diploid"]), lty = 2, col = "red") # line for logR gains
    abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "loss_logRthreshold_diploid"]), lty = 2, col = "blue") # line for logR losses 
    
  }
  
  
}#end plot_genome_logr_track <- function