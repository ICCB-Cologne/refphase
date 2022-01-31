plot_genome_logr_track <- function(data_sample, segs_sample, chrom_info, cn_event_calls, samplename, cn_event_type = "relative") {
  par(mar = c(0.5, 5, 0.5, 0.5), xaxs = "i")
  pos <- GenomicRanges::mcols(data_sample)$abs_pos
  logr <- GenomicRanges::mcols(data_sample)$logr
  plot(pos, logr,
    col = grDevices::adjustcolor("darkgrey", 0.2), pch = ".",
    ylim = c(-2, 2), cex.axis = 0.7, xaxt = "n", yaxt = "n", ann = FALSE
  ) # ylim was -3,3
  mtext(text = "logR", side = 2, las = 2, line = 2.5, cex = 0.7, adj = 1)

  fit <- stats::loess(logr ~ pos, span = 0.001)

  points(x = pos, y = stats::predict(fit, pos), col = "black", pch = ".", xaxt = "n", yaxt = "n", ann = FALSE)
  abline(v = chrom_info$start, lty = 2, col = "black")
  plot_cn_text(x = chrom_info$center, y = 1.5, labels = chrom_info$label, cex = 0.5)
  axis(2, c(-2, 0, 2), font = 0.7, cex.axis = 0.7)

  if (cn_event_type == "relative") {
    abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "amplification_logRthreshold"]), lty = 2, col = "darkred") # line for logR amplifications
    abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "gain_logRthreshold"]), lty = 2, col = "red") # line for logR gains
    abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "loss_logRthreshold"]), lty = 2, col = "blue") # line for logR losses
  }
}
