# Plot CNs only in this track
plot_chrom_cn_track <- function(segs, changes, track_name, xlim, arm_threshold) { #, cn_events) { #TO DO: EC to add cn events?

  if (missing(xlim)) {
    xlim <- c(min(GenomicRanges::start(segs)), max(GenomicRanges::end(segs)))
  }

  par(mar = c(0.1, 5, 0.1, 1), las = 1)
  num_segs <- length(segs)
  # We don't have much space for track names so let's just display the first
  # few characters
  # short_track_name <- substring(track_name, 1, 5)
  plot(1, ylim = c(-1, 1), xlim = xlim, ylab = "", col = "white", xaxt = "n", yaxt = "n", cex.lab = 0.7)
  track_name <- paste(strwrap(track_name, 15), collapse = "\n")
  mtext(paste0(track_name, "\n(", num_segs, ")"), side = 2, las = 2, cex = 0.6, line = 2, adj = 0.5)

  # Color the background of each segment to make it clear where there are
  # missing segments
  polygon(x = unlist(mapply(c, GenomicRanges::start(segs), GenomicRanges::end(segs), GenomicRanges::end(segs), GenomicRanges::start(segs), NA, SIMPLIFY = FALSE)), y = rep(c(rep(c(-1, 1), each = 2), NA), length(segs)), col = "grey95", border = NA)
  
  abline(v = unique(c(GenomicRanges::start(segs), GenomicRanges::end(segs))), lty = 2, col = "black")
  abline(v = arm_threshold, lty = 1, lwd = 2, col = "black") #separating the p and q arm

  total_cn <- as.character(round(GenomicRanges::mcols(segs)[, "cn_total"], 1))
  major <- as.character(round(GenomicRanges::mcols(segs)[, "cn_major"], 1))
  minor <- as.character(round(GenomicRanges::mcols(segs)[, "cn_minor"], 1))
  full_label <- paste(major, minor, sep = "\n")

  plot_cn_text(x = GenomicRanges::start(segs) + (GenomicRanges::width(segs) / 2), y = 0, labels = full_label, cex = 0.7, col = "black")

  # Indicate if the CN has changed
  if (length(changes) > 0) {
    segments(
      x0 = GenomicRanges::start(changes), y0 = -0.98,
      x1 = GenomicRanges::end(changes), col = "yellow", lwd = 4, lend = 1
    )
  }
}# plot_chrom_cn_track <- function
