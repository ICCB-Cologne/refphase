plot_genome_cn_segs_track <- function(segs, chrom_info, xlim = c(NA, NA), 
  max_cn = 10, lw = 1.5, display_chromosomes = FALSE) {
  par(mar = c(2, 5, 1, 0.5), xaxs = "i")

  # Set a max CN for the sake of plotting
  cn_a <- pmin(GenomicRanges::mcols(segs)$cn_major, max_cn)
  cn_b <- pmin(GenomicRanges::mcols(segs)$cn_minor, max_cn)

  plot(1,
    ylim = c(
      min(c(0, cn_a, cn_b)),
      max(c(cn_a, cn_b))
    ),
    xlim = c(xlim[[1]], xlim[[2]]),
    xaxt = "n",
    # ylab = "Copy Number", type = "n",
    # cex.lab = 0.7,
    cex.axis = 0.7,
    col = "white",
    ann = FALSE
  )
  mtext(text = "Copy\nNumber", side = 2, las = 2, line = 2.5, cex = 0.7, adj = 0.5, padj = 0.5)
  # X-axis, right commented out as it doesn't proide useful information
  # axis(1, mgp = c(3, .3, 0), cex.axis = 0.7)

  for (i in seq_len(length(segs))) {
    segment <- segs[i]
    chrom_start <- chrom_info[chrom_info$label == as.character(GenomicRanges::seqnames(segment)), "start"]
    if (cn_a[[i]] == cn_b[[i]]) {
      alpha <- 0.5
    } else {
      alpha <- 1.0
    }

    lines(
      x = chrom_start + c(GenomicRanges::start(segment), GenomicRanges::end(segment)),
      y = rep(cn_a[[i]], 2), col = grDevices::adjustcolor("orange", alpha), lwd = lw, lend = 1
    )
    lines(
      x = chrom_start + c(GenomicRanges::start(segment), GenomicRanges::end(segment)),
      y = rep(cn_b[[i]], 2), col = grDevices::adjustcolor("darkcyan", alpha), lwd = lw, lend = 1
    )
  }

  abline(v = chrom_info$start, lty = 2, col = "black")
  abline(h = 0:round(max(c(cn_a, cn_b))), col = "gray", lty = 2, lwd = 0.5)
  if (display_chromosomes) {
    plot_cn_text(x = chrom_info$center, y = max(c(cn_a, cn_b)) - 0.5, labels = chrom_info$label, cex = 1.)
  }
}
