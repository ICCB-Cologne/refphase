plot_genome_cn_segs_track <- function(segs, chrom_info, xlim = c(NA, NA), max_cn = 10) {

  par(mar = c(0.1, 5, 0.1, 0.5), xaxs = "i") # bottom margin was 2 originally
  num_segs <- length(segs)

  # Set a max CN for the sake of plotting
  cn_a <- pmin(GenomicRanges::mcols(segs)$cn_major, max_cn)
  cn_b <- pmin(GenomicRanges::mcols(segs)$cn_minor, max_cn)

  plot(1,
    ylim = c(
      min(c(0, cn_a, cn_b)),
      max(c(cn_a, cn_b))
    ),
    xlim = c(xlim[[1]], xlim[[2]]), 
    ylab = "Copy Number", type = "n",
    xaxt='n',
    cex.lab = 0.7,
    cex.axis = 0.7
  )

  for (i in seq_len(length(segs))) {
    segment <- segs[i]
    chrom_start <- chrom_info[chrom_info$label == as.character(GenomicRanges::seqnames(segment)), "start"]
    lines(
      x = chrom_start + c(GenomicRanges::start(segment), GenomicRanges::end(segment)),
      y = rep(cn_a[[i]] - 0.05, 2), col = grDevices::adjustcolor("orange", 1.0), lwd = 1.5, lend = 1 
    )
    lines(
      x = chrom_start + c(GenomicRanges::start(segment), GenomicRanges::end(segment)),
      y = rep(cn_b[[i]] + 0.05, 2), col = grDevices::adjustcolor("darkcyan", 1.0), lwd = 1.5, lend = 1 #was blue
    )
  }

  abline(v = chrom_info$start, lty = 2, col = "black")
  abline(h = 0:round(max(c(cn_a, cn_b))), col = "gray", lty = 2, lwd = 0.5) # check gray a colour EC nov2020
  
}#end plot_genome_cn_segs_track <- function
