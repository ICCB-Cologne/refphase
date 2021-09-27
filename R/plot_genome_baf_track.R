plot_genome_baf_track <- function(data_sample, segs_sample, chrom_info, display_chromosomes = FALSE) {
  par(mar = c(1, 5, 1, 0.5), xaxs = "i")

  phasing_colour <- rep("grey", length(data_sample))
  if ("phasing" %in% colnames(GenomicRanges::mcols(data_sample))) {
    phasing_colour <- data_sample$phasing
    phasing_colour[phasing_colour == "a"] <- "orange"
    phasing_colour[phasing_colour == "b"] <- "#00c6c6" # "darkcyan" #"blue"
    phasing_colour[phasing_colour == "none"] <- "grey"
  }
  phasing_colour <- grDevices::adjustcolor(phasing_colour, 0.6)

  plot(GenomicRanges::mcols(data_sample)$abs_pos, GenomicRanges::mcols(data_sample)$baf, col = phasing_colour, ylim = c(0, 1), pch = ".", xaxt = "n", yaxt = "n", ann = FALSE)
  mtext(text = "BAF", side = 2, las = 2, line = 2.5, cex = 0.7, adj = 1)
  axis(2, seq(0, 1, 1), font = 0.7, cex.axis = 0.7)

  # Chromosome boundaries
  abline(v = chrom_info$start, lty = 2, col = "black")
  abline(h = 0.5, col = "gray", lty = 2)
  if (display_chromosomes) {
    plot_cn_text(x = chrom_info$center, y = 0.95, labels = chrom_info$label, cex = 1.)
  }
}
