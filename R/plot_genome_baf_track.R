plot_genome_baf_track <- function(snps_sample, segs_sample, chrom_info, display_chromosomes = FALSE) {
  par(mar = c(0.5, 5, 0.5, 0.5), xaxs = "i")

  GenomicRanges::mcols(snps_sample)$abs_pos <- GenomicRanges::start(snps_sample) + chrom_info[as.character(GenomicRanges::seqnames(snps_sample)), "start"]

  phasing_colour <- rep("grey", length(snps_sample))
  if ("phasing" %in% colnames(GenomicRanges::mcols(snps_sample))) {
    phasing_colour[snps_sample$phasing == "a"] <- "orange"
    phasing_colour[snps_sample$phasing == "b"] <- "#00c6c6" # "darkcyan" #"blue"
  }
  phasing_colour <- grDevices::adjustcolor(phasing_colour, alpha.f = 0.3)

  plot(GenomicRanges::mcols(snps_sample)$abs_pos, GenomicRanges::mcols(snps_sample)$baf,
    col = phasing_colour, ylim = c(0, 1), pch = 16, xaxt = "n", yaxt = "n", ann = FALSE, cex = 0.1
  )
  mtext(text = "BAF", side = 2, las = 2, line = 2.5, cex = 0.7, adj = 1)
  axis(2, seq(0, 1, 0.5), font = 0.7, cex.axis = 0.7)

  # Chromosome boundaries
  abline(v = chrom_info$start, lty = 2, col = "black")
  abline(h = 0.5, col = "gray", lty = 2)
  # if (display_chromosomes) {
  #   plot_cn_text(x = chrom_info$center, y = 0.95, labels = chrom_info$label, cex = 1.)
  # }
}
