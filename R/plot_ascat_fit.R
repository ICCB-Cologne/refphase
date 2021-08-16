plot_ascat_fit <- function(exper) {
  sample_ids <- exper$sample_data$sample_id

  for (sample_id in sample_ids) {
    plot_ascat_fit_sample(exper$sample_data, exper$segs, exper$snps, sample_id)
  }
}

plot_ascat_fit_sample <- function(sample_data, segs, snps, sample_id) {
  snps <- snps[[sample_id]]
  segs <- segs[[sample_id]]
  segs <- major_to_ab(segs)
  purity <- sample_data[sample_id, "purity"]
  ploidy <- sample_data[sample_id, "ploidy"]

  # Remove segments with very few SNPs, these are not reliable BAF and logR values
  het_snps <- countOverlaps(segs, snps[snps$germline_zygosity == "het"])
  segs <- segs[het_snps >= 100]

  # We need at least two segments, and more than one total copy number in order
  # to fit values
  stopifnot(length(segs) > 2 && var(segs$cn_a + segs$cn_b) != 0)

  # Find the BAF and logR for input copy nubmers
  seg_baf_logr <- mcols(per_segment_baf_logr(segs, snps))

  logr_shift <- 0
  logr_scale <- 1

  if (!is.null(attr(snps, "logr_shift"))) {
    logr_shift <- attr(snps, "logr_shift")
  }

  if (!is.null(attr(snps, "logr_scale"))) {
    logr_scale <- attr(snps, "logr_scale")
  }

  seg_baf_logr$mean_logr <- logr_shift + (seg_baf_logr$mean_logr * logr_scale)

  # Predict ASCAT copy numbers for a grid of BAF and logR values
  bafs <- seq(0.5, 1.0, length.out = 11)
  logrs <- seq(-2, 2, length.out = 21)
  plot_data <- NULL

  for (baf in bafs) {
    for (logr in logrs) {
      cn_a <- round(estimate_cn_ascat(baf, logr, purity, ploidy))
      cn_b <- round(estimate_cn_ascat(1.0 - baf, logr, purity, ploidy))

      plot_data <- rbind(plot_data, data.frame(baf = baf, logr = logr, cn_a = cn_a, cn_b = cn_b))
    }
  }

  # Plot background grid of ASCAT formula predictions, and then real data in
  # black
  plot(plot_data[, "baf"], plot_data[, "logr"],
    type = "n", xlab = "BAF", ylab =
      "logR", main = sample_id, sub = paste0(
      "ploidy = ", ploidy, " purity = ",
      purity
    ), xlim = c(0.5, 1)
  )
  text(plot_data[, "baf"], plot_data[, "logr"], label = paste0(plot_data[, "cn_a"], "/", plot_data[, "cn_b"]), col = "lightgrey", cex = 0.8)
  text(seg_baf_logr$mean_baf, seg_baf_logr$mean_logr, label = paste0(seg_baf_logr$cn_a, "/", seg_baf_logr$cn_b), col = "black")
  abline(h = 0, lty = 3)
  abline(v = 0.5, lty = 3)
}
