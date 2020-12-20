plot_chrom_baf_track <- function(data_sample, segs_sample, msai, xlim, arm_threshold) {

  par(mar = c(0.1, 5, 0.1, 1))

  # Remove homozygous positions, if we have that information
  if ("germline_zygosity" %in% colnames(GenomicRanges::mcols(data_sample))) {
    data_sample <- data_sample[data_sample$germline_zygosity == "het", ]
  }

  phasing_colour <- rep("grey", length(data_sample))
  if ("phasing" %in% colnames(GenomicRanges::mcols(data_sample))) {
    phasing_colour <- data_sample$phasing
    phasing_colour[phasing_colour == "a"] <- "orange"
    phasing_colour[phasing_colour == "b"] <- "darkcyan" #"blue"
    phasing_colour[phasing_colour == "none"] <- "grey"
  }
  phasing_colour <- grDevices::adjustcolor(phasing_colour, 0.6)
  mcols(data_sample)$phasing_colour <- phasing_colour

  plot(GenomicRanges::start(data_sample), GenomicRanges::mcols(data_sample)$baf, ylab = "BAF", col = phasing_colour, ylim = c(0, 1), pch = 16, cex = 0.75, yaxt = "n", xaxt = "n", xlim = xlim)
  axis(2, seq(0, 1, by = 0.25))

  # Segment boundaries
  abline(v = unique(c(GenomicRanges::start(segs_sample), GenomicRanges::end(segs_sample))), lty = 2, col = "black")
  abline(v = arm_threshold, lty = 1, lwd = 2, col = "black") #separating the p and q arm

  # TO DO: EC to check implementation 20/10/2020
  for (seg_idx in seq_len(length(segs_sample))) {
    seg <- segs_sample[seg_idx]
    #Show whether a sample has allelic imbalance or not
    #EC to check implementation
    #if ("ai_pvalue" %in% colnames(GenomicRanges::mcols(segs_sample)) && (!is.na(GenomicRanges::mcols(seg)$ai_pvalue))) {
    if ("is_ai" %in% colnames(GenomicRanges::mcols(segs_sample)) && (!is.na(GenomicRanges::mcols(seg)$is_ai)) && (GenomicRanges::mcols(seg)$is_ai == TRUE)) {
        if(GenomicRanges::mcols(seg)$ai_pvalue < 0.05) {
        segments(
          x0 = GenomicRanges::start(seg), y0 = 1.02,
          x1 = GenomicRanges::end(seg), col = "green", lwd = 4, lend = 1
        )
      }
    } 
  }#end for (seg_idx in seq_len(length(segs_sample))) {
  
  # Indicate whether this segment shows any msai in any region
  if ("is_msai" %in% colnames(GenomicRanges::mcols(segs_sample)) && any(GenomicRanges::mcols(segs_sample)$is_msai)) {
    segments(
      x0 = GenomicRanges::start(segs_sample[segs_sample$is_msai]), y0 = 0.98,
      x1 = GenomicRanges::end(segs_sample[segs_sample$is_msai]), col = "purple", lwd = 4, lend = 1
    )
  }
  
  # Indicate which sample is the reference
  if ("is_reference" %in% colnames(GenomicRanges::mcols(segs_sample)) && any(GenomicRanges::mcols(segs_sample)$is_reference)) {
    segments(
      x0 = GenomicRanges::start(segs_sample[segs_sample$is_reference]), y0 = -0.02,
      x1 = GenomicRanges::end(segs_sample[segs_sample$is_reference]), col = "red", lwd = 4, lend = 1
    )
  }

  # Plot per-segment loess smoothed lines
  for (seg_idx in seq_len(length(segs_sample))) {
    seg <- segs_sample[seg_idx]
    data_seg <- subsetByOverlaps(data_sample, seg)

    if (length(data_seg) < 1) {
      next
    }

    if (!"phasing" %in% colnames(mcols(data_seg))) {
      next
    }

    if (mcols(data_seg)$phasing[[1]] == "none") {
      next
    }

    for (hap in c("a", "b")) {
      data_hap <- data_seg[mcols(data_seg)$phasing == hap, ]

      #phasing_colour <- ifelse(hap == "a", "orange", "blue")
      phasing_colour <- ifelse(hap == "a", "orange", "darkcyan")
      segments(
        x0 = start(seg), y0 = mean(mcols(data_hap)$baf),
        x1 = end(seg), col = phasing_colour, lwd = 1, lend = 1
      )
    }#end for (hap in c("a", "b")) {

  }#end for (seg_idx in seq_len(length(segs_sample))) {

}#end plot_chrom_baf_track <- function