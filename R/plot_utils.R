# ------------------------------------------------------------------------
# Utility functions for plotting
# ------------------------------------------------------------------------
cn_text <- function(x, y, labels, cex = 1.5, col = "black") {
  text(x = x, y = y, labels = labels, cex = cex * 1.1, col = "white")
  text(x = x, y = y, labels = labels, cex = cex, col = col)
}

plot_track_axis <- function(xlim) {
  par(mar = c(2, 5, 0, 1))
  plot(y = c(0, 0), x = xlim, xlim = xlim, type = "n", ylab = "", xlab = "", axes = FALSE)
  axis(1, at = NULL)
}

# Plot CNs only in this track
plot_track_cn <- function(segs, track_name, xlim) {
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
  # plot(1, ylim = c(-1, 1), xlim = xlim, col = "white", ylab = paste0(short_track_name, "\n(", num_segs, ")"), xaxt = "n", yaxt = "n", cex.lab = 0.7)

  # Color the background of each segment to make it clear where there are
  # missing segments
  polygon(x = unlist(mapply(c, GenomicRanges::start(segs), GenomicRanges::end(segs), GenomicRanges::end(segs), GenomicRanges::start(segs), NA, SIMPLIFY = FALSE)), y = rep(c(rep(c(-1, 1), each = 2), NA), length(segs)), col = "grey95", border = NA)

  abline(v = unique(c(GenomicRanges::start(segs), GenomicRanges::end(segs))), lty = 2, col = "black")

  total_cn <- as.character(GenomicRanges::mcols(segs)[,"CNt"])
  major <- as.character(GenomicRanges::mcols(segs)[,"A"])
  minor <- as.character(GenomicRanges::mcols(segs)[,"B"])
  #full_label <- paste(total_cn, major, minor, sep = "\n")
  full_label <- paste(major, minor, sep = "\n")

  cn_text(x = GenomicRanges::start(segs) + (GenomicRanges::width(segs) / 2), y = 0, labels = full_label, cex = 0.7, col = "black")

  # Indicate if the CN has changed
  if ("is_changed" %in% colnames(mcols(segs)) && any(segs$is_changed)) {
    segments(
      x0 = GenomicRanges::start(segs)[mcols(segs)$is_changed], y0 = -0.98,
      x1 = GenomicRanges::end(segs)[mcols(segs)$is_changed], col = "yellow", lwd = 4, lend = 1
    )
  }
}


#' @param ytrim trim this percent of logr values, to reduce the impact of having a few outliers
#' @param max_values downsample the positions to a maximum of this number of positions
plot_track_logr <- function(data_sample, segs_sample, xlim, ytrim = 0.001, max_values) {
  par(mar = c(0.1, 5, 0.1, 1))

  if (!missing(max_values))
    data_sample <- data_sample[sample.int(nrow(data_sample), min(max_values, length(data_sample)))]

  logr <- GenomicRanges::mcols(data_sample)$logr
  pos <- GenomicRanges::start(data_sample)

  # Trim away the top and bottom % of values when plotting
  if (ytrim > 0) {
    ylim <- quantile(logr, probs = c(ytrim, 1 - ytrim))
  } else {
    ylim <- c(min(logr), max(logr))
  }

  plot(pos, logr, ylab = "logR", xaxt = "n", col = grDevices::adjustcolor("darkgrey", 0.2), pch = 16, cex = 0.75, ylim = c(min(c(-2, ylim[[1]])), max(c(2, ylim[[2]]))), xlim = xlim)
  abline(v = unique(c(GenomicRanges::start(segs_sample), GenomicRanges::end(segs_sample))), lty = 2, col = "black")

  # Fit a loess regression line
  fit <- stats::loess(logr ~ pos, span = 0.05)
  points(x = pos, y = stats::predict(fit, pos), col = "black", pch = ".")

  # Plot per-segment loess smoothed lines
  min_points <- 1
  for (seg_idx in seq_len(length(segs_sample))) {
    seg <- segs_sample[seg_idx]
    data_seg <- IRanges::subsetByOverlaps(data_sample, seg)

    #if (length(data_seg) < min_points)
    #  next

    segments(
      x0 = GenomicRanges::start(seg), y0 = mean(GenomicRanges::mcols(data_seg)$logr),
      x1 = GenomicRanges::end(seg), col = "black", lwd = 1, lend = 1
    )
  }
}

plot_track_baf <- function(data_sample, segs_sample, msai, xlim) {
  par(mar = c(0.1, 5, 0.1, 1))

  # Remove NA's
  #data_sample <- data_sample[!is.na(data_sample$BAF), ]

  # Remove homozygous positions, if we have that information
  if ("germline_zygosity" %in% colnames(GenomicRanges::mcols(data_sample)))
    data_sample <- data_sample[data_sample$germline_zygosity == "het",]

  phasing_colour <- rep("grey", length(data_sample))
  if ("phasing" %in% colnames(GenomicRanges::mcols(data_sample))) {
    phasing_colour <- data_sample$phasing
    phasing_colour[phasing_colour == "a"] <- "orange"
    phasing_colour[phasing_colour == "b"] <- "blue"
    phasing_colour[phasing_colour == "none"] <- "grey"
  }
  phasing_colour <- grDevices::adjustcolor(phasing_colour, 0.6)
  mcols(data_sample)$phasing_colour <- phasing_colour

  plot(GenomicRanges::start(data_sample), GenomicRanges::mcols(data_sample)$baf, ylab = "BAF", col = phasing_colour, ylim = c(0, 1), pch = 16, cex = 0.75, yaxt = "n", xaxt = "n", xlim = xlim)
  axis(2, seq(0, 1, by = 0.25))

  #message("Most common BAF values (out of ", sum(!is.na(data_sample$BAF)), ")")
  #print(tail(sort(table(data_sample$BAF)), n = 20))

  # Segment boundaries
  abline(v = unique(c(GenomicRanges::start(segs_sample), GenomicRanges::end(segs_sample))), lty = 2, col = "black")

  # Indicate which sample is the reference
  if ("is_msai" %in% colnames(GenomicRanges::mcols(segs_sample)) && any(GenomicRanges::mcols(segs_sample)$is_msai)) {

    segments(
      x0 = GenomicRanges::start(segs_sample[segs_sample$is_msai]), y0 = 1.02,
      x1 = GenomicRanges::end(segs_sample[segs_sample$is_msai]), col = "darkgreen", lwd = 4, lend = 1
    )
  }
  #cn_text(x = start(segs_sample) + (width(segs_sample) / 2), y = 0.5, labels = ifelse(segs_sample$is_msai, "msai", ""), col = "darkgreen")
  #cn_text(x = start(segs_sample) + (width(segs_sample) / 2), y = 0.5, labels = ifelse(segs_sample$is_msai, "msai", ""), col = "darkgreen")

  # Indicate which sample is the reference
  if ("is_reference" %in% colnames(GenomicRanges::mcols(segs_sample)) && any(GenomicRanges::mcols(segs_sample)$is_reference)) {
    segments(
      x0 = GenomicRanges::start(segs_sample[segs_sample$is_reference]), y0 = -0.02,
      x1 = GenomicRanges::end(segs_sample[segs_sample$is_reference]), col = "red", lwd = 4, lend = 1
    )
  }

  ## Indicate which sample is the reference
  #if ("is_ai" %in% colnames(GenomicRanges::mcols(segs_sample)) && any(GenomicRanges::mcols(segs_sample)$is_ai)) {
  #  segments(
  #    x0 = GenomicRanges::start(segs_sample[segs_sample$is_reference]), y0 = -0.02,
  #    x1 = GenomicRanges::end(segs_sample[segs_sample$is_reference]), col = "red", lwd = 4, lend = 1
  #  )
  #}

  # Plot per-segment loess smoothed lines
  for (seg_idx in seq_len(length(segs_sample))) {
    seg <- segs_sample[seg_idx]
    data_seg <- subsetByOverlaps(data_sample, seg)

    if (mcols(data_seg)$phasing[[1]] == "none")
      next

    #for (hap in unique(mcols(data_seg)$phasing)) {
    for (hap in c("a", "b")) {
      data_hap <- data_seg[mcols(data_seg)$phasing == hap, ]

      phasing_colour <- ifelse(hap == "a", "orange", "blue")

      segments(
        x0 = start(seg), y0 = mean(mcols(data_hap)$baf),
        x1 = end(seg), col = phasing_colour, lwd = 1, lend = 1
      )
    }
  }
}

# --------------------------------------------------------------------------

plot_sample_info <- function(sample, ploidy, cellularity) {
  par(mar = c(0, 0, 0, 0))
  plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")

  text(
    x = 0.5, y = 0.5, adj = 0.5,
    labels = paste0(sample, "\n", "cellularity:", round(cellularity, 2), "  ploidy:", round(ploidy, 2)),
    cex = 1.3, col = "black", srt = 90
  )
}

plot_chromosome_header <- function(sample, chromosome, cex = 1.5) {
  par(mar = c(0, 0, 0, 0))
  plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")

  text(
    x = 0.5, y = 0.5, adj = 0.5, labels = paste0(sample, " ", chromosome),
    cex = cex, col = "black"
  )
}

# ------------------------------------------------------------------------
# Calculate which segments have been changed by refphase
#
# Returns a logical vector the length of new_seg, indicating which segments in
# the new segmentation do not have the same copy number as the corresponding
# segment region in the old segmentation
get_seg_changes <- function(new_seg, old_seg) {

  ov <- findOverlaps(new_seg, old_seg)

  new_cns <- mcols(new_seg)[from(ov), c("CNt", "B", "A")]
  orig_cns <- mcols(old_seg)[to(ov), c("CNt", "B", "A")]

  na_row <- apply(is.na(orig_cns), 1, any) | apply(is.na(new_cns), 1, any)

  orig_cns <- orig_cns[!na_row, ]
  new_cns <- new_cns[!na_row, ]

  is_changed <- rep(TRUE, length(new_seg))

  seg_not_changed <- apply(as.matrix(orig_cns) == as.matrix(new_cns), 1, all)
  new_not_changed <- by(seg_not_changed, from(ov)[!na_row], all)

  is_changed[] <- !unlist(new_not_changed)

#
#
#
#
#  print("new_seg")
#  str(new_seg)
#  print("old_seg")
#  str(old_seg)
#
#  new_seg$seg_idx <- seq_len(length(new_seg))
#  gr_new <- makeGRangesFromDataFrame(new_seg,
#    keep.extra.columns = TRUE,
#    ignore.strand = FALSE,
#    seqnames.field = "chrom",
#    start.field = "startpos",
#    end.field = "endpos"
#  )
#  stopifnot(length(gr_new) == nrow(new_seg))
#
#  gr_orig <- makeGRangesFromDataFrame(old_seg,
#    keep.extra.columns = TRUE,
#    ignore.strand = FALSE,
#    seqnames.field = "chrom",
#    start.field = "startpos",
#    end.field = "endpos"
#  )
#  stopifnot(length(gr_orig) == nrow(old_seg))
#
#  ov <- findOverlaps(gr_new, gr_orig)
#  new_cns <- mcols(gr_new)[from(ov), c("cpn_total", "cpn_b", "cpn_a")]
#  orig_cns <- mcols(gr_orig)[to(ov), c("cpn_total", "cpn_b", "cpn_a")]
#
#  print(cbind(new_cns, orig_cns))
#
#  na_row <- apply(is.na(orig_cns), 1, any) | apply(is.na(new_cns), 1, any)
#
#  orig_cns <- orig_cns[!na_row, ]
#  new_cns <- new_cns[!na_row, ]
#
#  # Default to saying that the region is changed, and then identify the regions
#  # that have NOT been changed. Should deal with regions that have no
#  # overlapping segment in the original.
#  is_changed <- rep(TRUE, nrow(new_seg))
#
#  seg_not_changed <- apply(as.matrix(orig_cns) == as.matrix(new_cns), 1, all)
#  new_not_changed <- by(seg_not_changed, from(ov)[!na_row], all)
#
#  is_changed[] <- !unlist(new_not_changed)
#
#  print(cbind(new_seg, is_changed = is_changed))

  is_changed
}

get_seg_new_ai <- function(new_seg, old_seg) {
  new_seg$seg_idx <- seq(nrow(new_seg))
  gr_new <- makeGRangesFromDataFrame(new_seg,
    keep.extra.columns = TRUE,
    ignore.strand = FALSE,
    seqnames.field = "chrom",
    start.field = "startpos",
    end.field = "endpos"
  )
  stopifnot(length(gr_new) == nrow(new_seg))

  gr_orig <- makeGRangesFromDataFrame(old_seg,
    keep.extra.columns = TRUE,
    ignore.strand = FALSE,
    seqnames.field = "chrom",
    start.field = "startpos",
    end.field = "endpos"
  )
  stopifnot(length(gr_orig) == nrow(old_seg))

  ov <- findOverlaps(gr_new, gr_orig)
  new_cns <- mcols(gr_new)[from(ov), c("cpn_total", "cpn_b", "cpn_a")]
  orig_cns <- mcols(gr_orig)[to(ov), c("cpn_total", "cpn_b", "cpn_a")]

  na_row <- apply(is.na(orig_cns), 1, any) | apply(is.na(new_cns), 1, any)

  orig_cns <- orig_cns[!na_row, ]
  new_cns <- new_cns[!na_row, ]

  message("# of segments not changed=", nrow(new_cns))
  orig_cns <- as.matrix(orig_cns)
  new_cns <- as.matrix(new_cns)

  message("CN for checking new_ai")
  print(orig_cns)
  print(new_cns)

  orig_balanced <- orig_cns[, "nMinor"] == orig_cns[, "nMajor"]
  new_not_balanced <- new_cns[, "nMinor"] != new_cns[, "nMajor"]
  seg_changed <- orig_balanced & new_not_balanced
  print(seg_changed)
  print("--------------------------")
  message("# of segments not changed=", sum(!seg_changed))

  new_changed <- by(seg_changed, from(ov)[!na_row], any)
  message("# of segments changed=", sum(unlist(new_changed)))

  changed_idx <- mcols(gr_new)[from(ov)[!na_row], "seg_idx"][new_changed]
  is_changed <- FALSE
  is_changed[new_seg$seg_idx %in% changed_idx] <- TRUE

  print(is_changed)
  message("Num changed:", sum(is_changed))
  print("--------------------------")

  return(is_changed)
}

# Do reference phasing according to the reference samples that are indicated in
# the input segmentation seg
# baf_threshold could possibly be changed to account for reference bias
phase_regions <- function(snps, seg, baf_threshold = 0.5) {
  for (samp in names(snps)) {
    snps[[samp]]$phasing <- "none"
  }

  phased_regions <- seg[seg$is_reference, c("sample", "chrom", "startpos", "endpos")]
  for (region_idx in seq_len(nrow(phased_regions))) {
    region <- phased_regions[region_idx, ]

    snp_idx_region <- which(snps[[region$sample]]$chr == region$chr & snps[[region$sample]]$pos >= region$startpos & snps[[region$sample]]$pos <= region$endpos)
    snps[[region$sample]][snp_idx_region, "phasing"] <- ifelse(snps[[region$sample]][snp_idx_region, "BAF"] > baf_threshold, "a", "b")

    # Get the phasing from our reference
    for (samp in names(snps)) {
      if (samp == region$sample) {
        next
      }

      snps[[samp]][snp_idx_region, "phasing"] <- snps[[region$sample]][snp_idx_region, "phasing"]
    }
  }

  snps
}

# --------------------------------------------------------------------------
# Whole genome versions of the tracks

plot_track_logr_whole_genome <- function(data_sample, segs_sample, chrom_info) {
  par(mar = c(1, 5, 1, 0.1), xaxs = "i")
  pos <- GenomicRanges::mcols(data_sample)$abs_pos
  logr <- GenomicRanges::mcols(data_sample)$logr
  plot(pos, logr, ylab = "logR", xaxt = "n", col = grDevices::adjustcolor("darkgrey", 0.2), pch = ".", ylim = c(-3, 3))

  fit <- stats::loess(logr ~ pos, span = 0.001)
  points(x = pos, y = stats::predict(fit, pos), col = "black", pch = ".")
  # We don't have the meana right now
  # segments(x0 = segs_sample$startpos, y0 = segs_sample$median_non_hz_logr, x1 = segs_sample$endpos, col = "black")
  abline(v = chrom_info$start, lty = 2, col = "black")
  cn_text(x = chrom_info$center, y = 1.5, labels = chrom_info$label, cex = 1.0)
}

plot_track_baf_whole_genome <- function(data_sample, segs_sample, chrom_info) {
  par(mar = c(2, 5, 0.1, 0.1), xaxs = "i")

  phasing_colour <- rep("grey", length(data_sample))
  if ("phasing" %in% colnames(GenomicRanges::mcols(data_sample))) {
    phasing_colour <- data_sample$phasing
    phasing_colour[phasing_colour == "a"] <- "orange"
    phasing_colour[phasing_colour == "b"] <- "blue"
    phasing_colour[phasing_colour == "none"] <- "grey"
  }
  phasing_colour <- grDevices::adjustcolor(phasing_colour, 0.6)

  plot(GenomicRanges::mcols(data_sample)$abs_pos, GenomicRanges::mcols(data_sample)$baf, ylab = "BAF", col = phasing_colour, ylim = c(0, 1), pch = ".", xaxt = "n")

  #  # Mean segments
  #  mean_col <- ifelse(segs_sample$within_samp_cl_AI_present, "black", NA)
  #  segments(x0 = segs_sample$startpos, y0 = segs_sample$mean_BAF + 0.5, x1 = segs_sample$endpos, col = mean_col)
  #  segments(x0 = segs_sample$startpos, y0 = -1 * segs_sample$mean_BAF + 0.5, x1 = segs_sample$endpos, col = mean_col)

  # Chromosome boundaries
  abline(v = chrom_info$start, lty = 2, col = "black")
}

# Plot CNs only in this track
plot_track_cn_whole_genome <- function(segs, chrom_info, xlim = c(NA, NA), max_cn = 10) {
  par(mar = c(2, 5, 0.1, 0.1), xaxs = "i")
  num_segs <- length(segs)

  # Set a max CN for the sake of plotting
  #segs$cpn_a <- pmin(segs$cpn_a, max_cn)
  #segs$cpn_b <- pmin(segs$cpn_b, max_cn)
  cpn_a <- pmin(GenomicRanges::mcols(segs)$A, max_cn)
  cpn_b <- pmin(GenomicRanges::mcols(segs)$B, max_cn)

  plot(1,
    ylim = c(
      min(c(0, cpn_a, cpn_b)),
      max(c(cpn_a, cpn_b))
    ),
    xlim = c(xlim[[1]], xlim[[2]]),
    ylab = "Copy Number", type = "n"
  )

  for (i in seq_len(length(segs))) {
    segment <- segs[i]
    chrom_start <- chrom_info[chrom_info$label == as.character(GenomicRanges::seqnames(segment)), "start"]
    lines(x = chrom_start + c(GenomicRanges::start(segment), GenomicRanges::end(segment)),
      y = rep(cpn_a[[i]] - 0.05, 2), col = grDevices::adjustcolor("green", 0.4), lwd = 2, lend = 1)
    lines(x = chrom_start + c(GenomicRanges::start(segment), GenomicRanges::end(segment)),
      y = rep(cpn_b[[i]] + 0.05, 2), col = grDevices::adjustcolor("blue", 0.4), lwd = 2, lend = 1)
  }

  abline(v = chrom_info$start, lty = 2, col = "black")
}
