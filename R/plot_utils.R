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
plot_track_cn <- function(segs, changes, track_name, xlim, arm_threshold) { #, cn_events) { #TO DO: EC to add cn events?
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

  cn_text(x = GenomicRanges::start(segs) + (GenomicRanges::width(segs) / 2), y = 0, labels = full_label, cex = 0.7, col = "black")

  # Indicate if the CN has changed
  if (length(changes) > 0) {
    segments(
      x0 = GenomicRanges::start(changes), y0 = -0.98,
      x1 = GenomicRanges::end(changes), col = "yellow", lwd = 4, lend = 1
    )
  }
}


#' Plot a logr track for a single chromosome and sample
#'
#' @param data_sample SNP data for the sample we are plotting (including logr)
#' @param segs_sample Segmentation for the sample we are plotting
#' @param xlim min and max genomic positions to plot with 1 as the start of the
#'   chromosome
#' @param ytrim trim this percent of logr values, to reduce the impact of
#'   having a few outliers
#' @param max_values downsample the positions to a maximum of this number of
#'   positions
#' @param cn_event_calls Sample table with copy number event calls
#' @param samplename Sample name
#' @param arm_threshold genomic position of p-q arm
plot_track_logr <- function(data_sample, segs_sample = NA, xlim, ytrim = 0.001, max_values, cn_event_calls, samplename, arm_threshold) {
  par(mar = c(0.1, 5, 0.1, 1))

  if (!missing(max_values)) {
    data_sample <- data_sample[sample.int(nrow(data_sample), min(max_values, length(data_sample)))]
  }

  logr <- GenomicRanges::mcols(data_sample)$logr
  pos <- GenomicRanges::start(data_sample)

  # Trim away the top and bottom % of values when plotting
  if (ytrim > 0) {
    ylim <- quantile(logr, probs = c(ytrim, 1 - ytrim))
  } else {
    ylim <- c(min(logr), max(logr))
  }

  plot(pos, logr, ylab = "logR", xaxt = "n", col = grDevices::adjustcolor("darkgrey", 0.2), pch = 16, cex = 0.75, ylim = c(min(c(-2, ylim[[1]])), max(c(2, ylim[[2]]))), xlim = xlim)

  # Skip everything related to the segmentation if we don't supply one
  if (length(segs_sample) == 1 && is.na(segs_sample)) {
    return
  }
  
  abline(v = unique(c(GenomicRanges::start(segs_sample), GenomicRanges::end(segs_sample))), lty = 2, col = "black") #dashed vertical lines at ends of segs for chromosome.pdf
  abline(v = arm_threshold, lty = 1, lwd = 2, col = "black") #separating the p and q arm
  abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "amplification_logRthreshold"]), lty = 2, col = "darkred") # line for logR amplifications
  abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "gain_logRthreshold"]), lty = 2, col = "red") # line for logR gains
  abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "loss_logRthreshold"]), lty = 2, col = "blue") # line for logR losses
  
  # Fit a loess regression line
  fit <- stats::loess(logr ~ pos, span = 0.05)
  points(x = pos, y = stats::predict(fit, pos), col = "black", pch = ".")

  # Plot per-segment loess smoothed lines
  min_points <- 1
  for (seg_idx in seq_len(length(segs_sample))) {
    seg <- segs_sample[seg_idx]
    data_seg <- IRanges::subsetByOverlaps(data_sample, seg)

    segments(
      x0 = GenomicRanges::start(seg), y0 = mean(GenomicRanges::mcols(data_seg)$logr),
      x1 = GenomicRanges::end(seg), col = "black", lwd = 1, lend = 1
    )
  }
}

plot_track_baf <- function(data_sample, segs_sample, msai, xlim, arm_threshold) {
  par(mar = c(0.1, 5, 0.1, 1))

  # Remove homozygous positions, if we have that information
  if ("germline_zygosity" %in% colnames(GenomicRanges::mcols(data_sample))) {
    data_sample <- data_sample[data_sample$germline_zygosity == "het", ]
  }

  phasing_colour <- rep("grey", length(data_sample))
  if ("phasing" %in% colnames(GenomicRanges::mcols(data_sample))) {
    phasing_colour <- data_sample$phasing
    phasing_colour[phasing_colour == "a"] <- "orange"
    phasing_colour[phasing_colour == "b"] <- "green" #"blue"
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
    
    if ("ai_pvalue" %in% colnames(GenomicRanges::mcols(segs_sample)) && (!is.na(GenomicRanges::mcols(seg)$ai_pvalue))) {
      if(GenomicRanges::mcols(seg)$ai_pvalue < 0.05) {
        segments(
          x0 = GenomicRanges::start(seg), y0 = 1.02,
          x1 = GenomicRanges::end(seg), col = "purple", lwd = 4, lend = 1
        )
      }
    } 
  }
  
  # Indicate which sample is the reference
  if ("is_msai" %in% colnames(GenomicRanges::mcols(segs_sample)) && any(GenomicRanges::mcols(segs_sample)$is_msai)) {
    segments(
      x0 = GenomicRanges::start(segs_sample[segs_sample$is_msai]), y0 = 0.98,
      x1 = GenomicRanges::end(segs_sample[segs_sample$is_msai]), col = "green", lwd = 4, lend = 1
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
      phasing_colour <- ifelse(hap == "a", "orange", "green")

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
    labels = paste0(sample, "\n", "purity:", round(cellularity, 2), "  ploidy:", round(ploidy, 2)),
    cex = 1.3, col = "black", srt = 90
  )
}

plot_event_info <- function() {
  par(mar = c(0, 0, 0, 0))
  plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")
  
  text(
    x = 0.5, y = 0.5, adj = 0.5,
    labels = paste0("Tumour Event", "\n", "Summary", "\n", "(Raw calls)"), #get tumour ID?
    cex = 1.3, col = "black", srt = 90
  )
}

plot_chromosome_header <- function(chromosome, cex = 1.5) {
  par(mar = c(0, 0, 0, 0))
  plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")

  text(
    x = 0.5, y = 0.5, adj = 0.5, labels = paste0("Chromosome: ", chromosome),
    cex = cex, col = "black"
  )
}


#' Return the subsegments which have changed copy numbers
#'
#' Returns the portions of the query segmentation that do not have the same
#' copy number in the target segmentation.
#'
#' @param query GRanges object which we want to check for changes
#' @param target GRanges object to compare the query against
#' @return a GRanges object containing segments in the query that have changed
#'   relative to the target object
get_seg_changes_exact <- function(query, target) {
  if ("cn_a" %in% colnames(mcols(query))) {
    mcols(query)$cn_major <- round(mcols(query)$cn_a) #EC added rounding to integer state
    mcols(query)$cn_minor <- round(mcols(query)$cn_b) #EC added rounding to integer state
  }

  if ("cn_a" %in% colnames(mcols(target))) {
    mcols(target)$cn_major <- round(mcols(target)$cn_a) #EC added rounding to integer state
    mcols(target)$cn_minor <- round(mcols(target)$cn_b) #EC added rounding to integer state
  }

  merged_segs <- c(query, target)
  d <- disjoin(merged_segs, with.revmap = TRUE)
  rmap <- mcols(d)$revmap
  cns <- extractList(mcols(merged_segs)[, c("cn_major", "cn_minor")], rmap)

  identical_cns <- sapply(cns, function(y) {
    ifelse(nrow(y) == 2, identical(y[1, ], y[2, ]), FALSE)
  })

  is_changed <- d[!identical_cns]

  is_changed
}


# --------------------------------------------------------------------------
# Whole genome versions of the tracks

plot_track_logr_whole_genome <- function(data_sample, segs_sample, chrom_info, cn_event_calls, samplename) {
  par(mar = c(1, 5, 1, 0.5), xaxs = "i")
  pos <- GenomicRanges::mcols(data_sample)$abs_pos
  logr <- GenomicRanges::mcols(data_sample)$logr
  plot(pos, logr, ylab = "logR", xaxt = "n", col = grDevices::adjustcolor("darkgrey", 0.2), pch = ".", ylim = c(-3, 3),cex.axis=0.7)

  fit <- stats::loess(logr ~ pos, span = 0.001)
  points(x = pos, y = stats::predict(fit, pos), col = "black", pch = ".")
  abline(v = chrom_info$start, lty = 2, col = "black")
  cn_text(x = chrom_info$center, y = 1.5, labels = chrom_info$label, cex = 0.5)
  
  abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "amplification_logRthreshold"]), lty = 2, col = "darkred") # line for logR amplifications
  abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "gain_logRthreshold"]), lty = 2, col = "red") # line for logR gains
  abline(h = unique(cn_event_calls[cn_event_calls$sample_id == samplename, "loss_logRthreshold"]), lty = 2, col = "blue") # line for logR losses
  
}

plot_track_baf_whole_genome <- function(data_sample, segs_sample, chrom_info) {
  par(mar = c(1, 5, 0.1, 0.5), xaxs = "i") # changed bottom margin from 2 to 1

  phasing_colour <- rep("grey", length(data_sample))
  if ("phasing" %in% colnames(GenomicRanges::mcols(data_sample))) {
    phasing_colour <- data_sample$phasing
    phasing_colour[phasing_colour == "a"] <- "orange"
    phasing_colour[phasing_colour == "b"] <- "green" #"blue"
    phasing_colour[phasing_colour == "none"] <- "grey"
  }
  phasing_colour <- grDevices::adjustcolor(phasing_colour, 0.6)

  plot(GenomicRanges::mcols(data_sample)$abs_pos, GenomicRanges::mcols(data_sample)$baf, ylab = "BAF", col = phasing_colour, ylim = c(0, 1), pch = ".", xaxt = "n",yaxt="n")
  axis(2, seq(0,1,1), font=0.7,cex.axis=0.7)
  
  # Chromosome boundaries
  abline(v = chrom_info$start, lty = 2, col = "black")
}

# Plot CNs only in this track
plot_track_cn_whole_genome <- function(segs, chrom_info, xlim = c(NA, NA), max_cn = 10) {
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
      y = rep(cn_b[[i]] + 0.05, 2), col = grDevices::adjustcolor("green", 1.0), lwd = 1.5, lend = 1 #was blue
    )
  }

  abline(v = chrom_info$start, lty = 2, col = "black")
  abline(h = 0:round(max(c(cn_a, cn_b))), col = "gray", lty = 2, lwd = 0.5) # check gray a colour EC nov2020
}

# Plot CN events in this track
plot_track_cn_events_genome <- function(segs, chrom_info, xlim = c(NA, NA), max_cn = 10, cn_event_calls, sample_name) {
  par(mgp=c(3,0.5,0),mar = c(1.5, 5, 0.5, 0.5), xaxs = "i") # change borders
  num_segs <- length(segs)
  
  plot(1,
       ylim = c(
        0,
        1
       ),
       xlim = c(xlim[[1]], xlim[[2]]),
       ylab = "Events",
       col="white",
       yaxt='n',
       cex.lab=0.7,
       cex.axis=0.7
  )
  
  for (i in seq_len(length(segs))) {
    segment <- segs[i]
    chrom_start <- chrom_info[chrom_info$label == as.character(GenomicRanges::seqnames(segment)), "start"]
    if (cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),]$amplification_called_mean == TRUE) {
      rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = grDevices::adjustcolor("darkred", 1.0), border=NA) 
    } 
    else if (cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),]$gain_called_mean == TRUE) {  
      rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = grDevices::adjustcolor("red", 1.0), border = NA) 
    } 
    else if (cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),]$loss_called_mean == TRUE) {
      rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = grDevices::adjustcolor("blue", 1.0), border = NA)
    }
  }
  
  abline(v = chrom_info$start, lty = 2, col = "black")
}

plot_patient_summary_cn_track <- function(chrom_info, patient_summary, segs_sample) {
  
  consensus_events <- patient_summary[[1]]
  
  split_coords <- matrix(c(
    0, 1, 0.78, 1,
    0, 1, 0.65, 0.78,
    0, 1, 0.52, 0.65,
    0, 1, 0.39, 0.52,
    0, 1, 0.26, 0.39,
    0, 1, 0, 0.26
  ), ncol = 4, byrow = TRUE)
  eventtrack_idx <- split.screen(split_coords)
  
  screen(eventtrack_idx[[1]])
  
  par(mgp=c(3,0.5,0),mar = c(0, 5, 1, 0.5), xaxs = "i")
  xlim <- c(min(chrom_info$start),max(chrom_info$end))
  
  plot(1, # check what the 1 is doing here
       ylim = c(
         0,
         1
       ), # check effect of removing ylim
       xlim = c(xlim[[1]], xlim[[2]]), # check what these limits mean
       xaxt='n',
       yaxt='n',
       ylab = "Amplifications",
       col="white",
       cex.axis=0.7,
       cex.lab=0.3,
       las=1
  )
  
  for (i in seq_len(length(segs_sample))) {
    segment <- segs_sample[i] # using the first of all regions to extract segment information
    chrom_start <- chrom_info[chrom_info$label == as.character(GenomicRanges::seqnames(segment)), "start"]
    
    if (consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$clonalamplificationmean == TRUE) {
      rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = c("dimgray"), border=NA) 
    } 
    else if (consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$subclonalamplificationmean == TRUE) {
      height = consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$subclonalamplificationextent
      rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = c("lightgoldenrodyellow"), border = NA) 
      rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = height,col = c("darkgoldenrod1"), border = NA) 
    } 
  }
  
  abline(v = chrom_info$start, lty = 2, col = "black")
  cn_text(x = chrom_info$center, y = 0.5, labels = chrom_info$label, cex = 0.5)
  
  screen(eventtrack_idx[[2]])
  
  par(mgp=c(3,0.5,0),mar = c(0, 5, 0, 0.5), xaxs = "i")
  xlim <- c(min(chrom_info$start),max(chrom_info$end))
  
  plot(1, # check what the 1 is doing here
       ylim = c(
         0,
         1
       ), # check effect of removing ylim
       xlim = c(xlim[[1]], xlim[[2]]), # check what these limits mean
       xaxt='n',
       yaxt='n',
       ylab = "Gains",
       col="white",
       cex.axis=0.7,
       cex.lab=0.3,
       las=1
  )
  
  for (i in seq_len(length(segs_sample))) {
    segment <- segs_sample[i] # using the first of all regions to extract segment information
    chrom_start <- chrom_info[chrom_info$label == as.character(GenomicRanges::seqnames(segment)), "start"]
    
    if (consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$clonalgainmean == TRUE) {
    rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = c("dimgray"), border=NA) 
  } 
  else if (consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$subclonalgainmean == TRUE) {
    height = consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$subclonalgainextent
    rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = c("lightgoldenrodyellow"), border = NA) 
    rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = height,col = c("darkgoldenrod1"), border = NA) 
  } 
  }
  
  abline(v = chrom_info$start, lty = 2, col = "black")
  
  screen(eventtrack_idx[[3]])
  
  par(mgp=c(3,0.5,0),mar = c(0, 5, 0, 0.5), xaxs = "i")
  xlim <- c(min(chrom_info$start),max(chrom_info$end))
  
  plot(1, # check what the 1 is doing here
       ylim = c(
         0,
         1
       ), # check effect of removing ylim
       xlim = c(xlim[[1]], xlim[[2]]), # check what these limits mean
       xaxt='n',
       yaxt='n',
       ylab = "Losses",
       col="white",
       cex.axis=0.7,
       cex.lab=0.3,
       las=1
  )
    
  for (i in seq_len(length(segs_sample))) {
    segment <- segs_sample[i] # using the first of all regions to extract segment information
    chrom_start <- chrom_info[chrom_info$label == as.character(GenomicRanges::seqnames(segment)), "start"]
    
    if (consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$clonallossmean == TRUE) {
      rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = c("dimgray"), border=NA) 
    } 
    else if (consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$subclonallossmean == TRUE) {
      height = consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$subclonallossextent
      rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = c("lightgoldenrodyellow"), border = NA) 
      rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = height,col = c("darkgoldenrod1"), border = NA) 
    }
  }
    
    abline(v = chrom_info$start, lty = 2, col = "black")
    
    screen(eventtrack_idx[[4]])
    
    par(mgp=c(3,0.5,0),mar = c(0, 5, 0, 0.5), xaxs = "i")
    xlim <- c(min(chrom_info$start),max(chrom_info$end))
    
    plot(1, # check what the 1 is doing here
         ylim = c(
           0,
           1
         ), # check effect of removing ylim
         xlim = c(xlim[[1]], xlim[[2]]), # check what these limits mean
         xaxt='n',
         yaxt='n',
         ylab = "LOH",
         col="white",
         cex.axis=0.7,
         cex.lab=0.3,
         las=1
    )
    
    for (i in seq_len(length(segs_sample))) {
      segment <- segs_sample[i] # using the first of all regions to extract segment information
      chrom_start <- chrom_info[chrom_info$label == as.character(GenomicRanges::seqnames(segment)), "start"]
      
      if (consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$clonalLOH == TRUE) {
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = c("dimgray"), border=NA) 
      } 
      else if (consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$subclonalLOH == TRUE) {
        height = consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$subclonalLOHextent
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = c("lightgoldenrodyellow"), border = NA) 
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = height,col = c("darkgoldenrod1"), border = NA) 
      }
    }
    
    abline(v = chrom_info$start, lty = 2, col = "black")
    
    screen(eventtrack_idx[[5]])
    
    par(mgp=c(3,0.5,0),mar = c(0, 5, 0, 0.5), xaxs = "i")
    xlim <- c(min(chrom_info$start),max(chrom_info$end))
    
    plot(1, # check what the 1 is doing here
         ylim = c(
           0,
           1
         ), # check effect of removing ylim
         xlim = c(xlim[[1]], xlim[[2]]), # check what these limits mean
         xaxt='n',
         yaxt='n',
         ylab = "Homozygous deletions",
         col="white",
         cex.axis=0.7,
         cex.lab=0.3,
         las=1
    )
    
    for (i in seq_len(length(segs_sample))) {
      segment <- segs_sample[i] # using the first of all regions to extract segment information
      chrom_start <- chrom_info[chrom_info$label == as.character(GenomicRanges::seqnames(segment)), "start"]
      
      if (consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$clonalhomodel == TRUE) {
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = c("dimgray"), border=NA) 
      } 
      else if (consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$subclonalhomodel == TRUE) {
        height = consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$subclonalhomodelextent
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = c("lightgoldenrodyellow"), border = NA) 
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = height,col = c("darkgoldenrod1"), border = NA) 
      }
    }
    
    abline(v = chrom_info$start, lty = 2, col = "black")
    
    screen(eventtrack_idx[[6]])
    
    par(mgp=c(3,0.5,0),mar = c(2, 5, 0, 0.5), xaxs = "i")
    xlim <- c(min(chrom_info$start),max(chrom_info$end))
    
    plot(1, # check what the 1 is doing here
         ylim = c(
           0,
           1
         ), # check effect of removing ylim
         xlim = c(xlim[[1]], xlim[[2]]), # check what these limits mean
         yaxt='n',
         ylab = "MSAI",
         col="white",
         cex.axis=0.7,
         cex.lab=0.3,
         las=1
    )
    
    for (i in seq_len(length(segs_sample))) {
      segment <- segs_sample[i] # using the first of all regions to extract segment information
      chrom_start <- chrom_info[chrom_info$label == as.character(GenomicRanges::seqnames(segment)), "start"]
      
      if (consensus_events[which((consensus_events$seqnames == as.character(GenomicRanges::seqnames(segment))) & (consensus_events$start == GenomicRanges::start(segment))),]$msai == TRUE) {
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = c("purple"), border=NA) 
      } 
    }
    
    abline(v = chrom_info$start, lty = 2, col = "black")
}

plot_patient_summary_barchart <- function(patient_summary) {
  
  genome_proportions <- unlist(patient_summary[[2]][[1]])
  genome_proportions.df <- as.data.frame(genome_proportions)
  genome_proportions.df$event <- rownames(genome_proportions.df)
  
  event_scores <- round(unname(unlist(patient_summary[[2]][[2]])),2)
  event_names <- names(unlist(patient_summary[[2]][[2]]))
  
  regions <- unname(unlist(patient_summary[[3]]))
    
  split.screen(c(2, 1))
  
  eventtypevector <- c("clonalamplificationmean","subclonalamplificationmean","clonalgainmean","subclonalgainmean","clonallossmean","subclonallossmean","clonalai","subclonalai","clonalLOH","subclonalLOH","clonalamplificationmsai","subclonalamplificationmsai","clonalgainmsai","subclonalgainmsai","clonallossmsai","subclonallossmsai","clonalaimsai","subclonalaimsai","clonalLOHmsai","subclonalLOHmsai") #replace with LOH versions
  eventvector <- c("Amplifications","Gains","Losses","Allelic Imbalance","LOH","Amplifications","Gains","Losses","Allelic Imbalance","LOH") # replace last four with LOH versions
  labelsvector <- c(paste0("Events", "\n","(Raw calls)"),paste0("Events", "\n","with MSAI"))
  
  for (i in 1:2) {
    screen(i+10) # was i+9
    split_coords <- matrix(c(
      0, 0.1, 0, 1,
      0.1, 1, 0, 1
    ), ncol = 4, byrow = TRUE)
    screen_idxs <- split.screen(split_coords)
  
  screen(screen_idxs[[1]])
  par(mar = c(0, 0, 0, 0))
  plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")
    
  text(
    x = 0.5, y = 0.5, adj = 0.5,
    labels = labelsvector[i], 
    cex = 1.0, col = "black", srt = 90
    )
  
  screen(screen_idxs[[2]])
  subfiguresindex <- split.screen(c(1,6)) # will put text in 5
  for (j in 1:5) {
    screen(subfiguresindex[[j]])
    par(mar = c(3, 2, 3, 0.5))
    plots <- genome_proportions.df[which(genome_proportions.df$event %in% eventtypevector[(((i-1)*10)+(2*j-1)):(((i-1)*10)+(2*j))]),]
    barplot(genome_proportions ~ event, plots,names.arg=c("Clonal","Subclonal"),col=c("dimgray","darkgoldenrod1"),main=eventvector[((i-1)*5)+j],cex.main=0.7,cex.lab=0.7,cex.axis=0.5,cex=0.4, xlim=c(0,1),ylab = "",horiz=TRUE,las=1)
    title(xlab="Proportion of genome", mgp=c(2,1,0), cex.lab=0.5)
  }
  screen(subfiguresindex[[6]])
  par(mar = c(0, 0, 0, 0))
  plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")
  
  text(
    x = 0.5, y = 0.5, adj = 0.5,
    labels = paste0("Proportion of genome","\n","with events: ",event_scores[((i*3)-2)],"\n","\n","Proportion of genome","\n","with subclonal events: ",event_scores[((i*3)-1)],"\n","\n","Proportion of events","\n","which are subclonal: ",event_scores[((i*3))],"\n","\n","Number of regions: ",regions), 
    cex = 0.6, col = "black"
  )
  }
}

