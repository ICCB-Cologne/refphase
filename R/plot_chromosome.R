#' Plot copy number results per chromosome
#'
#' @param phased Output of `rphase`
#' @param chromosome Which chromosomes to plot (default = all)
#' @import graphics
#' @export
plot_chromosome <- function(snps, segs, chrom_to_plot) {

  # The BAF/LogR data along the genome
  seg_names <- names(segs)
  sample_names <- names(segs[[1]])

  # If we have phased copy numbers, use those instead
  for (seg_name in seg_names) {
    for (sample_name in sample_names) {
      if ("cpn_a" %in% colnames(GenomicRanges::mcols(segs[[seg_name]][[sample_name]]))) {
        GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$A <- GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$cpn_a
        GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$B <- GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$cpn_b
      }
      GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$CNt <- GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$A + GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$B
    }
  }

  #  # A list of copy number segmentations to plot as individual tracks
  #  seg_input_files <- strsplit(conf$segmentations, ",")[[1]]
  #  seg_names <- strsplit(conf$seg_names, ",")[[1]]

  # Set a reference for indicating changes if there is not one defined
  # Default to the last segmentation
  #  if (nchar(conf$changed_reference) == 0 || conf$changed_reference %in% conf$seg_names) {
  #    conf$changed_reference <- conf$seg_names[[length(conf$seg_names)]]
  #  }

  #  stopifnot(length(seg_input_files) == length(seg_names))

  #  segs <- list()
  #  for (seg_idx in seq_along(seg_input_files)) {
  #    seg <- read.delim(seg_input_files[[seg_idx]], sep = "\t", stringsAsFactors = FALSE)
  #
  #    # First we deal with the seg format that is used for refphase
  #    if ("nMajor" %in% colnames(seg)) {

  #      seg <- cbind(seg, cpn_total = seg$cpn_a + seg$cpn_b)
  #    }
  #    if ("cnTotal" %in% colnames(seg)) {
  #      colnames(seg)[colnames(seg) == "cnTotal"] <- "cpn_total"
  #    }
  #    seg$seg_center <- seg$startpos + ((seg$endpos - seg$startpos) / 2)
  #    # Make sure we have the data that we need to plot
  #    if (seg_idx == 1) {
  #      # We need some extra information from the first set of segmentatsions (msai + reference)
  #      stopifnot(c("sample", "chr", "startpos", "endpos", "cpn_a", "cpn_b", "is_msai", "is_reference") %in% colnames(seg))
  #    } else {
  #      stopifnot(c("sample", "chr", "startpos", "endpos", "cpn_a", "cpn_b") %in% colnames(seg))
  #    }
  #
  #    segs[[seg_idx]] <- seg
  #  }

  #  names(segs) <- seg_names

  #  sample_info <- read.delim(conf$sample_inf, sep = "\t", stringsAsFactors = FALSE, row.names = "sample")

  # We consider the first segmentation that is passed in as the "main"
  # segmentation, the one that matches the BAF/logR values and the one that is
  # marked on the BAF/logR plots (reference + msai events)
  main_seg <- segs[[1]]
  # chroms <- mixedsort(unique(sapply(segs, "[[", "chr")))

  # Assign phasing of regions with MSAI. I should directly carry over the phasing
  # from refphase instead of recalculating this here.
  #  snps <- phase_regions(snps, main_seg)
  #
  #  chroms <- 1:22
  #  sample_names <- sort(names(snps))
  #
  #  output_plot <- file.path(conf$output_dir, "all_chromosomes.pdf")
  #  pdf(output_plot, width = 10, height = 1 + 4 * length(snps))
  #
  # Just do one chromosome
  #  for (chrom_to_plot in chroms) {

  par(cex = 0.8)
  # Header: Leave space for the chromosome name
  # coordinates are: left, right, bottom, and top
  # heading_height_fraction <- 1 / (length(samples) + 0.5)
  heading_height_fraction <- 1 / (1 + 4 * length(sample_names))
  split_coords <- matrix(c(
    0, 1, 1 - heading_height_fraction, 1,
    0, 1, 0, 1 - heading_height_fraction
  ), ncol = 4, byrow = TRUE)

  #  if (conf$show_change_track)
  #    split_coords <- rbind(split_coords,
  #                          c(0, 1, 0,

  outer_screens <- split.screen(split_coords)
  screen(outer_screens[[1]])
  # Plot header
  # plot_chromosome_header(conf$patient_id, paste0("chr", chrom_to_plot))
  plot_chromosome_header("TODO", paste0("chr", chrom_to_plot))
  screen(outer_screens[[2]])

  # Split horizontally into figures for each sample
  sample_screens <- split.screen(c(length(sample_names), 1))
  for (sample_idx in seq_along(sample_names)) {
    sample_name <- sample_names[[sample_idx]]
    message("Sample: ", sample_name, " Chromosome: ", chrom_to_plot)
    data_sample <- snps[[sample_name]]
    data_sample <- data_sample[GenomicRanges::seqnames(data_sample) == chrom_to_plot]

    # Split the plotting area vertically (sample name + info on left, plots on right)
    screen(sample_screens[[sample_idx]])
    split_coords <- matrix(c(0, 0.1, 0, 1, 0.1, 1, 0, 1), ncol = 4, byrow = TRUE)
    screen_idxs <- split.screen(split_coords)

    screen(screen_idxs[[1]])
    #plot_sample_info(sample_name, sample_info[sample_name, "ploidy"], sample_info[sample_name, "purity"])
    plot_sample_info(sample_name, 0, 0)

    screen(screen_idxs[[2]])

    # Heights are in arbitrary units, and will be used to calculate fractional
    # heights of each track. Only the relative difference between heights
    # matters.
    track_heights <- c(
      30, # logR
      30, # baf
      rep(10, length(segs)), # segmentations
      10
    ) # axis

    track_height_fractions <- rev(cumsum(rev(track_heights) / sum(track_heights)))

    sub_split_coords <- matrix(c(
      rep(0, length(track_height_fractions)),
      rep(1, length(track_height_fractions)),
      c(track_height_fractions[-1], 0),
      track_height_fractions
    ), ncol = 4, byrow = FALSE)

    subfigure_idx <- split.screen(sub_split_coords)

    plot_range <- c(min(GenomicRanges::start(data_sample)), max(GenomicRanges::end(data_sample)))

    main_seg_sample <- main_seg[[sample_name]]
    main_seg_sample <- main_seg_sample[GenomeInfoDb::seqnames(main_seg_sample) == chrom_to_plot]

    # logR track
    screen(subfigure_idx[[1]])
    plot_track_logr(data_sample, main_seg_sample, xlim = plot_range)

    # BAF track
    screen(subfigure_idx[[2]])
    plot_track_baf(data_sample, main_seg_sample, xlim = plot_range)

    seg_orig <- segs[[1]][[sample_name]]
    # seg_orig <- segs[[conf$changed_reference]]
    for (seg_idx in seq_along(segs)) {
      seg <- segs[[seg_idx]][[sample_name]]
      seg_chrom <- seg[GenomeInfoDb::seqnames(seg) == chrom_to_plot]
      seg_orig_chrom <- seg_orig[GenomeInfoDb::seqnames(seg_orig) == chrom_to_plot]

      # Disable
      #seg_chrom$is_changed <- rep(FALSE, nrow(seg_chrom))
      #if (seg_idx == 1) {
      #  seg_chrom$is_changed <- get_seg_changes(seg_chrom, seg_orig_chrom)
      #}

      # Orig CNs
      screen(subfigure_idx[[2 + seg_idx]])
      plot_track_cn(seg_chrom, gsub("_", " ", seg_names[[seg_idx]]), xlim = plot_range)
    }

    # Add an x-axis with genomic co-ordinates
    screen(subfigure_idx[[3 + length(segs)]])
    plot_track_axis(plot_range)
  }

  close.screen(all.screens = TRUE)
  #  }
  #  dev.off()
}
