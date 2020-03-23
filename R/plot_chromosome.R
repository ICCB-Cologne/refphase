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

  # Set a reference for indicating changes if there is not one defined
  # Default to the last segmentation
  changed_reference <- "joint"
  if (nchar(changed_reference) == 0 || !changed_reference %in% seg_names) {
    changed_reference <- seg_names[[length(seg_names)]]
  }

  # We consider the first segmentation that is passed in as the "main"
  # segmentation, the one that matches the BAF/logR values and the one that is
  # marked on the BAF/logR plots (reference + msai events)
  main_seg <- segs[[1]]
  # chroms <- mixedsort(unique(sapply(segs, "[[", "chr")))

  par(cex = 0.8)
  # Header: Leave space for the chromosome name
  # coordinates are: left, right, bottom, and top
  # heading_height_fraction <- 1 / (length(samples) + 0.5)
  heading_height_fraction <- 1 / (1 + 4 * length(sample_names))
  split_coords <- matrix(c(
    0, 1, 1 - heading_height_fraction, 1,
    0, 1, 0, 1 - heading_height_fraction
  ), ncol = 4, byrow = TRUE)

  outer_screens <- split.screen(split_coords)
  screen(outer_screens[[1]])
  # Plot header
  plot_chromosome_header("", paste0("chr", chrom_to_plot))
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

    #seg_orig <- segs[[1]][[sample_name]]
    seg_orig <- segs[[changed_reference]][[sample_name]]
    for (seg_idx in seq_along(segs)) {
      seg <- segs[[seg_idx]][[sample_name]]
      seg_chrom <- seg[GenomeInfoDb::seqnames(seg) == chrom_to_plot]
      seg_orig_chrom <- seg_orig[GenomeInfoDb::seqnames(seg_orig) == chrom_to_plot]

      # Disable
      seg_chrom$is_changed <- rep(FALSE, length(seg_chrom))
      if (seg_idx == 1) {
        seg_chrom$is_changed <- get_seg_changes(seg_chrom, seg_orig_chrom)
      }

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
