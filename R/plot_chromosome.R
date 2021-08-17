#' Plot all chromosomes present in the segmentation
#'
#' @param sample_data Sample table with purity and ploidy information
#' @param snps Phased snps
#' @param segs A list of copy number segmentations
#' @param changed_reference The name or index of the segmentation that should
#' be used as the reference for indicating whether a segment has changed or not
#' (indicated with a yellow underline)
#' @import graphics
#' @export
plot_all_chromosomes <- function(sample_data,
                                 snps,
                                 segs,
                                 changed_reference,
                                 cn_event_calls,
                                 cn_event_type = "relative") {
  arm_thresholds <- c(
    chr1 = 1.25e08,
    chr2 = 9.33e07,
    chr3 = 9.10e07,
    chr4 = 5.04e07,
    chr5 = 4.84e07,
    chr6 = 6.10e07,
    chr7 = 5.99e07,
    chr8 = 4.56e07,
    chr9 = 4.90e07,
    chr10 = 4.02e07,
    chr11 = 5.37e07,
    chr12 = 3.58e07,
    chr13 = 1.79e07,
    chr14 = 1.76e07,
    chr15 = 1.90e07,
    chr16 = 3.66e07,
    chr17 = 2.40e07,
    chr18 = 1.72e07,
    chr19 = 2.65e07,
    chr20 = 2.75e07,
    chr21 = 1.32e07,
    chr22 = 1.47e07,
    chrX = 6.06e07,
    chrY = 1.25e07
  )

  # Force chromosome naming style to UCSC-style, so we can look up arm
  # thresholds in the above vector. This allows us to handle NCBI-style
  # chromosome names (e.g. 1 for chromosome 1).
  tmp_seg <- segs[[1]][[1]]
  GenomeInfoDb::seqlevelsStyle(tmp_seg) <- "UCSC"
  chromosomes <- GenomeInfoDb::seqlevelsInUse(tmp_seg)

  for (chromosome in chromosomes) {
    arm_threshold <- arm_thresholds[[chromosome]]
    plot_chromosome(
      chromosome,
      sample_data,
      snps,
      segs,
      changed_reference,
      cn_event_calls = cn_event_calls,
      arm_threshold = arm_threshold,
      cn_event_type = cn_event_type
    )
  }
}

#' Plot copy number results for a single chromosome
#'
#' @param chrom_to_plot The name of the chromosome to plot (e.g. 5)
#' @param sample_data Sample table with purity and ploidy information
#' @param snps Phased snps
#' @param segs A list of copy number segmentations
#' @param changed_reference The name or index of the segmentation that should
#' be used as the reference for indicating whether a segment has changed or not
#' (indicated with a yellow underline)
#' @import graphics
#' @export
plot_chromosome <- function(chrom_to_plot, sample_data, snps, segs, changed_reference, cn_event_calls, arm_threshold, cn_event_type = "relative") { # EC to update

  # The BAF/LogR data along the genome
  seg_names <- names(segs)
  sample_names <- names(segs[[1]])

  # Immediately subset data to the chromosome of interest only
  for (sample_name in sample_names) {
    tmp_snps <- snps[[sample_name]]
    snps[[sample_name]] <- tmp_snps[GenomicRanges::seqnames(tmp_snps) == chrom_to_plot]

    for (seg_name in seg_names) {
      tmp_seg <- segs[[seg_name]][[sample_name]]
      segs[[seg_name]][[sample_name]] <- tmp_seg[GenomicRanges::seqnames(tmp_seg) == chrom_to_plot]
    }
  }

  # If we have phased copy numbers, use those instead
  for (seg_name in seg_names) {
    for (sample_name in sample_names) {
      if ("cn_a" %in% colnames(GenomicRanges::mcols(segs[[seg_name]][[sample_name]]))) {
        GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$cn_major <- GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$cn_a
        GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$cn_minor <- GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$cn_b
      }
      GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$cn_total <- GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$cn_major + GenomicRanges::mcols(segs[[seg_name]][[sample_name]])$cn_minor
    }
  }

  # Set a reference for indicating changes if there is not one defined
  # Default to the last segmentation in the list
  if (missing(changed_reference) || !changed_reference %in% seg_names) {
    changed_reference <- seg_names[[length(seg_names)]]
  }

  # TODO: Correct segments where the MSai causes copy numbers to be flipped
  ref <- segs[[changed_reference]]
  segs_flipped <- list()
  for (seg_name in seg_names) {
    seg <- segs[[seg_name]]
    most_accurate <- perf_accuracy_bp_msai(seg, ref)
    flipped_seg <- attr(most_accurate, "seg_flipped")
    segs_flipped[[seg_name]] <- flipped_seg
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
  plot_chromosome_header(chrom_to_plot)
  screen(outer_screens[[2]])

  # Split horizontally into figures for each sample
  sample_screens <- split.screen(c(length(sample_names), 1))
  for (sample_idx in seq_along(sample_names)) {
    sample_name <- sample_names[[sample_idx]]
    data_sample <- snps[[sample_name]]
    data_sample <- data_sample[GenomicRanges::seqnames(data_sample) == chrom_to_plot]

    # Split the plotting area vertically (sample name + info on left, plots on right)
    screen(sample_screens[[sample_idx]])
    split_coords <- matrix(c(0, 0.1, 0, 1, 0.1, 1, 0, 1), ncol = 4, byrow = TRUE)
    screen_idxs <- split.screen(split_coords)

    screen(screen_idxs[[1]])
    # TODO add a legend to the plot function here
    # purple line is MSai sample and segment
    # green line is_ai TRUE (alternative ai p_value < 0.05 ?)
    # red line is reference segment
    plot_sample_info(sample_name,
      ploidy = sample_data[sample_data$sample_id == sample_name, "ploidy"],
      cellularity = sample_data[sample_data$sample_id == sample_name, "purity"]
    )

    screen(screen_idxs[[2]])

    # Heights are in arbitrary units, and will be used to calculate fractional
    # heights of each track. Only the relative difference between heights
    # matters.
    track_heights <- c(
      40, # logR
      30, # baf
      rep(7, length(segs)),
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
    plot_chrom_logr_track(data_sample, main_seg_sample, xlim = plot_range, cn_event_calls = cn_event_calls, samplename = sample_name, arm_threshold = arm_threshold, cn_event_type = cn_event_type)

    # BAF track
    screen(subfigure_idx[[2]])
    plot_chrom_baf_track(data_sample, main_seg_sample, xlim = plot_range, arm_threshold = arm_threshold)

    seg_orig <- segs[[changed_reference]][[sample_name]]
    for (seg_idx in seq_along(segs)) {
      seg <- segs[[seg_idx]][[sample_name]]
      seg_chrom <- seg[GenomeInfoDb::seqnames(seg) == chrom_to_plot]
      seg_orig_chrom <- seg_orig[GenomeInfoDb::seqnames(seg_orig) == chrom_to_plot]

      # Check which segments have changed copy numbers
      changed <- get_seg_changes_exact(segs_flipped[[seg_idx]][[sample_name]], seg_orig)

      ## Get chromosome-specific copy number events
      ## cn_events_subset <- cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == chrom_to_plot)),]

      screen(subfigure_idx[[2 + seg_idx]])
      plot_chrom_cn_track(seg_chrom, changed, gsub("_", " ", seg_names[[seg_idx]]), xlim = plot_range, arm_threshold = arm_threshold) # , cn_events_subset) # TO DO (EC)
    }

    # Add an x-axis with genomic co-ordinates
    screen(subfigure_idx[[3 + length(segs)]])
    plot_track_axis(plot_range)
  }

  close.screen(all.screens = TRUE)
}
