#' Whole genome plot of copy number segmentations as well as BAF and logR values
#'
#' @param sample_data Sample table with purity and ploidy information
#' @param snps logR and BAF values
#' @param seg copy number segmentation with phased or unphased copy numbers
#' @import graphics GenomicRanges
#' @export

plot_genome <- function(sample_data, snps, seg, cn_event_calls, patient_summary, 
                        cn_event_type = "relative", cn_event_test="mean") {
  sample_names <- names(seg)

  # Use phased copy numbers if we have them
  found_phased <- FALSE
  for (sample_name in sample_names) {
    if ("cn_a" %in% colnames(mcols(seg[[sample_name]]))) {
      found_phased <- TRUE
      mcols(seg[[sample_name]])$cn_major <- mcols(seg[[sample_name]])$cn_a
      mcols(seg[[sample_name]])$cn_minor <- mcols(seg[[sample_name]])$cn_b
      mcols(seg[[sample_name]])$cn_total <- mcols(seg[[sample_name]])$cn_a + mcols(seg[[sample_name]])$cn_b
    }
  }#end for (sample_name in sample_names) {


  if (found_phased) {
    message("Found phased copy numbers, using them.")
  }
  # ------------------------------------------------------------------------
  # Convert chromosomal positions to absolute positions for plotting the whole genome
  # FIXME: use absoluteRanges()
  chrom_lengths <- by(GenomicRanges::start(snps[[1]]), GenomicRanges::seqnames(snps[[1]]), max)
  chrom_ends <- cumsum(as.numeric(chrom_lengths))
  names(chrom_ends) <- names(chrom_lengths)
  chrom_starts <- c(0, chrom_ends[-length(chrom_ends)])
  names(chrom_starts) <- names(chrom_ends)

  chrom_center <- chrom_starts + (chrom_ends - chrom_starts) / 2

  # Chromosome start and end positions in genome-wide absolute positions
  chrom_info <- data.frame(
    start = chrom_starts,
    end = chrom_ends,
    center = chrom_center,
    label = names(chrom_lengths)
  )

  par(cex = 0.8)
  fraction <- 1/(nrow(sample_data) + 1)
  #split.screen(matrix(c(0,0, 1,1, 0,.2, .2,1), ncol=4)) 
  split.screen(matrix(c(0,0, 1,1, 0,fraction, fraction,1), ncol=4)) 
  
  screen(1)
  split_coords <- matrix(c(
    0, 0.1, 0, 1,
    0.1, 1, 0, 1
  ), ncol = 4, byrow = TRUE)
  split.screen(split_coords)
  
  split.screen(c(length(sample_names),1),screen=2) 
  num_subfigures <- 4 

  for (sample_idx in seq_along(sample_names)) {
    
    sample_name <- sample_names[[sample_idx]]
    data_sample <- snps[[sample_name]]
    segs_sample <- seg[[sample_name]]

    # Split the plotting area vertically (sample name + info on left, plots on right)
    screen(sample_idx + 4)
    split_coords <- matrix(c(
      0, 0.1, 0, 1,
      0.1, 1, 0, 1
    ), ncol = 4, byrow = TRUE)
    screen_idxs <- split.screen(split_coords)

    screen(screen_idxs[[1]])
    plot_sample_info(
      sample_name,
      sample_data[sample_data$sample_id == sample_name, "ploidy"],
      sample_data[sample_data$sample_id == sample_name, "purity"]
    )

    screen(screen_idxs[[2]])
    split_coords <- matrix(c(
      0, 1, 0.7, 1,
      0, 1, 0.6, 0.7,
      0, 1, 0.4, 0.6,
      0, 1, 0, 0.4
    ), ncol = 4, byrow = TRUE)
    subfigure_idx <- split.screen(split_coords)

    # Adjust all positions to genome-wide absolute positions
    GenomicRanges::mcols(data_sample)$abs_pos <- GenomicRanges::start(data_sample) + chrom_starts[as.character(GenomicRanges::seqnames(data_sample))]

    # logR track
    screen(subfigure_idx[[1]])
    plot_genome_logr_track(data_sample, segs_sample, chrom_info, cn_event_calls, samplename = sample_name, cn_event_type = cn_event_type)

    # Copy number event track
    screen(subfigure_idx[[2]])
    plot_genome_cn_events_track(segs_sample, chrom_info, xlim = c(min(GenomicRanges::mcols(data_sample)$abs_pos), max(GenomicRanges::mcols(data_sample)$abs_pos)), cn_event_calls=cn_event_calls, sample_name=sample_name, cn_event_type=cn_event_type, cn_event_test=cn_event_test)
    
    # BAF track
    screen(subfigure_idx[[3]])
    plot_genome_baf_track(data_sample, segs_sample, chrom_info)

    # Copy number track
    screen(subfigure_idx[[4]])
    plot_genome_cn_segs_track(segs_sample, chrom_info, xlim = c(min(GenomicRanges::mcols(data_sample)$abs_pos), max(GenomicRanges::mcols(data_sample)$abs_pos)))
  
  }#end for (sample_idx in seq_along(sample_names)) {
  
  # plot the patient summary event track
  screen(4) 
  plot_patient_summary_cn_track(chrom_info, patient_summary, cn_event_type, cn_event_test)
  
  screen(3)
  plot_summary_track_title(cn_event_type, cn_event_test)
  
  close.screen(all.screens = TRUE)
}#end plot_genome <- function(

