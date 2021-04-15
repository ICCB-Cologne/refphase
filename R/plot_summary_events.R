# --------------------------------------------------------------------------
# Collapse patient events tracks (amp, gain, loss) for each sample on top of each other 

#' Plot tracks summarising clonality of events across the genome at a patient level
#'
#' @param chrom_info chromosome information
#' @param patient_summary Patient summary list object containing consensus event information
#' @param cn_event_type Optional argument: Defaults to "relative". Alternative is "absolute".
#' @param cn_event_test Optional argument: Defaults to "mean". Alternative is "ttest".
#' @return a GRanges object containing segments in the query that have changed
#'   relative to the target object
plot_summary_events <- function(seg, snps, cn_event_calls,
                                          cn_event_type = "relative", cn_event_test = "mean") {
  
  sample_names <- names(seg)
  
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
  
  split.screen(c(length(sample_names),1)) 
  
  for (sample_idx in seq_along(sample_names)) {
    
    sample_name <- sample_names[[sample_idx]]
    data_sample <- snps[[sample_name]]
    segs_sample <- seg[[sample_name]]
    
    # Split the plotting area vertically (sample name + info on left, plots on right)
    screen(sample_idx) 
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
    
    # Adjust all positions to genome-wide absolute positions
    GenomicRanges::mcols(data_sample)$abs_pos <- GenomicRanges::start(data_sample) + chrom_starts[as.character(GenomicRanges::seqnames(data_sample))]
    
    # Copy number event track
    plot_genome_cn_events_track(segs_sample, chrom_info, xlim = c(min(GenomicRanges::mcols(data_sample)$abs_pos), max(GenomicRanges::mcols(data_sample)$abs_pos)), cn_event_calls=cn_event_calls, sample_name=sample_name)

  }#end for (sample_idx in seq_along(sample_names)) {
  close.screen(all.screens = TRUE)



}#end plot_summary_events