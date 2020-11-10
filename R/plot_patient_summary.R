#' Whole genome plot of copy number segmentations as well as BAF and logR values
#'
#' @param sample_data Sample table with purity and ploidy information
#' @param snps logR and BAF values
#' @param seg copy number segmentation with phased or unphased copy numbers
#' @import graphics GenomicRanges
#' @export
plot_patient_summary <- function(sample_data, snps, seg, cn_event_calls, patient_summary) {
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
  }
  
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
  split.screen(matrix(c(0,0, 1,1, 0,.7, .7,1), ncol=4))
  
  sample_name <- sample_names[[1]]
  data_sample <- snps[[sample_name]]
  segs_sample <- seg[[sample_name]]
  
  # plot the patient summary barcode
  screen(2) # check screen number EC 21102020
  split_coords <- matrix(c(
    0, 0.1, 0, 1,
    0.1, 1, 0, 1
  ), ncol = 4, byrow = TRUE)
  split.screen(split_coords)
  screen(3)
  plot_event_info() # check why not working
  screen(4)
  plot_patient_summary_cn_track(chrom_info, patient_summary, segs_sample = segs_sample)
  
  screen(1) #bar chart for events by genome proportion
  plot_patient_summary_barchart(patient_summary)
  
  close.screen(all.screens = TRUE)
}

