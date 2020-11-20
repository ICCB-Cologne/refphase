#' Whole genome plot of copy number segmentations as well as BAF and logR values
#'
#' @param sample_data Sample table with purity and ploidy information
#' @param snps logR and BAF values
#' @param cn_event_type Optional argument: Defaults to "relative". Alternative is "absolute".
#' @param cn_event_test Optional argument: Defaults to "mean". Alternative is "ttest".
#' @import graphics GenomicRanges
#' @export
plot_patient_summary <- function(sample_data, snps, cn_event_calls, patient_summary,
                                 cn_event_type = "relative", cn_event_test = "mean") {
  sample_names <- rownames(sample_data)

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
  
  # plot the patient summary barcode
  screen(2) 
  split_coords <- matrix(c(
    0, 0.1, 0, 1,
    0.1, 1, 0, 1
  ), ncol = 4, byrow = TRUE)
  split.screen(split_coords)
  screen(3)
  plot_event_info() 
  screen(4)
  plot_patient_summary_cn_track(chrom_info, patient_summary)
  
  screen(1) #bar chart for events by genome proportion
  plot_patient_summary_barchart(patient_summary)
  
  close.screen(all.screens = TRUE)
}

