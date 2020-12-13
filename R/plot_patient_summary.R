#' Patient summary including events tracks and heterogeneity score barcharts and numbers
#'
#' @param sample_data Sample table with purity and ploidy information
#' @param snps logR and BAF values
#' @param cn_event_type Optional argument: Defaults to "relative". Alternative is "absolute".
#' @param cn_event_test Optional argument: Defaults to "mean". Alternative is "ttest".
#' @import graphics GenomicRanges
#' @export
plot_patient_summary <- function(sample_data, snps, cn_event_calls, patient_summary,
                                 cn_event_type = "relative", cn_event_test = "mean", patient_id=NULL) {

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
  
  # splitting the screen into three parts for a title, event summary track, and proportion-of-genome plots and scores
  par(cex = 0.8)
  split_coords <- matrix(c(
    0, 1, 0.9, 1,
    0, 1, 0.5, 0.9,
    0, 1, 0, 0.5
  ), ncol = 4, byrow = TRUE)
  split.screen(split_coords) 
  
  # plot the title
  screen(1)
  # needs to include: Patient ID, number of segments, number of regions
  if (is.null(patient_id)) {
    patient_id <- gsub("-.*","",(rownames(sample_data))[1]) # FIXME: is this consistent?
  }
  segment_number <- nrow(patient_summary[[1]])
  sample_number <- length(rownames(sample_data)) # EC extract from patient_summary instead?
  # include purity and ploidy of each region too?
  
  text(
    x = 0.5, y = 0.5, adj = 0.5,
    labels = paste0("Patient ID: ",patient_id,"\n","Number of segments: ",segment_number,"\n","Number of samples: ",sample_number), 
    cex = 1.4, col = "black"
  )
  
  # plot the patient event summary
  screen(2) 
  split_coords <- matrix(c(
    0, 0.1, 0, 1,
    0.1, 1, 0, 1
  ), ncol = 4, byrow = TRUE)
  split.screen(split_coords)
  
  screen(4)
  plot_summary_track_title(cn_event_type, cn_event_test) 
  
  screen(5)
  plot_patient_summary_cn_track(chrom_info, patient_summary, cn_event_type=cn_event_type, cn_event_test=cn_event_test)
  
  screen(3) 
  #plot_patient_summary_barchart(patient_summary, cn_event_type, cn_event_test) #bar chart for events by genome proportion
  plot_patient_summary_barchart_extradetail(patient_summary, cn_event_type, cn_event_test) #bar chart for events by genome proportion
  
  close.screen(all.screens = TRUE)
}

