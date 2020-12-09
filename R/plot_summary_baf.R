# --------------------------------------------------------------------------
#' Plot summary BAF tracks for each of a patient's samples coloured by allele of higher copy number
#'
#' @param chrom_info chromosome information
#' @param patient_summary Patient summary list object containing consensus event information
#' @param cn_event_type Optional argument: Defaults to "relative". Alternative is "absolute".
#' @param cn_event_test Optional argument: Defaults to "mean". Alternative is "ttest".
#' @return a GRanges object containing segments in the query that have changed
#'   relative to the target object
plot_summary_baf <- function(seg, snps) {
  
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
    
    # plot cn_a track
    plot_summary_baf_track(segs_sample, chrom_info, xlim = c(min(GenomicRanges::mcols(data_sample)$abs_pos), max(GenomicRanges::mcols(data_sample)$abs_pos)))
    
  }#end for (sample_idx in seq_along(sample_names)) {
  close.screen(all.screens = TRUE)
  
}

plot_summary_baf_track <- function(segs, chrom_info, xlim = c(NA, NA)) {
  
  par(mgp=c(3,1,0),mar = c(2, 5, 0, 0.5), xaxs = "i") 
  num_segs <- length(segs)
  
  # Set a max CN for the sake of plotting
  cn_a <- GenomicRanges::mcols(segs)$cn_a
  cn_b <- GenomicRanges::mcols(segs)$cn_b
  
  plot(1,
       ylim = c(
         0,
         1
       ),
       xlim = c(xlim[[1]], xlim[[2]]),
       ylab = paste0("Dominant allele"),
       col="white",
       yaxt='n',
       cex.lab=1.5,
       cex.axis=0.5
  )
  
  for (i in seq_len(length(segs))) {
    segment <- segs[i]
    chrom_start <- chrom_info[chrom_info$label == as.character(GenomicRanges::seqnames(segment)), "start"]
    if (cn_a[[i]] > cn_b[[i]]) {  
      rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = grDevices::adjustcolor("orange", 1.0), border=NA) 
    } else if (cn_b[[i]] > cn_a[[i]]){
      rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = grDevices::adjustcolor("darkcyan",1.0), border=NA) 
    } else {
      rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = grDevices::adjustcolor("gray",1.0), border=NA) 
    }
  }
  
  abline(v = chrom_info$start, lty = 2, col = "black")
}