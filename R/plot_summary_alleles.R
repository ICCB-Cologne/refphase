# --------------------------------------------------------------------------
#' Plot summary tracks for copy number states of major and minor allele in each patient sample
#'
#' @param chrom_info chromosome information
#' @param patient_summary Patient summary list object containing consensus event information
#' @param cn_event_type Optional argument: Defaults to "relative". Alternative is "absolute".
#' @param cn_event_test Optional argument: Defaults to "mean". Alternative is "ttest".
#' @return a GRanges object containing segments in the query that have changed
#'   relative to the target object
plot_summary_alleles <- function(seg, snps) {
  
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
    subfigure_idxs <- split.screen(c(2,1),screen=screen_idxs[[2]]) 
    
    # Adjust all positions to genome-wide absolute positions
    GenomicRanges::mcols(data_sample)$abs_pos <- GenomicRanges::start(data_sample) + chrom_starts[as.character(GenomicRanges::seqnames(data_sample))]
    
    # plot cn_a track
    screen(subfigure_idxs[[1]])
    plot_allele_track(segs_sample, chrom_info, xlim = c(min(GenomicRanges::mcols(data_sample)$abs_pos), max(GenomicRanges::mcols(data_sample)$abs_pos)), max_cn=10, cn="cn_a")
    
    # plot cn_b track
    screen(subfigure_idxs[[2]])
    plot_allele_track(segs_sample, chrom_info, xlim = c(min(GenomicRanges::mcols(data_sample)$abs_pos), max(GenomicRanges::mcols(data_sample)$abs_pos)), max_cn=10, cn="cn_b")
    
  }#end for (sample_idx in seq_along(sample_names)) {
  close.screen(all.screens = TRUE)
  
}

plot_allele_track <- function(segs, chrom_info, xlim = c(NA, NA), max_cn = 10, cn) {
  
  par(mgp=c(3,1,0),mar = c(2, 5, 0, 0.5), xaxs = "i") 
  num_segs <- length(segs)
  
  # Set a max CN for the sake of plotting
  cn_a <- pmin(GenomicRanges::mcols(segs)$cn_a, max_cn)
  cn_b <- pmin(GenomicRanges::mcols(segs)$cn_b, max_cn)
  
  plot(1,
       ylim = c(
         0,
         1
       ),
       xlim = c(xlim[[1]], xlim[[2]]),
       ylab = paste0("Copy number state: ",cn),
       col="white",
       yaxt='n',
       cex.lab=0.5,
       cex.axis=0.5
  )
  
  for (i in seq_len(length(segs))) {
    segment <- segs[i]
    chrom_start <- chrom_info[chrom_info$label == as.character(GenomicRanges::seqnames(segment)), "start"]
    if (cn=="cn_a") {  
    rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = grDevices::adjustcolor("orange", (cn_a[[i]]/max_cn)), border=NA) 
    } else if (cn=="cn_b"){
      rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = grDevices::adjustcolor("darkcyan", (cn_b[[i]]/max_cn)), border=NA) 
    }  
    }
  
  abline(v = chrom_info$start, lty = 2, col = "black")
}#end plot_genome_cn_segs_track <- function

