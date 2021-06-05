# Plot CN events in this track
plot_genome_cn_events_track<- function(segs, chrom_info, xlim = c(NA, NA), max_cn = 10, cn_event_calls, sample_name, cn_event_type = "relative", cn_event_test = "mean") {
  
  par(mgp=c(3,0,0),mar = c(0.5, 5, 0, 0.5),xaxs = "i") # change borders
  num_segs <- length(segs)
  
  plot(1,
       ylim = c(
        0,
        1
       ),
       xlim = c(xlim[[1]], xlim[[2]]),
       #ylab = "Events",
       col="white",
       xaxt='n',
       yaxt='n',
       #cex.lab=0.5,
       cex.axis=0.5,
       ann=FALSE
  )
  mtext(text="Events",side=2,las=2, line=2.5, cex=0.7, adj=1)
  
  for (i in seq_len(length(segs))) {
    segment <- segs[i]
    chrom_start <- chrom_info[chrom_info$label == as.character(GenomicRanges::seqnames(segment)), "start"]
    
    if (cn_event_type == "relative") {
    
      if ((cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),][,paste0("is_relative_amplification_",cn_event_test)] == TRUE) &
          (!is.na(cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),][,paste0("is_relative_amplification_",cn_event_test)]))) {
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = "darkred", border=NA) 
      } 
      else if ((cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),][,paste0("is_relative_gain_",cn_event_test)] == TRUE) &
               (!is.na(cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),][,paste0("is_relative_gain_",cn_event_test)]))) {  
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = "red", border = NA) 
      } 
      else if ((cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),][,paste0("is_relative_loss_",cn_event_test)] == TRUE) &
               (!is.na(cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),][,paste0("is_relative_loss_",cn_event_test)]))) {
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = "blue", border = NA)
      }
      else if ((is.na(cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),][,paste0("is_relative_amplification_",cn_event_test)]))) {  
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = "black", border = NA) 
      }
      else if ((is.na(cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),][,paste0("is_relative_gain_",cn_event_test)]))) {  
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = "black", border = NA) 
      } 
      else if ((is.na(cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),][,paste0("is_relative_loss_",cn_event_test)]))) {
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = "black", border = NA)
      }
      
    } else if (cn_event_type == "absolute") {
      
      if (cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),][,"is_absolute_amplification"] == TRUE) {
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = "darkred", border=NA) 
      } 
      else if (cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),][,"is_absolute_gain"] == TRUE) {  
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = "red", border = NA) 
      } 
      else if (cn_event_calls[which((cn_event_calls$sample_id == sample_name) & (cn_event_calls$seqnames == as.character(GenomicRanges::seqnames(segment))) & (cn_event_calls$start == GenomicRanges::start(segment))),][,"is_absolute_loss"] == TRUE) {
        rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = "blue", border = NA)
      }
      
    }
      
  }#end for (i in seq_len(length(segs))) {
  
  abline(v = chrom_info$start, lty = 2, col = "black")

}#end plot_genome_cn_events_track
