# --------------------------------------------------------------------------
# Patient summary plotting functions
  
#' Plot tracks summarising clonality of events across the genome at a patient level
#'
#' @param chrom_info chromosome information
#' @param patient_summary Patient summary list object containing consensus event information
#' @param cn_event_type Optional argument: Defaults to "relative". Alternative is "absolute".
#' @param cn_event_test Optional argument: Defaults to "mean". Alternative is "ttest".
#' @return a GRanges object containing segments in the query that have changed
#'   relative to the target object
plot_patient_summary_cn_track <- function(chrom_info, patient_summary, 
                                          cn_event_type = "relative", cn_event_test = "mean") {

  # TODO: call error if cn_event_type is not one of blank, "relative" or "absolute" # EC 20201119
  # TODO: call error if cn_event_test is not one of blank, "mean" or "ttest" # EC 20201119
  consensus_events <- patient_summary[[1]]
  # split_coords <- matrix(c(
  #  0, 1, 0.91 , 1,
  #  0, 1, 0.79, 0.90, 
  #  0, 1, 0.7, 0.78,
  #  0, 1, 0.61, 0.69,
  #  0, 1, 0.52, 0.60,
  #  0, 1, 0.43, 0.51,
  #  0, 1, 0.35, 0.42,
  #  0, 1, 0.26, 0.34,
  #  0, 1, 0, 0.25,
  #  0, 1, 0, 0), ncol = 4, byrow = TRUE)
  # split_coords <- matrix(c(
  #   0, 1, 0.8, 1,
  #   0, 1, 0.69, 0.8,
  #   0, 1, 0.58, 0.69,
  #   0, 1, 0.47, 0.58,
  #   0, 1, 0.36, 0.47,
  #   0, 1, 0.25, 0.36,
  #   0, 1, 0, 0.25
  # ), ncol = 4, byrow = TRUE)
  #  split_coords <- matrix(c(
  #  0, 1, 0.8, 1,
  #  0, 1, 0.69, 0.8,
  #  0, 1, 0.58, 0.69,
  #  0, 1, 0.47, 0.58,
  #  0, 1, 0.36, 0.47,
  #  0, 1, 0.25, 0.36,
  #  0, 1, 0, 0.25,
  #  0, 1,
  #  0), ncol = 4, byrow = TRUE)
  split_coords <- matrix(c(
    0, 1, 0.89, 1,
    0, 1, 0.77, 0.89,
    0, 1, 0.66, 0.77,
    0, 1, 0.55, 0.66,
    0, 1, 0.44, 0.55,
    0, 1, 0.33, 0.44,
    0, 1, 0.22, 0.33,
    0, 1, 0.11, 0.22,
    0, 1, 0, 0.11
  ), ncol = 4, byrow = TRUE)
  
  eventtrack_idx <- split.screen(split_coords)
  column_stem_vec <- c("is_relative_amplification_mean",
                        "is_relative_gain_mean",
                        "is_relative_loss_mean",
                        "is_LOH",
                        "is_homozygous_deletion",
                        "is_ai")
  
  if (cn_event_type == "relative") {
    ploidy_annotation = "Ploidy"
  } else if (cn_event_type == "absolute") {
    ploidy_annotation = "Diploid"
  }
  
  
  label_name_vec <- c(paste0("Amplifications\nRelative to ",ploidy_annotation),
                        paste0("Gains\nRelative to ",ploidy_annotation),
                        paste0("Losses\nRelative to ",ploidy_annotation),
                        "LOH",
                        "Homozygous\nDeletions",
                        "Allelic\nImbalance")

  for (i in 1:length(column_stem_vec)) {

    screen(eventtrack_idx[[i]])
    #mar bottom, left, top, and right. 
    par(mgp=c(3,0,0),mar=c(0, 5, 0, 0.5), xaxs = "i")#mar = c(0, 5, 0, 0.5)

    plot_consensus_events_between_samp_cl_subcl_prop(chrom_info_df = chrom_info,
                                                consensus_events_df = consensus_events,
                                                column_stem = column_stem_vec[i],
                                                label_name = label_name_vec[i])
    if (i == 1) {

        plot_cn_text(x = chrom_info$center, y = 0.9, labels = chrom_info$label, cex = 0.8)
        
    }

  }#end for (i in 1:length(column_stem_vec)) {

  #Plot MSAI
  screen(eventtrack_idx[[7]])
  #mar bottom, left, top, and right. 
  par(mgp=c(3,0,0),mar=c(0, 5, 0, 0.5), xaxs = "i")#mar = c(2, 5, 0, 0.5)
  xlim <- c(min(chrom_info$start),max(chrom_info$end))

  plot(1, 
       ylim = c(0,1), 
         xlim = c(xlim[[1]], xlim[[2]]), 
         yaxt='n',
         xaxt = 'n',
         col = "white",
         ann=FALSE
        )
   mtext(text="MSAI",side=2,las=2,line=1, cex=0.8)

  for (i in 1:nrow(consensus_events)) {
    chrom_start <- chrom_info[chrom_info$label == as.character(consensus_events$seqnames[i]), "start"]
      
    if (consensus_events$is_msai[i] == TRUE) {
      rect(xleft = chrom_start + consensus_events$start[i], ybottom = 0, xright = chrom_start + consensus_events$end[i], ytop = 1,col = c("purple"), border=NA) 
    }
    
  }#end for (i in 1:nrow(consensus_events)) {

  abline(v = chrom_info$start, lty = 2, col = "black")

  #So now let's plot parallel LOH
  screen(eventtrack_idx[[8]])
  par(mgp=c(3,0,0),mar = c(0, 5, 0, 0.5), xaxs = "i")
  xlim <- c(min(chrom_info$start),max(chrom_info$end))

  plot(1, 
       ylim = c(0,1), 
         xlim = c(xlim[[1]], xlim[[2]]), 
         yaxt='n',
         xaxt = 'n',
         col = "white",
         ann=FALSE
        )
  mtext(text="parallel\nLOH",side=2,las=2,line=1, cex=0.8)

  for (i in 1:nrow(consensus_events)) {
    chrom_start <- chrom_info[chrom_info$label == as.character(consensus_events$seqnames[i]), "start"]
      
    if (consensus_events$is_LOH_parallel[i] == TRUE) {
      rect(xleft = chrom_start + consensus_events$start[i], ybottom = 0, xright = chrom_start + consensus_events$end[i], ytop = 1,col = c("darkgreen"), border=NA) 
    }
    
  }#end for (i in 1:nrow(consensus_events)) {
  
  abline(v = chrom_info$start, lty = 2, col = "black")
  #c(0, 5, 0, 0.5)
    #So now let's plot parallel events
  screen(eventtrack_idx[[9]])
  par(mgp=c(3,0,0),mar = c(0, 5, 0, 0.5), xaxs = "i")
  xlim <- c(min(chrom_info$start),max(chrom_info$end))

  parallel_column_stem_vec <- c("is_relative_amplification_mean_parallel",
                        "is_relative_gain_mean_parallel",
                        "is_relative_loss_mean_parallel",
                        "is_relative_gain_mean_strict_parallel"
                        )

  plot(1, 
       ylim = c(0,1), 
         xlim = c(xlim[[1]], xlim[[2]]), 
         yaxt='n',
         xaxt = 'n',
         col = "white",
         ann=FALSE
        )
  mtext(text="parallel\nrelative to ploidy",side=2,las=2,line=1, cex=0.8)
  for (i in 1:nrow(consensus_events)) {
    chrom_start <- chrom_info[chrom_info$label == as.character(consensus_events$seqnames[i]), "start"]
      
    #TODO refactor when MSAI redefined.
    if (consensus_events$is_msai[i] == TRUE &  consensus_events$is_relative_gain_mean_parallel[i] == TRUE) {
      rect(xleft = chrom_start + consensus_events$start[i], ybottom = 0, xright = chrom_start + consensus_events$end[i], ytop = 1,col = c("red"), border=NA) 
    } 
    if ( consensus_events$is_msai[i] == TRUE & consensus_events$is_relative_amplification_mean_parallel[i] == TRUE) {
      rect(xleft = chrom_start + consensus_events$start[i], ybottom = 0, xright = chrom_start + consensus_events$end[i], ytop = 1,col = c("darkred"), border=NA) 
    } 
    if ( consensus_events$is_msai[i] == TRUE & consensus_events$is_relative_loss_mean_parallel[i] == TRUE) {
      rect(xleft = chrom_start + consensus_events$start[i], ybottom = 0, xright = chrom_start + consensus_events$end[i], ytop = 1,col = c("blue"), border=NA) 
    }
    #TODO add in strict gains plot.
    # if (consensus_events$is_relative_gain_mean_strict_parallel[i] == TRUE) {      
    #   rect(xleft = chrom_start + GenomicRanges::start(segment), ybottom = 0, xright = chrom_start + GenomicRanges::end(segment), ytop = 1,col = grDevices::adjustcolor("blue", 1.0), border = NA)
    # }

  }#end for (i in 1:nrow(consensus_events)) {

  abline(v = chrom_info$start, lty = 2, col = "black")

  #Where to put within sample allelic imbalance calls? would be nice to have a patient level summary of these too.

}#end plot_patient_summary_cn_track <- function

#' Plot a single track summarising clonality of an event type across the genome at a patient level
#'
#' @param chrom_info_df chromosome information
#' @param consensus_events_df dataframe of all the consensus events called for the patient
#' @param column_stem stem of the column that determines which event from consensus_events_df to plot
#' @param label_name Y axis label to describe the event being plotted.
#' @return None, plotting on already created plot from outside par call
plot_consensus_events_between_samp_cl_subcl_prop <- function(chrom_info_df, consensus_events_df, column_stem, label_name) {

  xlim <- c(min(chrom_info_df$start),max(chrom_info_df$end))
  
  plot(1, 
       ylim = c(0,1), 
       xlim = c(xlim[[1]], xlim[[2]]), 
       xaxt='n',
       yaxt='n',
       col="white",
       ann=FALSE
    )
    mtext(text=label_name,side=2,las=2,line=1, cex=0.8)


    for (i in 1:nrow(consensus_events_df)) {
    
      chrom_start <- chrom_info_df[chrom_info_df$label == as.character(consensus_events_df$seqnames[i]), "start"]
      
      if (consensus_events_df[[paste0(column_stem, "_clonal")]][i] == TRUE) {

        rect(xleft = chrom_start + consensus_events_df$start[i], ybottom = 0, xright = chrom_start + consensus_events_df$end[i], ytop = 1,col = c("dimgray"), border=NA)

      } else if (consensus_events_df[[paste0(column_stem, "_subclonal")]][i] == TRUE) {

        height = consensus_events_df[[paste0(column_stem, "_subclonal_prop")]][i]
        rect(xleft = chrom_start + consensus_events_df$start[i], ybottom = 0, xright = chrom_start + consensus_events_df$end[i], ytop = 1,col = c("lightgoldenrodyellow"), border = NA) 
        rect(xleft = chrom_start + consensus_events_df$start[i], ybottom = 0, xright = chrom_start + consensus_events_df$end[i], ytop = height,col = c("darkgoldenrod1"), border = NA)

      }

    }#end for (i in 1:nrow(consensus_events)) {
    
    abline(v = chrom_info_df$start, lty = 2, col = "black")

}#end plot_consensus_events_clonal_sublonal_prop                                           