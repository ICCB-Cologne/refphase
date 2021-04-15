#' Plot showing within group and between group allele specific copy number heterogeneity
#' Clonal events will be shown by full height bars. Subclonal by half-height bars.
#' Allele specific information will be encoded by colours.
#' Possible combinations are between the following copy number events:
#' amplifications
#' gains
#' losses
#' LOH
#' Allelic imbalance
#' As well as possible allelic information states that shown with the colors corresponding to:
#' Allelic imbalance - A allele major - "orange"
#' Allelic imbalance - A allele major and balanced - #b18e4e
#' Allelic imbalance - B allele major - "#00c6c6"
#' Allelic imbalance - B allele major and balanced - #256666
#' Allelic imbalance - A and B alleles major - #e200e2
#' Allelic imbalance - A and B alleles major and balanced - #800080
#' No Allelic imbalance - #e5c494
#' @param sample_data Sample table with purity and ploidy information
#' @param snps logR and BAF values
#' @param cn_event_type Optional argument: Defaults to "relative". Alternative is "absolute".
#' @param cn_event_test Optional argument: Defaults to "mean". Alternative is "ttest".
#' @import graphics GenomicRanges
#' @export
plot_analysis_groups_allele_specific_cn_summary_tracks <- function(chrom_info, groups_summary_list, 
                                          cn_event_to_plot="ai" ,cn_event_type = "relative", cn_event_test = "mean", plot_title="") {

  # TODO: call error if cn_event_type is not one of blank, "relative" or "absolute" # EC 20201119
  # TODO: call error if cn_event_test is not one of blank, "mean" or "ttest" # EC 20201119
  event_vec_name_vec <- c("amplification", "gain", "loss", "LOH", "ai")
  
  num_groups <- length(groups_summary_list)
  group_name_vec <- names(groups_summary_list)
  panel_coordinate_vec <- seq(0.05, 0.95, 0.9/(num_groups))#The plus one is to add a small blank track at the bottom of the plot.
  split_coords  <- cbind(rep(0, length(panel_coordinate_vec) - 1),
          rep(1, length(panel_coordinate_vec) - 1),
          panel_coordinate_vec[1:(length(panel_coordinate_vec) - 1)],
          panel_coordinate_vec[2:length(panel_coordinate_vec)])
  #Now add the padding rows for the 
  split_coords <- rbind(c(0, 1, 0, 0.05), split_coords, c(0, 1, 0.95, 1))
  # print("split_coords")
  # print(split_coords)
  eventtrack_idx <- split.screen(split_coords)
  

  if (cn_event_type == "relative") {
  
    column_stem_vec <- c(paste0("is_relative_amplification_",cn_event_test),
                        paste0("is_relative_gain_",cn_event_test),
                        paste0("is_relative_loss_",cn_event_test),
                        "is_LOH",
                        "is_ai")
   
    ploidy_annotation = "Ploidy"
    
  } else if (cn_event_type == "absolute") {
    
    column_stem_vec <- c("is_absolute_amplification",
                         "is_absolute_gain",
                         "is_absolute_loss",
                         "is_LOH",
                         "is_ai")
    
    ploidy_annotation = "Diploid"
    
  }

  label_name_vec <- c(paste0("Amplifications\nRelative to ",ploidy_annotation),
                        paste0("Gains\nRelative to ",ploidy_annotation),
                        paste0("Losses\nRelative to ",ploidy_annotation),
                        "LOH",
                        "Allelic\nImbalance")
  
  names(column_stem_vec) <- event_vec_name_vec
  names(label_name_vec) <- event_vec_name_vec

  #Adding the blank track at the bottom of the plot
  
  screen(eventtrack_idx[[1]])
  par(mgp=c(3,0,0), mar=c(0, 5, 0, 0.5), xaxs = "i")#mar = c(0, 5, 0, 0.5)#

  for (i in 2:(num_groups + 1)) {
    
    screen(eventtrack_idx[[i]])
    #mar bottom, left, top, and right. 
    par(mgp=c(3,0,0), mar=c(0, 5, 0, 0.5), xaxs = "i")#mar = c(0, 5, 0, 0.5)#

    plot_allele_specific_cons_events_between_group_cl_subcl(chrom_info_df = chrom_info,
                                                consensus_events_df_list = groups_summary_list[[(i - 1)]],#-1 because of the blank track
                                                cn_event_to_plot = cn_event_to_plot,
                                                column_stem = column_stem_vec[cn_event_to_plot],
                                                label_name = label_name_vec[cn_event_to_plot],
                                                plot_label = group_name_vec[(i -1)])#-1 because of the blank track

    #plot_allele_specific_cons_events_between_group_cl_subcl <- function(chrom_info_df, consensus_events_df_list, cn_event_to_plot, column_stem, label_name, plot_label) {
    if (i == (num_groups + 1)) {

        plot_cn_text(x = chrom_info$center, y = 0.9, labels = chrom_info$label, cex = 0.5)
        
    }

    if(i == ceiling(((num_groups + 1) / 2))){

      mtext(text=paste0("            ", cn_event_to_plot), side = 2, line = 0, outer = FALSE, cex = 0.8, xpd = TRUE)

    }

  }#end for (i in 1:length(column_stem_vec)) {
  
  screen(eventtrack_idx[[num_groups + 2]])
  par(mgp=c(3,0,0), mar=c(0, 5, 0, 0.5), xaxs = "i")#mar = c(0, 5, 0, 0.5)#

}#end plot_patient_summary_cn_track <- function

#' Plot a single track summarising clonality of an event type across the genome at a patient level
#'
#' @param chrom_info_df chromosome information
#' @param consensus_events_df_list dataframe of all the consensus events called for the patient
#' @param 
#' @param column_stem stem of the column that determines which event from consensus_events_df to plot
#' @param label_name Y axis label to describe the event being plotted.
#' @return None, plotting on already created plot from outside par call
plot_allele_specific_cons_events_between_group_cl_subcl <- function(chrom_info_df, consensus_events_df_list, cn_event_to_plot, column_stem, label_name, plot_label) {

  xlim <- c(min(chrom_info_df$start), max(chrom_info_df$end))

#' Allelic imbalance - A allele major - "orange"
#' Allelic imbalance - B allele major - "#00c6c6"
#' Allelic imbalance - A allele major and balanced - #b18e4e
#' Allelic imbalance - B allele major and balanced - #256666
#' No Allelic imbalance - all balanced "#e5c494"
#' Allelic imbalance - A and B alleles major - #e200e2A
#' Allelic imbalance - A and B alleles major and balanced - #800080

  consensus_events_df <- consensus_events_df_list[[1]]

  #So now based on the chosen column stem we need to select the correct columns for each investigation:
  plot(1, 
       ylim = c(0, 1), 
       xlim = c(xlim[[1]], xlim[[2]]), 
       xaxt='n',
       yaxt='n',
       col="white",
       ann=FALSE
    )
    mtext(text = plot_label, side = 2,las = 2, line = 1, cex = 0.5)

    for (i in 1:nrow(consensus_events_df)) {

      chrom_start <- chrom_info_df[chrom_info_df$label == as.character(consensus_events_df$seqnames[i]), "start"]

      #So now we want a function to wourk out the
      
      if (consensus_events_df[[paste0(column_stem, "_clonal")]][i] == TRUE) {

        allele_state_colour <- get_allele_state_colour(cn_event_to_plot = cn_event_to_plot, column_stem = column_stem, consensus_events_df = consensus_events_df, row_index = i)

        rect(xleft = chrom_start + consensus_events_df$start[i], ybottom = 0, xright = chrom_start + consensus_events_df$end[i], ytop = 1,col = allele_state_colour , border=NA)

      } else if (consensus_events_df[[paste0(column_stem, "_subclonal")]][i] == TRUE) {
        
        allele_state_colour <- get_allele_state_colour(cn_event_to_plot = cn_event_to_plot, column_stem = column_stem, consensus_events_df = consensus_events_df, row_index = i)
        #height = consensus_events_df[[paste0(column_stem, "_subclonal_prop")]][i]
        height <- 0.5
        #rect(xleft = chrom_start + consensus_events_df$start[i], ybottom = 0, xright = chrom_start + consensus_events_df$end[i], ytop = 1,col = c("lightgoldenrodyellow"), border = NA) 
        rect(xleft = chrom_start + consensus_events_df$start[i], ybottom = 0, xright = chrom_start + consensus_events_df$end[i], ytop = height,col = allele_state_colour, border = NA)

      }

    }#end for (i in 1:nrow(consensus_events)) {
    
    abline(v = chrom_info_df$start, lty = 2, col = "black")

}#end plot_allele_specific_cons_events_between_group_cl_subcl               


#This function should only be called if there is an event...
get_allele_state_colour <- function(cn_event_to_plot, column_stem, consensus_events_df, row_index) {

 #This needs to be done on a per row basis right?
 #So we need to get a colour but we also need to get the right columns..
  if (cn_event_to_plot %in% c("amplification", "amp", "loss", "gain")) {

    allele_state_cn_event_vec <- paste0(column_stem,
        c("_all_ai_ref",
        "_all_ai_alt",
        "_ai_ref_bal",
        "_ai_alt_bal",
        "_all_bal",
        "_parallel_and_bal",
        "_parallel_no_bal"))
        #So now we need to make a colour vector in the same order
    allele_state_colour_vec <- c("orange",
        "#00c6c6",
        "#b18e4e",
        "#256666",
        "#e5c494",
        "#800080",
        "#e200e2")
      
  } else if (cn_event_to_plot %in% "LOH") {

        #LOH  
    allele_state_cn_event_vec <-  c("LOH_all_ref",
        "LOH_all_alt",
        "is_LOH_parallel")
        allele_state_colour_vec <- c("orange",
        "#00c6c6",
        "#e200e2")


  } else if (cn_event_to_plot %in% c("ai", "ai")) {

    #ai
    allele_state_cn_event_vec <- c("ai_all_ref",
        "ai_all_alt",
        "is_msai")
    allele_state_colour_vec <- c("orange",
        "#00c6c6",
        "#e200e2")

  
  }
  # print(allele_state_cn_event_vec)
  event_allele_state_vec <- consensus_events_df[row_index,allele_state_cn_event_vec]
  # print(event_allele_state_vec)
  # print(consensus_events_df[row_index,])
  # print(cn_event_to_plot)
  if( length(event_allele_state_vec[event_allele_state_vec %in% TRUE]) > 1) {

    print("Error as there are more than two allele states (each should be mutually exclusive) present")
    STOP 

  } else if ( length(event_allele_state_vec[event_allele_state_vec %in% TRUE]) == 0) {

    print("Error as there are no allele states marked as TRUE present. One should be.")
    STOP

  }
#   print(event_allele_state_vec)
#   print(typeof(event_allele_state_vec))
#   print(typeof(as.logical(event_allele_state_vec)))
#  print(consensus_events_df[row_index,])
  allele_state_colour <- allele_state_colour_vec[which(as.logical(event_allele_state_vec))]

  allele_state_colour

}#end get_allele_state_colour <- function