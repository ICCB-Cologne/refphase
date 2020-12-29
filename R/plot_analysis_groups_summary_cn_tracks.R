#''
#' @param sample_data Sample table with purity and ploidy information
#' @param snps logR and BAF values
#' @param cn_event_type Optional argument: Defaults to "relative". Alternative is "absolute".
#' @param cn_event_test Optional argument: Defaults to "mean". Alternative is "ttest".
#' @import graphics GenomicRanges
#' @export
plot_analysis_groups_summary_cn_tracks <- function(sample_data, snps, cn_event_calls,
                                 cn_event_type = "relative", cn_event_test = "mean", patient_id=NULL) {

    #Print the analysis groups being looked at
    if("analysis_group" %in% colnames(sample_data)) {

        message("analysis_group column found\n")
        analysis_group_is_factor <- is.factor(sample_data$analyis_group)
        factor_message <- ifelse(analysis_group_is_factor, "analysis_group column is a factor", "analysis_group column is NOT a factor")
        message(factor_message)

    } else {

        message("analysis_group column not found. Aborting plot_analysis_groups_summary.")

    }
    #Check if there are factors:
    unq_groups_df <- sample_data %>%
    group_by(analysis_group) %>%
    summarise(num_samples = n()) %>%
    arrange(analysis_group, .by_group=TRUE)
    message("Groups being plotted:")
    message(unq_groups_df)
    num_groups <- n_distinct(unq_groups_df$analysis_group)

    #TODO add text to deal with EXCLUDING samples
    if(num_groups %in% c(0, 1)) {
        
        message("Insufficient number of groups provided. Aborting plot_analysis_groups_summary." )
    }

    #So now let's make a list of all the analysis group dataframes#Todo refactor this so it's outside of plotting function.
    group_phased_seg_cn_event_calls_list <- list()
    groups_summary_list <- list()

    for (i in 1:nrow(unq_groups_df)) {

        group <- as.character(unq_groups_df[i,]$analysis_group)
        print(group)
        group_phased_seg_cn_event_calls_list[[group]] <- phased_segs_with_cn_event_calls[phased_segs_with_cn_event_calls$sample_id %in% sample_data[sample_data$analysis_group %in% group,]$sample_id,]
        groups_summary_list[[group]] <- make_patient_summary_list(phased_segs_cn_event_calls = group_phased_seg_cn_event_calls_list[[group]])

    }#end for (i in 1:nrow(unq_groups_df)) {
    print("HERE1 - groups_summary-list")
    print(names(groups_summary_list))
    #Todo, write a small function in which to contain this chromosome code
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
    cn_event_to_compare_bw_groups_vec <- c("amplification", "gain", "loss", "LOH", "ai")
    num_inter_group_comparisons <- length(cn_event_to_compare_bw_groups_vec)
    
    print("num_groups")
    print(num_groups)
    print("num_inter_group_comparisons")
    print(num_inter_group_comparisons)
    num_panels <- num_groups + num_inter_group_comparisons#For the summary of allele-specific inter group comparisons
    print("num_panels")
    print(num_panels)
    panel_coordinate_vec <- seq(0, 1, 1/num_panels)
    split_coords  <- cbind(rep(0, length(panel_coordinate_vec) - 1),
          rep(1, length(panel_coordinate_vec) - 1),
          panel_coordinate_vec[1:(length(panel_coordinate_vec) - 1)],
          panel_coordinate_vec[2:length(panel_coordinate_vec)])
    eventtrack_idx <- split.screen(split_coords)

    #Within group comparisons plotted at bottom of document
    for (j in 1:num_groups) {

        screen(eventtrack_idx[[j]])

        par(mar = c(0,0,0,0), bg = NA)
        plot_patient_summary_cn_track(chrom_info, groups_summary_list[[j]], cn_event_type=cn_event_type, cn_event_test=cn_event_test, plot_title=unq_groups_df[j,]$analysis_group)

    }#end for (j in 1:nrow(unq_groups_df)) {
    
    #Todo, decide if these should simply go in another plotting function rather than together within this one?
    #aAlele-specific inter group comparisons plotted at top of document and allow the visual inspection. #TODO write a bit of code that saves the output for inter group comparison

    for (k in 1:num_inter_group_comparisons) {

        #screen((k + num_groups))
        screen(eventtrack_idx[[(k + num_groups)]])
        par(mar = c(0,0,0,0), bg = NA)
        plot_analysis_groups_allele_specific_cn_summary_tracks(chrom_info = chrom_info,
                                                            groups_summary_list = groups_summary_list,#We are plotting output from all groups so need full list.
                                                            cn_event_to_plot = cn_event_to_compare_bw_groups_vec[k],
                                                            cn_event_type = cn_event_type,
                                                            cn_event_test = cn_event_test, 
                                                            plot_title = cn_event_type)

    }#for (k in 1:num_comparisons) {

  close.screen(all.screens = TRUE)
  #Other ways groups would be useful... We could ask what proportion of subclonality caused by addition of group? 

}#end plot_analysis_groups_summary_cn_tracks <- function

