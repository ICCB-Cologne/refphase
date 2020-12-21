#' Patient summary including events tracks and heterogeneity score barcharts and numbers
#'
#' @param sample_data Sample table with purity and ploidy information
#' @param snps logR and BAF values
#' @param cn_event_type Optional argument: Defaults to "relative". Alternative is "absolute".
#' @param cn_event_test Optional argument: Defaults to "mean". Alternative is "ttest".
#' @import graphics GenomicRanges
#' @export
plot_analysis_groups_summary_cn_tracks <- function(sample_data, snps, cn_event_calls,
                                 cn_event_type = "relative", cn_event_test = "mean", patient_id=NULL) {

    
    #Print the analysis groups being looked at
    unq_groups_df <- sample_data %>%
    group_by(analysis_group) %>%
    summarise(num_samples = n()) %>%
    arrange(., by_group=TRUE)

    message("Groups being plotted:")
    message(unq_groups_df)
    
    num_groups <- n_distinct(unq_groups_df$analysis_group)
    if(num_groups %in% c(0, 1)) {
        
        message("Insufficient number of groups provided. Aborting plot_analysis_groups_summary." )
    }

    #So now let's make a list of all the analysis group dataframes
    group_phased_seg_cn_event_calls_list <- list()
    group_summary_list <- list()

    for (i in 1:nrow(unq_groups_df)) {

        group <- unq_groups_df[i,]$analysis_group
        group_phased_seg_cn_event_calls_list[[group]] <- phased_segs_with_cn_event_calls[phased_segs_with_cn_event_calls$sample_id %in% sample_data[sample_data$analysis_group %in% group,]$sample_id,]
        group_summary_list[[group]] <- make_patient_summary_list(phased_segs_cn_event_calls = group_phased_seg_cn_event_calls_list[[group]])

    }#end for (i in 1:nrow(unq_groups_df)) {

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

    panel_coordinate_vec <- seq(0, 1, 1/num_groups)
    split_coords  <- cbind(rep(0, length(panel_coordinate_vec) - 1),
          rep(1, length(panel_coordinate_vec) - 1),
          panel_coordinate_vec[1:(length(panel_coordinate_vec) - 1)],
          panel_coordinate_vec[2:length(panel_coordinate_vec)])


    print(split_coords)
    
    split.screen(split_coords)

    for (j in 1:nrow(unq_groups_df)) {

        screen(j)
        par(mar=c(0,0,0,0))
        #mtext(text=unq_groups_df[j,]$analysis_group,side=2,line=0,inner=TRUE,cex=0.6)
        plot_patient_summary_cn_track(chrom_info, group_summary_list[[j]], cn_event_type=cn_event_type, cn_event_test=cn_event_test, plot_title=unq_groups_df[j,]$analysis_group )
        #mtext(text=unq_groups_df[j,]$analysis_group,side=2,line=0,inner=TRUE,cex=0.4)
        #mtext(text=unq_groups_df[j,]$analysis_group,side=3,outer=TRUE,padj=3)


    }#end for (j in 1:nrow(unq_groups_df)) {

    close.screen(all.screens = TRUE)
    
}#end plot_patient_summary <- function