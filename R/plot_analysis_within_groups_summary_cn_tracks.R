#''
#' @param sample_data Sample table with purity and ploidy information
#' @param snps logR and BAF values
#' @param cn_event_type Optional argument: Defaults to "relative". Alternative is "absolute".
#' @param cn_event_test Optional argument: Defaults to "mean". Alternative is "ttest".
#' @import graphics GenomicRanges
#' @export
plot_analysis_within_groups_summary_cn_tracks <- function(sample_data, snps, group_summaries_list,
                                 cn_event_type = "relative", cn_event_test = "mean", patient_id=NULL) {

    num_groups <- length(group_summaries_list)
    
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

    num_panels <- num_groups#For the summary of allele-specific inter group comparisons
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
        plot_patient_summary_cn_track(chrom_info,
                                      group_summaries_list[[j]],
                                      cn_event_type=cn_event_type,
                                      cn_event_test=cn_event_test,
                                      plot_title=names(group_summaries_list)[j]
                                      )

    }#end for (j in 1:nrow(unq_groups_df)) {
    
  close.screen(all.screens = TRUE)
  #Other ways groups would be useful... We could ask what proportion of subclonality caused by addition of group? 

}#end plot_analysis_groups_summary_cn_tracks <- function

