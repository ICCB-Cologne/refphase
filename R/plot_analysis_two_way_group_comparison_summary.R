#' Patient summary including events tracks and heterogeneity score barcharts and numbers
#'
#' @param sample_data Sample table with purity and ploidy information
#' @param snps logR and BAF values
#' @param cn_event_type Optional argument: Defaults to "relative". Alternative is "absolute".
#' @param cn_event_test Optional argument: Defaults to "mean". Alternative is "ttest".
#' @import graphics GenomicRanges
#' @export
plot_analysis_two_way_group_comparison_summary <- function(sample_data, snps, cn_event_calls,
                                 cn_event_type = "relative", cn_event_test = "mean", patient_id=NULL) {


    met_phased_segs_cn_event_calls <- phased_segs_with_cn_event_calls[phased_segs_with_cn_event_calls$sample_id %in% sample_data[sample_data$analysis_group %in%"MET",]$sample_id,]
    pri_phased_segs_cn_event_calls <- phased_segs_with_cn_event_calls[phased_segs_with_cn_event_calls$sample_id %in% sample_data[sample_data$analysis_group %in%"PRI",]$sample_id,]

    #cn_event_calls <- met_phased_segs_cn_event_calls
    met_patient_summary <-  make_patient_summary_list(phased_segs_cn_event_calls = met_phased_segs_cn_event_calls)
    pri_patient_summary <-  make_patient_summary_list(phased_segs_cn_event_calls = pri_phased_segs_cn_event_calls)


    # #So let's right it just for the relative to ploidy mean stuff:
    # met_pt_summ_df <-met_patient_summary[[1]]
    # pri_pt_summ_df <- pri_patient_summary[[1]]
    # for (i in 1:nrow(pri_pt_summ_df)) {

    #     event_vec <- c("")

    #     fact




    # }#end for (i in 1:nrow(pri_pt_summ_df)) 
    
   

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
    split_coords <- matrix(c(
    0, 1, 0.5, 1,
    0, 1, 0, 0.5
    ), ncol = 4, byrow = TRUE)

    # num_groups  <- 2 + 1
    # panel_coordinate_vec <- seq(0, 1, 1/num_groups)
    # split_coords  <- cbind(rep(0, length(panel_coordinate_vec) - 1),
    #       rep(1, length(panel_coordinate_vec) - 1),
    #       panel_coordinate_vec[1:(length(panel_coordinate_vec) - 1)],
    #       panel_coordinate_vec[2:length(panel_coordinate_vec)])

    eventtrack_idx <- split.screen(split_coords)

    screen(eventtrack_idx[[1]])

    plot_patient_summary_cn_track(chrom_info, pri_patient_summary, cn_event_type=cn_event_type, cn_event_test=cn_event_test, plot_title = "Primary")

    screen(eventtrack_idx[[2]])

    plot_patient_summary_cn_track(chrom_info, met_patient_summary, cn_event_type=cn_event_type, cn_event_test=cn_event_test, plot_title = "Metastases")
    

}#end plot_patient_summary <- function