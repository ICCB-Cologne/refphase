#' Derive patient-level copy number event summary
#'
#' @param phased_segs_cn_event_calls Dataframe containing sample level cn event calls
#' @return patient_summary with a list of segments per patient and event summary considering and not considering MSAI
make_group_summaries_list <- function(sample_data, phased_segs_cn_event_calls) {

  #Print the analysis groups being looked at
    if("analysis_group" %in% colnames(sample_data)) {

        message("analysis_group column found\n")
        analysis_group_is_factor <- is.factor(sample_data$analyis_group)
        factor_message <- ifelse(analysis_group_is_factor, "analysis_group column is a factor", "analysis_group column is NOT a factor")
        message(factor_message)

    } else {

        message("analysis_group column not found. Aborting Aborting plot_analysis_across_groups_summary_cn_tracks.")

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
        
        message("Insufficient number of groups provided. Aborting plot_analysis_across_groups_summary_cn_tracks." )
    }

    #So now let's make a list of all the analysis group dataframes#Todo refactor this so it's outside of plotting function.
    group_phased_seg_cn_event_calls_list <- list()
    group_summaries_list <- list()

    for (i in 1:nrow(unq_groups_df)) {

        group <- as.character(unq_groups_df[i,]$analysis_group)
        print(group)
        group_phased_seg_cn_event_calls_list[[group]] <- phased_segs_with_cn_event_calls[phased_segs_with_cn_event_calls$sample_id %in% sample_data[sample_data$analysis_group %in% group,]$sample_id,]
        group_summaries_list[[group]] <- make_patient_summary_list(phased_segs_cn_event_calls = group_phased_seg_cn_event_calls_list[[group]])

    }#end for (i in 1:nrow(unq_groups_df)) {

  group_summaries_list

}#end make_patient_summary <- function
