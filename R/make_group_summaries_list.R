#' Make summaries fo the samples of 
#' @param sample_data Dataframe containing information regarding each of the input samples and 
#' an column named analysis_group that shows which
#' @param phased_segs_cn_event_calls Dataframe containing sample level cn event calls
#' @return patient_summary with a list of segments per patient and event summary considering and not considering MSAI
make_group_summaries_list <- function(sample_data, phased_segs_cn_event_calls) {

  unq_groups_df <- check_for_errors_in_analysis_groups(sample_data, phased_segs_cn_event_calls) 

  #So now let's make a list of all the analysis group dataframes#Todo refactor this so it's outside of plotting function.
  group_phased_seg_cn_event_calls_list  <- make_group_phased_segs_w_cn_calls_list(sample_data, phased_segs_cn_event_calls)

  group_summaries_list <- list()
  for (i in 1:nrow(unq_groups_df)) {

    group <- as.character(unq_groups_df[i,]$analysis_group) 
    print(group)
    group_summaries_list[[group]] <- make_patient_summary_list(phased_segs_cn_event_calls = group_phased_seg_cn_event_calls_list[[group]])

  }#end for (i in 1:nrow(unq_groups_df)) {

  group_summaries_list

}#end make_patient_summary <- function

#' Derive patient-level copy number event summary
#' @param sample_data Dataframe containing information regarding each of the input samples and 
#' an column named analysis_group that shows which
#' @param phased_segs_cn_event_calls Dataframe containing sample level cn event calls
#' @return patient_summary with a list of segments per patient and event summary considering and not considering MSAI
make_group_phased_segs_w_cn_calls_list <- function(sample_data, phased_segs_cn_event_calls) {

  unq_groups_df <- check_for_errors_in_analysis_groups(sample_data, phased_segs_cn_event_calls)
  
  group_phased_seg_cn_event_calls_list <- list()

  for (i in 1:nrow(unq_groups_df)) {

    group <- as.character(unq_groups_df[i,]$analysis_group)
    print(group)
    group_phased_seg_cn_event_calls_list[[group]] <- phased_segs_with_cn_event_calls[phased_segs_with_cn_event_calls$sample_id %in% sample_data[sample_data$analysis_group %in% group,]$sample_id,]

  }#end for (i in 1:nrow(unq_groups_df)) {

  group_phased_seg_cn_event_calls_list

}#end make_group_phased_segs_w_cn_calls <- function


#' Derive phased seg grangelist object
#' @param sample_data Dataframe containing information regarding each of the input samples and 
#' an column named analysis_group that shows which
#' @param phased_segs_cn_event_calls Dataframe containing sample level cn event calls
#' @return patient_summary with a list of segments per patient and event summary considering and not considering MSAI
make_group_phased_segs_grange_list <- function(sample_data, phased_segs_grange_list) {

  unq_groups_df <- check_for_errors_in_analysis_groups(sample_data, phased_segs_cn_event_calls)

  make_group_phased_segs_grange_list <- list()
  
  for (i in 1:nrow(unq_groups_df)) {

    group <- as.character(unq_groups_df[i,]$analysis_group)
    print(group)
    make_group_phased_segs_grange_list[[group]] <- phased_segs_grange_list[sample_data[sample_data$analysis_group %in% group,]$sample_id]

  }#end for (i in 1:nrow(unq_groups_df)) {

  make_group_phased_segs_grange_list

}#end make_group_phased_segs_grange_list


#' Derive patient-level copy number event summary
#' @param sample_data Dataframe containing information regarding each of the input samples and 
#' an column named analysis_group that shows which
#' @param phased_segs_cn_event_calls Dataframe containing sample level cn event calls
#' @return patient_summary with a list of segments per patient and event summary considering and not considering MSAI
check_for_errors_in_analysis_groups <- function(sample_data, phased_segs_cn_event_calls) {

  #Print the analysis groups being looked at
  if("analysis_group" %in% colnames(sample_data)) {

        message("analysis_group column found\n")
        analysis_group_is_factor <- is.factor(sample_data$analysis_group)
        print(analysis_group_is_factor)
        factor_message <- ifelse(analysis_group_is_factor, "analysis_group column is a factor", "analysis_group column is NOT a factor")
        message(factor_message)

  } else {

        message("analysis_group column not found. Aborting in check_for_errors_in_analysis_groups call.")
        STOP

  }

  if (any(is.na(sample_data$analysis_group))) {

	  stop("ERROR, NA in analysis group column. Fix this before running further.")

  } else {

	  print("No NAs found in the analysis group column, proceeding...")
  
  }

  #Are any samples to be excluded?

  if (any(sample_data$analysis_group %in% "EXCLUDE")) {

    message("Excluding the following samples:")
    print(sample_data[sample_data$analysis_group %in% "EXCLUDE",])

    sample_data <- sample_data[ ! sample_data$analysis_group %in% "EXCLUDE",] 

  }


  #Check if there are factors:
  unq_groups_df <- sample_data %>%
    group_by(analysis_group) %>%
    summarise(num_samples = n()) %>%
    arrange(analysis_group, .by_group=TRUE)


  message("Groups being plotted:")
  print(unq_groups_df)

  num_groups <- n_distinct(unq_groups_df$analysis_group)
  if(num_groups %in% c(0, 1)) {
        
        message("Insufficient number of groups provided. Aborting plot_analysis_across_groups_summary_cn_tracks." )
  }

  unq_groups_df

}#end check_for_errors_in_analysis_groups <- function


