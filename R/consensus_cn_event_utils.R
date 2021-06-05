#' Consensus copy number event calling utility functions
#' @param cn_event_calls Dataframe with copy number event calls at a sample level
#' @param consensus_events Dataframe with consensus event calls based on segment level data

# Function initialising a dataframe with consensus information on each segment
create_consensus_dataframe <- function(cn_event_calls) {
  
  events <- cn_event_calls[!duplicated(cn_event_calls[c("seqnames","start","end")]),c("seqnames","start","end","width")]
  print(head(events)) 
  events$is_relative_amplification_mean_clonal <- FALSE ; events$is_absolute_amplification_clonal <- FALSE
  events$is_relative_amplification_mean_subclonal <- FALSE ; events$is_absolute_amplification_subclonal <- FALSE
  events$is_relative_amplification_mean_subclonal_prop <- NA ; events$is_absolute_amplification_subclonal_prop <- NA
  events$is_relative_gain_mean_clonal <- FALSE ; events$is_absolute_gain_clonal <- FALSE
  events$is_relative_gain_mean_subclonal <- FALSE ; events$is_absolute_gain_subclonal <- FALSE
  events$is_relative_gain_mean_subclonal_prop <- NA ; events$is_absolute_gain_subclonal_prop <- NA
  events$is_relative_loss_mean_clonal <- FALSE ; events$is_absolute_loss_clonal <- FALSE
  events$is_relative_loss_mean_subclonal <- FALSE ; events$is_absolute_loss_subclonal <- FALSE
  events$is_relative_loss_mean_subclonal_prop <- NA ; events$is_absolute_loss_subclonal_prop <- NA
  
  events$is_relative_amplification_ttest_clonal <- FALSE 
  events$is_relative_amplification_ttest_subclonal <- FALSE 
  events$is_relative_amplification_ttest_subclonal_prop <- NA
  events$is_relative_gain_ttest_clonal <- FALSE 
  events$is_relative_gain_ttest_subclonal <- FALSE 
  events$is_relative_gain_ttest_subclonal_prop <- NA 
  events$is_relative_loss_ttest_clonal <- FALSE 
  events$is_relative_loss_ttest_subclonal <- FALSE 
  events$is_relative_loss_ttest_subclonal_prop <- NA 
  
  events$is_LOH_clonal <- FALSE 
  events$is_LOH_subclonal <- FALSE 
  events$is_LOH_subclonal_prop <- NA 
  events$is_homozygous_deletion_clonal <- FALSE 
  events$is_homozygous_deletion_subclonal <- FALSE 
  events$is_homozygous_deletion_subclonal_prop <- NA 
  events$is_ai_clonal <- FALSE 
  events$is_ai_subclonal <- FALSE 
  events$is_ai_subclonal_prop <- NA 
  
  events$is_msai <- FALSE
  
  #TODO, replaced the below lines with a function: calc_consensus_parallel Not sure if optimal discuss and check.
  # #Let's add the parallel evolution events here to maitain the pattern and keep it separate from the plotting
  # events$is_parallel_LOH <- FALSE
  # events$is_parallel_gain <- FALSE
  # events$is_parallel_loss <- FALSE
  # events$is_parallel_amp <- FALSE
  # #This is necessary because we may have a situation where there is a parallel gain between two samples but also a separate parallel amp
  # #Beteen another two further separate samples.
  # events$is_strict_parallel_gain <- FALSE

  
  events
}#end create_consensus_dataframe <- function

# # Function to calculate consensus events
# calc_consensus <- function(event_type, sample_cn_events, events_df, num_samples) {

#   frequency_table <- sample_cn_events[,c(event_type, "seqnames", "start")] %>% count(sample_cn_events[[event_type]], sample_cn_events$seqnames, sample_cn_events$start) 
#   colnames(frequency_table) <- c("event","chrom","start","frequency")

#   for (j in 1:nrow(frequency_table)) {

#     if ((frequency_table[,"event"][j] == TRUE) & (frequency_table[,"frequency"][j] == num_samples) & (!is.na(frequency_table[,"event"][j]))) {
#       clonalitycall <- paste0(event_type,"_clonal")
#       events_df[which((events_df$seqnames == frequency_table$chrom[j]) & 
#                                (events_df$start == frequency_table$start[j])),clonalitycall] <- TRUE
#     } else if ((frequency_table[,"event"][j] == TRUE) & (frequency_table[,"frequency"][j] != num_samples) & (!is.na(frequency_table[,"event"][j]))) {
#       clonalitycall <- paste0(event_type,"_subclonal")
#       events_df[which((events_df$seqnames == frequency_table$chrom[j]) & 
#                                (events_df$start == frequency_table$start[j])),clonalitycall] <- TRUE
#       subclonalityprop <- paste0(event_type,"_subclonal_prop")
#       events_df[which((events_df$seqnames == frequency_table$chrom[j]) & 
#                                (events_df$start == frequency_table$start[j])),subclonalityprop] <- ((frequency_table[,"frequency"][j]) / num_samples)
#     }

#   }#end for (j in 1:nrow(frequency_table)) 
#   events_df
# }#end calc_consensus <- function


calc_consensus <- function(event_type, sample_cn_events, events_df, num_samples) {

  frequency_table <- sample_cn_events[,c(event_type, "seqnames", "start")] %>% count(sample_cn_events[[event_type]], sample_cn_events$seqnames, sample_cn_events$start) 
  colnames(frequency_table) <- c("event","chrom","start","frequency")

  for (j in 1:nrow(frequency_table)) {

    if ((frequency_table[,"event"][j,] == TRUE) & (frequency_table[,"frequency"][j,] == num_samples) & (!is.na(frequency_table[,"event"][j,]))) {
      clonalitycall <- paste0(event_type,"_clonal")
      events_df[which((events_df$seqnames == frequency_table$chrom[j]) & 
                               (events_df$start == frequency_table$start[j])),clonalitycall] <- TRUE
    } else if ((frequency_table[,"event"][j,] == TRUE) & (frequency_table[,"frequency"][j,] != num_samples) & (!is.na(frequency_table[,"event"][j,]))) {
      clonalitycall <- paste0(event_type,"_subclonal")
      events_df[which((events_df$seqnames == frequency_table$chrom[j]) & 
                               (events_df$start == frequency_table$start[j])),clonalitycall] <- TRUE
      subclonalityprop <- paste0(event_type,"_subclonal_prop")
      events_df[which((events_df$seqnames == frequency_table$chrom[j]) & 
                               (events_df$start == frequency_table$start[j])),subclonalityprop] <- ((frequency_table[,"frequency"][j,]) / num_samples)
    }

  }#end for (j in 1:nrow(frequency_table)) 
  events_df
}#end calc_consensus <- function



#' Function to calculate parallel consensus events
#' 
#' @param modifiable_events_df Sample information containing sample_id and segmentation path
#' @param phased_segs_w_cn_events
#' @param cn_event_columns_df
#' @return final_events_df
#' 
calc_consensus_parallel <- function(modifiable_events_df, phased_segs_w_cn_events, cn_event_columns_df) {

  cn_event_system_vec <- colnames(cn_event_columns_df)

  msai_events_df =  phased_segs_w_cn_events %>%
  mutate(ai_and_maj_allele_is_A = paste0(.[["is_ai"]], "_",.[["mirrored_vs_ref"]])) %>%
  group_by(seqnames, start, end) %>%
    summarise(
        #MSai is present between at least two regions
        #ai all A
        ai_all_ref = ifelse( ! any(ai_and_maj_allele_is_A %in% "TRUE_TRUE") && any(ai_and_maj_allele_is_A %in% "TRUE_FALSE"), TRUE, FALSE),
        #ai all B
        ai_all_alt = ifelse( any(ai_and_maj_allele_is_A %in% "TRUE_TRUE") && ! any(ai_and_maj_allele_is_A %in% "TRUE_FALSE"), TRUE, FALSE),
        #MSai
        is_msai = ifelse(any(ai_and_maj_allele_is_A %in% "TRUE_TRUE") && any(ai_and_maj_allele_is_A %in% "TRUE_FALSE"), TRUE, FALSE)
    )
  modifiable_events_df$is_msai <- msai_events_df$is_msai
  modifiable_events_df$ai_all_ref <- msai_events_df$ai_all_ref
  modifiable_events_df$ai_all_alt <- msai_events_df$ai_all_alt


  #Let's do parallel LOH separately as it's not the relative to ploidy
  #EC this should now be redundant 16 Feb 2021
  parallel_LOH_events_df =  phased_segs_w_cn_events %>%
  mutate(LOH_maj_cn = paste0(.[["is_LOH"]], "_",.[["mirrored_vs_ref"]])) %>%
  group_by(seqnames, start, end) %>%
    summarise(
        #LOH all A
        LOH_all_ref = ifelse( ! any(LOH_maj_cn %in% "TRUE_TRUE") && any(LOH_maj_cn %in% "TRUE_FALSE"), TRUE, FALSE),
        #LOH all B
        LOH_all_alt = ifelse(any(LOH_maj_cn %in% "TRUE_TRUE") && ! any(LOH_maj_cn %in% "TRUE_FALSE"), TRUE, FALSE),
        #MSai LOH aka parallel LOH:
        is_LOH_parallel = ifelse(any(LOH_maj_cn %in% "TRUE_TRUE") && any(LOH_maj_cn %in% "TRUE_FALSE"), TRUE, FALSE)
    )
  modifiable_events_df$is_LOH_parallel <- parallel_LOH_events_df$is_LOH_parallel
  modifiable_events_df$LOH_all_ref <- parallel_LOH_events_df$LOH_all_ref
  modifiable_events_df$LOH_all_alt <- parallel_LOH_events_df$LOH_all_alt
  #TODO we need to work out whether the LOH or ai is any of the combinations of allele combinations detailed below.


  # i_e_a
  # i_n_r

  # naiEvB#ToDO figure out some way of thortening all of this- also adding in some code to cover the strict gain ccase
  # Also, should we be including NAs as likely blalance...? Why do the NAs happen at all?

  for (cn_event_system in cn_event_system_vec) {

    cn_events_vec <- cn_event_columns_df[,cn_event_system]
    names(cn_events_vec) <- rownames(cn_event_columns_df)

    parallel_summary_events =  phased_segs_w_cn_events %>%
    mutate(amp_maj_cn = paste0(.[["is_ai"]], "_", .[[cn_events_vec["amplification"]]], "_", .[["mirrored_vs_ref"]])) %>%
    mutate(gain_maj_cn = paste0(.[["is_ai"]], "_", .[[cn_events_vec["gain"]]], "_", .[["mirrored_vs_ref"]])) %>%
    mutate(loss_maj_cn = paste0(.[["is_ai"]], "_", .[[cn_events_vec["loss"]]], "_", .[["mirrored_vs_ref"]])) %>%
    mutate(strict_gain_maj_cn = paste0(.[["is_ai"]], "_", .[[cn_events_vec["gain"]]], "_", .[[cn_events_vec["amplification"]]], "_", .[["mirrored_vs_ref"]])) %>%
    
    group_by(seqnames, start, end) %>%
        summarise (
        #all instances of relative to ploidy cn events are ai with major allele being A allele 
        amp_all_ai_ref = ifelse( ! any("TRUE_TRUE_TRUE" %in% amp_maj_cn) && any("TRUE_TRUE_FALSE" %in% amp_maj_cn) && ! any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% amp_maj_cn), TRUE, FALSE),
        gain_all_ai_ref = ifelse( ! any("TRUE_TRUE_TRUE" %in% gain_maj_cn) && any("TRUE_TRUE_FALSE" %in% gain_maj_cn) && ! any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% gain_maj_cn), TRUE, FALSE),
        loss_all_ai_ref = ifelse( ! any("TRUE_TRUE_TRUE" %in% loss_maj_cn) && any("TRUE_TRUE_FALSE" %in% loss_maj_cn) && ! any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% loss_maj_cn), TRUE, FALSE),
        strict_gain_all_ai_ref = ifelse( ! any("TRUE_TRUE_FALSE_TRUE" %in% strict_gain_maj_cn) && any("TRUE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn) && ! any("FALSE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn), TRUE, FALSE),
        #all instances of relative to ploidy cn events are ai with major allele being B allele 
        amp_all_ai_alt = ifelse(any("TRUE_TRUE_TRUE" %in% amp_maj_cn) && ! any("TRUE_TRUE_FALSE" %in% amp_maj_cn) && ! any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% amp_maj_cn), TRUE, FALSE),
        gain_all_ai_alt = ifelse(any("TRUE_TRUE_TRUE" %in% gain_maj_cn) && ! any("TRUE_TRUE_FALSE" %in% gain_maj_cn) && ! any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% gain_maj_cn), TRUE, FALSE),
        loss_all_ai_alt = ifelse(any("TRUE_TRUE_TRUE" %in% loss_maj_cn) && ! any("TRUE_TRUE_FALSE" %in% loss_maj_cn) && ! any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% loss_maj_cn), TRUE, FALSE),
        strict_gain_all_ai_alt = ifelse(any("TRUE_TRUE_FALSE_TRUE" %in% strict_gain_maj_cn) && ! any("TRUE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn) && ! any("FALSE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn), TRUE, FALSE),
        #all instances of relative to ploidy cn events are balanced or ai with major allele being A allele 
        amp_ai_ref_bal = ifelse(any("TRUE_TRUE_TRUE" %in% amp_maj_cn) && ! any("TRUE_TRUE_FALSE" %in% amp_maj_cn) && any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% amp_maj_cn), TRUE, FALSE),
        gain_ai_ref_bal = ifelse(any("TRUE_TRUE_TRUE" %in% gain_maj_cn) && ! any("TRUE_TRUE_FALSE" %in% gain_maj_cn) && any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% gain_maj_cn), TRUE, FALSE),
        loss_ai_ref_bal = ifelse(any("TRUE_TRUE_TRUE" %in% loss_maj_cn) && ! any("TRUE_TRUE_FALSE" %in% loss_maj_cn) && any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% loss_maj_cn), TRUE, FALSE),
        strict_gain_ai_ref_bal = ifelse(any("TRUE_TRUE_FALSE_TRUE" %in% strict_gain_maj_cn) && ! any("TRUE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn) && any("FALSE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn), TRUE, FALSE),
        #all instances of relative to ploidy cn events are balanced or ai with major allele being B allele 
        amp_ai_alt_bal = ifelse( ! any("TRUE_TRUE_TRUE" %in% amp_maj_cn) && any("TRUE_TRUE_FALSE" %in% amp_maj_cn) && any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% amp_maj_cn), TRUE, FALSE),
        gain_ai_alt_bal = ifelse( ! any("TRUE_TRUE_TRUE" %in% gain_maj_cn) && any("TRUE_TRUE_FALSE" %in% gain_maj_cn) && any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% gain_maj_cn), TRUE, FALSE),
        loss_ai_alt_bal = ifelse( ! any("TRUE_TRUE_TRUE" %in% loss_maj_cn) && any("TRUE_TRUE_FALSE" %in% loss_maj_cn) && any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% loss_maj_cn), TRUE, FALSE),
        strict_gain_ai_alt_bal = ifelse( ! any("TRUE_TRUE_FALSE_TRUE" %in% strict_gain_maj_cn) && any("TRUE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn) && any("FALSE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn), TRUE, FALSE),
        #all instances of relative to ploidy cn events are balanced.
        amp_all_bal = ifelse( ! any("TRUE_TRUE_TRUE" %in% amp_maj_cn) && ! any("TRUE_TRUE_FALSE" %in% amp_maj_cn) && any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% amp_maj_cn), TRUE, FALSE),
        gain_all_bal = ifelse( ! any("TRUE_TRUE_TRUE" %in% gain_maj_cn) && ! any("TRUE_TRUE_FALSE" %in% gain_maj_cn) && any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% gain_maj_cn), TRUE, FALSE),
        loss_all_bal = ifelse( ! any("TRUE_TRUE_TRUE" %in% loss_maj_cn) && ! any("TRUE_TRUE_FALSE" %in% loss_maj_cn) && any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% loss_maj_cn), TRUE, FALSE),
        strict_gain_all_bal = ifelse( ! any("TRUE_TRUE_FALSE_TRUE" %in% strict_gain_maj_cn) && ! any("TRUE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn) && any("FALSE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn), TRUE, FALSE),
        #Parallel and balanced
        parallel_and_bal_amp = ifelse(any("TRUE_TRUE_TRUE" %in% amp_maj_cn) && any("TRUE_TRUE_FALSE" %in% amp_maj_cn) && any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% amp_maj_cn), TRUE, FALSE),
        parallel_and_bal_gain = ifelse(any("TRUE_TRUE_TRUE" %in% gain_maj_cn) && any("TRUE_TRUE_FALSE" %in% gain_maj_cn) && any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% gain_maj_cn), TRUE, FALSE),
        parallel_and_bal_loss = ifelse(any("TRUE_TRUE_TRUE" %in% loss_maj_cn) && any("TRUE_TRUE_FALSE" %in% loss_maj_cn) && any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% loss_maj_cn), TRUE, FALSE),
        parallel_and_bal_strict_gain = ifelse(any("TRUE_TRUE_FALSE_TRUE" %in% strict_gain_maj_cn) && any("TRUE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn) && any("FALSE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn), TRUE, FALSE),
        #Parallel events, need to have allelic imbalance in all cases
        parallel_no_bal_amp = ifelse(any("TRUE_TRUE_TRUE" %in% amp_maj_cn) && any("TRUE_TRUE_FALSE" %in% amp_maj_cn) && ! any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% amp_maj_cn), TRUE, FALSE),
        parallel_no_bal_gain = ifelse(any("TRUE_TRUE_TRUE" %in% gain_maj_cn) && any("TRUE_TRUE_FALSE" %in% gain_maj_cn) &&  ! any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% gain_maj_cn), TRUE, FALSE),
        parallel_no_bal_loss = ifelse(any("TRUE_TRUE_TRUE" %in% loss_maj_cn) && any("TRUE_TRUE_FALSE" %in% loss_maj_cn) && ! any(c("FALSE_TRUE_FALSE","NA_TRUE_FALSE") %in% loss_maj_cn), TRUE, FALSE),
        parallel_no_bal_strict_gain = ifelse(any("TRUE_TRUE_FALSE_TRUE" %in% strict_gain_maj_cn) && any("TRUE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn) && ! any("FALSE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn), TRUE, FALSE),
        #Any parallel, no split
        parallel_amp = ifelse(any("TRUE_TRUE_TRUE" %in% amp_maj_cn) && any("TRUE_TRUE_FALSE" %in% amp_maj_cn), TRUE, FALSE),
        parallel_gain = ifelse(any("TRUE_TRUE_TRUE" %in% gain_maj_cn) && any("TRUE_TRUE_FALSE" %in% gain_maj_cn), TRUE, FALSE),
        parallel_loss = ifelse(any("TRUE_TRUE_TRUE" %in% loss_maj_cn) && any("TRUE_TRUE_FALSE" %in% loss_maj_cn), TRUE, FALSE),
        parallel_strict_gain = ifelse(any("TRUE_TRUE_FALSE_TRUE" %in% strict_gain_maj_cn) && any("TRUE_TRUE_FALSE_FALSE" %in% strict_gain_maj_cn), TRUE, FALSE)
        ) %>% ungroup()

    modifiable_events_df[, paste0(cn_events_vec["amplification"], "_all_ai_ref")] <- parallel_summary_events$amp_all_ai_ref
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_all_ai_ref")] <- parallel_summary_events$gain_all_ai_ref
    modifiable_events_df[, paste0(cn_events_vec["loss"], "_all_ai_ref")] <- parallel_summary_events$loss_all_ai_ref
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_strict", "_all_ai_ref")] <- parallel_summary_events$strict_gain_all_ai_ref

    modifiable_events_df[, paste0(cn_events_vec["amplification"], "_all_ai_alt")] <- parallel_summary_events$amp_all_ai_alt
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_all_ai_alt")] <- parallel_summary_events$gain_all_ai_alt
    modifiable_events_df[, paste0(cn_events_vec["loss"], "_all_ai_alt")] <- parallel_summary_events$loss_all_ai_alt
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_strict", "_all_ai_alt")] <- parallel_summary_events$strict_gain_all_ai_alt

    modifiable_events_df[, paste0(cn_events_vec["amplification"], "_ai_ref_bal")] <- parallel_summary_events$amp_ai_ref_bal
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_ai_ref_bal")] <- parallel_summary_events$gain_ai_ref_bal
    modifiable_events_df[, paste0(cn_events_vec["loss"], "_ai_ref_bal")] <- parallel_summary_events$loss_ai_ref_bal
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_strict", "_ai_ref_bal")] <- parallel_summary_events$strict_gain_ai_ref_bal

    modifiable_events_df[, paste0(cn_events_vec["amplification"], "_ai_alt_bal")] <- parallel_summary_events$amp_ai_alt_bal
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_ai_alt_bal")] <- parallel_summary_events$gain_ai_alt_bal
    modifiable_events_df[, paste0(cn_events_vec["loss"], "_ai_alt_bal")] <- parallel_summary_events$loss_ai_alt_bal
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_strict", "ai_alt_bal")] <- parallel_summary_events$strict_gain_ai_alt_bal

    modifiable_events_df[, paste0(cn_events_vec["amplification"], "_all_bal")] <- parallel_summary_events$amp_all_bal
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_all_bal")] <- parallel_summary_events$gain_all_bal
    modifiable_events_df[, paste0(cn_events_vec["loss"], "_all_bal")] <- parallel_summary_events$loss_all_bal
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_strict", "_all_bal")] <- parallel_summary_events$strict_gain_all_bal

    modifiable_events_df[, paste0(cn_events_vec["amplification"], "_parallel_and_bal")] <- parallel_summary_events$parallel_and_bal_amp
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_parallel_and_bal")] <- parallel_summary_events$parallel_and_bal_gain
    modifiable_events_df[, paste0(cn_events_vec["loss"], "_parallel_and_bal")] <- parallel_summary_events$parallel_and_bal_loss
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_strict", "_parallel_and_bal")] <- parallel_summary_events$parallel_and_bal_strict_gain

    modifiable_events_df[, paste0(cn_events_vec["amplification"], "_parallel_no_bal")] <- parallel_summary_events$parallel_no_bal_amp
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_parallel_no_bal")] <- parallel_summary_events$parallel_no_bal_gain
    modifiable_events_df[, paste0(cn_events_vec["loss"], "_parallel_no_bal")] <- parallel_summary_events$parallel_no_bal_loss
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_strict", "_parallel_no_bal")] <- parallel_summary_events$parallel_no_bal_strict_gain

    modifiable_events_df[, paste0(cn_events_vec["amplification"], "_parallel")] <- parallel_summary_events$parallel_amp
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_parallel")] <- parallel_summary_events$parallel_gain
    modifiable_events_df[, paste0(cn_events_vec["loss"], "_parallel")] <- parallel_summary_events$parallel_loss
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_strict", "_parallel")] <- parallel_summary_events$parallel_strict_gain

  }#for (cn_event_system in cn_event_system_vec) {
  
  modifiable_events_df

}#end calc_consensus_parallel <- function


# Function initialising columns which account for msai and no msai
initialise_msai_columns <- function(events) {
  
  events$is_relative_amplification_mean_clonal_nomsai <- FALSE; #events$is_relative_amplification_mean_clonal_msai <- FALSE
  events$is_absolute_amplification_clonal_nomsai <- FALSE; #events$is_absolute_amplification_clonal_msai <- FALSE
  events$is_relative_amplification_mean_subclonal_nomsai <- FALSE; events$is_relative_amplification_mean_subclonal_msai <- FALSE
  events$is_absolute_amplification_subclonal_nomsai <- FALSE; events$is_absolute_amplification_subclonal_msai <- FALSE
  events$is_relative_gain_mean_clonal_nomsai <- FALSE; #events$is_relative_gain_mean_clonal_msai <- FALSE
  events$is_absolute_gain_clonal_nomsai <- FALSE; #events$is_absolute_gain_clonal_msai <- FALSE
  events$is_relative_gain_mean_subclonal_nomsai <- FALSE; events$is_relative_gain_mean_subclonal_msai <- FALSE
  events$is_absolute_gain_subclonal_nomsai <- FALSE; events$is_absolute_gain_subclonal_msai <- FALSE
  events$is_relative_loss_mean_clonal_nomsai <- FALSE; #events$is_relative_loss_mean_clonal_msai <- FALSE
  events$is_absolute_loss_clonal_nomsai <- FALSE; #events$is_absolute_loss_clonal_msai <- FALSE
  events$is_relative_loss_mean_subclonal_nomsai <- FALSE; events$is_relative_loss_mean_subclonal_msai <- FALSE
  events$is_absolute_loss_subclonal_nomsai <- FALSE; events$is_absolute_loss_subclonal_msai <- FALSE
  
  events$is_relative_amplification_ttest_clonal_nomsai <- FALSE; #events$is_relative_amplification_ttest_clonal_msai <- FALSE
  events$is_relative_amplification_ttest_subclonal_nomsai <- FALSE; events$is_relative_amplification_ttest_subclonal_msai <- FALSE
  events$is_relative_gain_ttest_clonal_nomsai <- FALSE; #events$is_relative_gain_ttest_clonal_msai <- FALSE
  events$is_relative_gain_ttest_subclonal_nomsai <- FALSE ; events$is_relative_gain_ttest_subclonal_msai <- FALSE 
  events$is_relative_loss_ttest_clonal_nomsai <- FALSE; #events$is_relative_loss_ttest_clonal_msai <- FALSE
  events$is_relative_loss_ttest_subclonal_nomsai <- FALSE; events$is_relative_loss_ttest_subclonal_msai <- FALSE
  
  events$is_LOH_clonal_nomsai <- FALSE; #events$is_LOH_clonal_msai <- FALSE
  events$is_LOH_subclonal_nomsai <- FALSE; events$is_LOH_subclonal_msai <- FALSE
  events$is_ai_clonal_nomsai <- FALSE; #events$is_ai_clonal_msai <- FALSE
  events$is_ai_subclonal_nomsai <- FALSE; #events$is_ai_subclonal_msai <- FALSE
  
  events
  
}

#Calculating MSai consensus events
#Clonal events at MSai segments become subclonal events with MSai
#Subclonal events at MSai segments only become subclonal events with MSai if the MSai is specifically affecting the samples with events

accounting_for_msai <- function(x,events_df) {
  
  clonalcall <- paste0(x,"_clonal")
  subclonalcall <- paste0(x,"_subclonal")
  clonalnomsaicall <- paste0(x,"_clonal_nomsai")
  subclonalnomsaicall <- paste0(x,"_subclonal_nomsai")
  #clonalmsaicall <- paste0(x,"_clonal_msai")
  subclonalmsaicall <- paste0(x,"_subclonal_msai")
  
  for (j in 1:nrow(events_df)) { # check NA assignments here for ttest case
    if ((events_df$is_msai[j] == FALSE) & (events_df[,clonalcall][j] == TRUE) & (!is.na(events_df[,clonalcall][j]))) {
        events_df[,clonalnomsaicall][j] <- TRUE 
    } else if (x != "is_ai") {
      if ((events_df[,paste0(x,"_parallel")][j] == FALSE) & (events_df[,subclonalcall][j] == TRUE) & (!is.na(events_df[,subclonalcall][j]))) {
      events_df[,subclonalnomsaicall][j] <- TRUE 
      }
    } else if ((x == "is_ai") & (events_df[,"is_msai"][j] == FALSE) & (events_df[,subclonalcall][j] == TRUE) & (!is.na(events_df[,subclonalcall][j]))) {
      events_df[,subclonalnomsaicall][j] <- TRUE 
    }
  
  }#end for (j in 1:nrow(events_df)) {
  events_df
}#end accounting_for_msai <- function

### Combining loss and LOH calls to match the loss definition in the Watkins et al 2020 Nature paper 
# TODO: EC to streamline
combine_loss_and_LOH_calls <- function(events) {
  
  events$is_relative_anyloss_mean_clonal <- FALSE; events$is_relative_anyloss_mean_clonal_nomsai <- FALSE 
  events$is_relative_anyloss_mean_subclonal <- FALSE; events$is_relative_anyloss_mean_subclonal_nomsai <- FALSE; events$is_relative_anyloss_mean_subclonal_msai <- FALSE
  events$is_relative_anyloss_ttest_clonal <- FALSE; events$is_relative_anyloss_ttest_clonal_nomsai <- FALSE 
  events$is_relative_anyloss_ttest_subclonal <- FALSE; events$is_relative_anyloss_ttest_subclonal_nomsai <- FALSE; events$is_relative_anyloss_ttest_subclonal_msai <- FALSE
  events$is_absolute_anyloss_clonal <- FALSE; events$is_absolute_anyloss_clonal_nomsai <- FALSE 
  events$is_absolute_anyloss_subclonal <- FALSE; events$is_absolute_anyloss_subclonal_nomsai <- FALSE; events$is_absolute_anyloss_subclonal_msai <- FALSE

  events$is_relative_anyloss_mean_parallel <- FALSE; events$is_relative_anyloss_ttest_parallel <- FALSE; events$is_absolute_anyloss_parallel <- FALSE
  
  for (i in 1:nrow(events)) {
  
    events$is_relative_anyloss_mean_clonal[i] <- ifelse((events$is_relative_loss_mean_clonal[i] == TRUE) | (events$is_LOH_clonal[i] == TRUE), TRUE, FALSE)
    events$is_relative_anyloss_mean_clonal_nomsai[i] <- ifelse((events$is_relative_loss_mean_clonal_nomsai[i] == TRUE) | (events$is_LOH_clonal_nomsai[i] == TRUE), TRUE, FALSE) #EC to check this
    events$is_relative_anyloss_mean_subclonal[i] <- ifelse((events$is_relative_loss_mean_clonal[i] == FALSE) & (events$is_LOH_clonal[i] == FALSE) & ((events$is_relative_loss_mean_subclonal[i] == TRUE) | (events$is_LOH_subclonal[i] == TRUE)), TRUE, FALSE)
    events$is_relative_anyloss_mean_subclonal_nomsai[i] <- ifelse((events$is_relative_loss_mean_clonal_nomsai[i] == FALSE) & (events$is_LOH_clonal_nomsai[i] == FALSE) & ((events$is_relative_loss_mean_subclonal_nomsai[i] == TRUE) | (events$is_LOH_subclonal_nomsai[i] == TRUE)) & ((events$is_relative_loss_mean_subclonal_msai[i] == FALSE) | (events$is_LOH_subclonal_msai[i] == FALSE)), TRUE, FALSE) #EC to check this
    events$is_relative_anyloss_mean_subclonal_msai[i] <- ifelse((events$is_relative_loss_mean_clonal_nomsai[i] == FALSE) & (events$is_LOH_clonal_nomsai[i] == FALSE) & ((events$is_relative_loss_mean_subclonal_msai[i] == TRUE) | (events$is_LOH_subclonal_msai[i] == TRUE)), TRUE, FALSE) #EC to check this
    events$is_relative_anyloss_ttest_clonal[i] <- ifelse((events$is_relative_loss_ttest_clonal[i] == TRUE) | (events$is_LOH_clonal[i] == TRUE), TRUE, FALSE)
    events$is_relative_anyloss_ttest_clonal_nomsai[i] <- ifelse((events$is_relative_loss_ttest_clonal_nomsai[i] == TRUE) | (events$is_LOH_clonal_nomsai[i] == TRUE), TRUE, FALSE) #EC to check this
    events$is_relative_anyloss_ttest_subclonal[i] <- ifelse((events$is_relative_loss_ttest_clonal[i] == FALSE) & (events$is_LOH_clonal[i] == FALSE) & ((events$is_relative_loss_ttest_subclonal[i] == TRUE) | (events$is_LOH_subclonal[i] == TRUE)), TRUE, FALSE)
    events$is_relative_anyloss_ttest_subclonal_nomsai[i] <- ifelse((events$is_relative_loss_ttest_clonal_nomsai[i] == FALSE) & (events$is_LOH_clonal_nomsai[i] == FALSE) & ((events$is_relative_loss_ttest_subclonal_nomsai[i] == TRUE) | (events$is_LOH_subclonal_nomsai[i] == TRUE)) & ((events$is_relative_loss_ttest_subclonal_msai[i] == FALSE) | (events$is_LOH_subclonal_msai[i] == FALSE)), TRUE, FALSE) #EC to check this
    events$is_relative_anyloss_ttest_subclonal_msai[i] <- ifelse((events$is_relative_loss_ttest_clonal_nomsai[i] == FALSE) & (events$is_LOH_clonal_nomsai[i] == FALSE) & ((events$is_relative_loss_ttest_subclonal_msai[i] == TRUE) | (events$is_LOH_subclonal_msai[i] == TRUE)), TRUE, FALSE) #EC to check this
    events$is_absolute_anyloss_clonal[i] <- ifelse((events$is_absolute_loss_clonal[i] == TRUE) | (events$is_LOH_clonal[i] == TRUE), TRUE, FALSE)
    events$is_absolute_anyloss_clonal_nomsai[i] <- ifelse((events$is_absolute_loss_clonal_nomsai[i] == TRUE) | (events$is_LOH_clonal_nomsai[i] == TRUE), TRUE, FALSE) #EC to check this
    events$is_absolute_anyloss_subclonal[i] <- ifelse((events$is_absolute_loss_clonal[i] == FALSE) & (events$is_LOH_clonal[i] == FALSE) & ((events$is_absolute_loss_subclonal[i] == TRUE) | (events$is_LOH_subclonal[i] == TRUE)), TRUE, FALSE)
    events$is_absolute_anyloss_subclonal_nomsai[i] <- ifelse((events$is_absolute_loss_clonal_nomsai[i] == FALSE) & (events$is_LOH_clonal_nomsai[i] == FALSE) & ((events$is_absolute_loss_subclonal_nomsai[i] == TRUE) | (events$is_LOH_subclonal_nomsai[i] == TRUE)) & ((events$is_absolute_loss_subclonal_msai[i] == FALSE) | (events$is_LOH_subclonal_msai[i] == FALSE)), TRUE, FALSE) #EC to check this
    events$is_absolute_anyloss_subclonal_msai[i] <- ifelse((events$is_absolute_loss_clonal_nomsai[i] == FALSE) & (events$is_LOH_clonal_nomsai[i] == FALSE) & ((events$is_absolute_loss_subclonal_msai[i] == TRUE) | (events$is_LOH_subclonal_msai[i] == TRUE)), TRUE, FALSE) #EC to check this

    events$is_relative_anyloss_mean_parallel[i] <- ifelse(((events$is_relative_loss_mean_parallel[i] == TRUE) | (events$is_LOH_parallel[i] == TRUE)), TRUE, FALSE) #EC to check this
    events$is_relative_anyloss_ttest_parallel[i] <- ifelse(((events$is_relative_loss_ttest_parallel[i] == TRUE) | (events$is_LOH_parallel[i] == TRUE)), TRUE, FALSE) #EC to check this
    events$is_absolute_anyloss_parallel[i] <- ifelse(((events$is_absolute_loss_parallel[i] == TRUE) | (events$is_LOH_parallel[i] == TRUE)), TRUE, FALSE) #EC to check this

  }#end for (i in 1:nrow(events))
 
  events
  
}#end combine_loss_and_LOH_calls <- function

