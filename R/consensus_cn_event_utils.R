#' Consensus copy number event calling utility functions
#' @param cn_event_calls Dataframe with copy number event calls at a sample level
#' @param consensus_events Dataframe with consensus event calls based on segment level data

# Function initialising a dataframe with consensus information on each segment
create_consensus_dataframe <- function(cn_event_calls) {
  
  events <- cn_event_calls[!duplicated(cn_event_calls[c("seqnames","start","end")]),c("seqnames","start","end","width")]
  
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

# Function to calculate consensus events
calc_consensus <- function(event_type, sample_cn_events, events_df, num_samples) {
  frequency_table <- sample_cn_events[,c(event_type, "seqnames", "start")] %>% count(sample_cn_events[[event_type]], sample_cn_events$seqnames, sample_cn_events$start) 
  colnames(frequency_table) <- c("event","chrom","start","frequency")
  
  for (j in 1:nrow(frequency_table)) {

    if ((frequency_table[,"event"][j] == TRUE) & (frequency_table[,"frequency"][j] == num_samples) & (!is.na(frequency_table[,"event"][j]))) {
      clonalitycall <- paste0(event_type,"_clonal")
      events_df[which((events_df$seqnames == frequency_table$chrom[j]) & 
                               (events_df$start == frequency_table$start[j])),clonalitycall] <- TRUE
    } else if ((frequency_table[,"event"][j] == TRUE) & (frequency_table[,"frequency"][j] != num_samples) & (!is.na(frequency_table[,"event"][j]))) {
      clonalitycall <- paste0(event_type,"_subclonal")
      events_df[which((events_df$seqnames == frequency_table$chrom[j]) & 
                               (events_df$start == frequency_table$start[j])),clonalitycall] <- TRUE
      subclonalityprop <- paste0(event_type,"_subclonal_prop")
      events_df[which((events_df$seqnames == frequency_table$chrom[j]) & 
                               (events_df$start == frequency_table$start[j])),subclonalityprop] <- ((frequency_table[,"frequency"][j]) / num_samples)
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
  #Let's do parallel LOH separately as it's not the relative to ploidy
  parallel_LOH_events_df =  phased_segs_w_cn_events %>%
  mutate(LOH_maj_cn = paste0(.[["is_LOH"]], "_",.[["msai_mirrored_vs_ref"]])) #%>%
  
  parallel_LOH_events <- parallel_LOH_events_df[which(parallel_LOH_events_df$LOH_maj_cn != "FALSE_FALSE" & parallel_LOH_events_df$LOH_maj_cn != "FALSE_TRUE"),
                                                 c("seqnames", "start", "end", "LOH_maj_cn")] %>% count(seqnames, start, end, LOH_maj_cn)
  parallel_LOH_events <- parallel_LOH_events[duplicated(parallel_LOH_events[c("seqnames","start","end")]),]; if (nrow(parallel_LOH_events) > 0) {parallel_LOH_events$n <- TRUE}
  modifiable_events_df$is_LOH_parallel <- FALSE; if (nrow(parallel_LOH_events) > 0) {modifiable_events_df <- merge(modifiable_events_df,parallel_LOH_events[,!colnames(parallel_LOH_events) %in% c("LOH_maj_cn")],
                                                                                                                      by.x=c("seqnames","start","end"),by.y=c("seqnames","start","end"),all.x=TRUE)
  for (i in 1:nrow(modifiable_events_df)) {if (!is.na(modifiable_events_df$n[i])) {modifiable_events_df[["is_LOH_parallel"]][i] <- TRUE }}; modifiable_events_df$n <- NULL} 

  ### TOCHECK: TW legacy code
  #group_by(seqnames, start, end) %>%
  #  summarise(
  #      parallel_LOH = ifelse(any(LOH_maj_cn %in% "TRUE_TRUE") && any(LOH_maj_cn %in% "TRUE_FALSE"), TRUE, FALSE)
  #  )
  #modifiable_events_df$is_LOH_parallel <- parallel_LOH_events_df$parallel_LOH
  
  for (cn_event_system in cn_event_system_vec) {

    cn_events_vec <- cn_event_columns_df[,cn_event_system]
    names(cn_events_vec) <- rownames(cn_event_columns_df)

    parallel_summary_events =  phased_segs_w_cn_events %>%
    mutate(amp_maj_cn = paste0(.[[cn_events_vec["amplification"]]], "_", .[["msai_mirrored_vs_ref"]])) %>%
    mutate(gain_maj_cn = paste0(.[[cn_events_vec["gain"]]], "_", .[["msai_mirrored_vs_ref"]])) %>%
    mutate(loss_maj_cn = paste0(.[[cn_events_vec["loss"]]], "_", .[["msai_mirrored_vs_ref"]])) %>%
    mutate(strict_gain_maj_cn = paste0(.[[cn_events_vec["gain"]]], "_", .[[cn_events_vec["amplification"]]], "_", .[["msai_mirrored_vs_ref"]])) #%>%
    
    parallel_amp_events <- parallel_summary_events[which(parallel_summary_events$amp_maj_cn != "FALSE_FALSE" & parallel_summary_events$amp_maj_cn != "FALSE_TRUE"),
                                                   c("seqnames", "start", "end", "amp_maj_cn")] %>% count(seqnames, start, end, amp_maj_cn)
    parallel_gain_events <- parallel_summary_events[which(parallel_summary_events$gain_maj_cn != "FALSE_FALSE" & parallel_summary_events$gain_maj_cn != "FALSE_TRUE"),
                                                    c("seqnames", "start", "end", "gain_maj_cn")] %>% count(seqnames, start, end, gain_maj_cn)
    parallel_loss_events <- parallel_summary_events[which(parallel_summary_events$loss_maj_cn != "FALSE_FALSE" & parallel_summary_events$gain_maj_cn != "FALSE_TRUE"),
                                                    c("seqnames", "start", "end", "loss_maj_cn")] %>% count(seqnames, start, end, loss_maj_cn)
    parallel_strict_gain_events <- parallel_summary_events[which(parallel_summary_events$strict_gain_maj_cn != "FALSE_FALSE_FALSE" & parallel_summary_events$strict_gain_maj_cn != "FALSE_TRUE_FALSE" 
                                                                 & parallel_summary_events$strict_gain_maj_cn != "FALSE_TRUE_TRUE" & parallel_summary_events$strict_gain_maj_cn != "TRUE_TRUE_FALSE"
                                                                 & parallel_summary_events$strict_gain_maj_cn != "TRUE_TRUE_TRUE" & parallel_summary_events$strict_gain_maj_cn != "FALSE_FALSE_TRUE"),
                                                           c("seqnames", "start", "end", "strict_gain_maj_cn")] %>% count(seqnames, start, end, strict_gain_maj_cn)
    
    parallel_amp_events <- parallel_amp_events[duplicated(parallel_amp_events[c("seqnames","start","end")]),]; if (nrow(parallel_amp_events) > 0) {parallel_amp_events$n <- TRUE}
    parallel_gain_events <- parallel_gain_events[duplicated(parallel_gain_events[c("seqnames","start","end")]),]; if (nrow(parallel_gain_events) > 0) {parallel_gain_events$n <- TRUE}
    parallel_loss_events <- parallel_loss_events[duplicated(parallel_loss_events[c("seqnames","start","end")]),]; if (nrow(parallel_loss_events) > 0) {parallel_loss_events$n <- TRUE}
    parallel_strict_gain_events <- parallel_strict_gain_events[duplicated(parallel_strict_gain_events[c("seqnames","start","end")]),]; if (nrow(parallel_strict_gain_events) > 0) {parallel_strict_gain_events$n <- TRUE}
    
    modifiable_events_df[, paste0(cn_events_vec["amplification"], "_parallel")] <- FALSE; if (nrow(parallel_amp_events) > 0) {modifiable_events_df <- merge(modifiable_events_df,parallel_amp_events[,!colnames(parallel_amp_events) %in% c("amp_maj_cn")],
                                                                                                                        by.x=c("seqnames","start","end"),by.y=c("seqnames","start","end"),all.x=TRUE)
    for (i in 1:nrow(modifiable_events_df)) {if (!is.na(modifiable_events_df$n[i])) {modifiable_events_df[[paste0(cn_events_vec["amplification"], "_parallel")]][i] <- TRUE }}; modifiable_events_df$n <- NULL}
    
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_parallel")] <- FALSE; if (nrow(parallel_gain_events) > 0) {modifiable_events_df <- merge(modifiable_events_df,parallel_gain_events[,!colnames(parallel_gain_events) %in% c("gain_maj_cn")],
                                                                                                               by.x=c("seqnames","start","end"),by.y=c("seqnames","start","end"),all.x=TRUE)
    for (i in 1:nrow(modifiable_events_df)) {if (!is.na(modifiable_events_df$n[i])) {modifiable_events_df[[paste0(cn_events_vec["gain"], "_parallel")]][i] <- TRUE }}; modifiable_events_df$n <- NULL}
    
    modifiable_events_df[, paste0(cn_events_vec["loss"], "_parallel")] <- FALSE; if (nrow(parallel_loss_events) > 0) {modifiable_events_df <- merge(modifiable_events_df,parallel_loss_events[,!colnames(parallel_loss_events) %in% c("loss_maj_cn")],
                                                                                                               by.x=c("seqnames","start","end"),by.y=c("seqnames","start","end"),all.x=TRUE)
    for (i in 1:nrow(modifiable_events_df)) {if (!is.na(modifiable_events_df$n[i])) {modifiable_events_df[[paste0(cn_events_vec["loss"], "_parallel")]][i] <- TRUE}}; modifiable_events_df$n <- NULL}
    
    modifiable_events_df[, paste0(cn_events_vec["gain"], "_strict", "_parallel")] <- FALSE; if (nrow(parallel_strict_gain_events) > 0) {modifiable_events_df <- merge(modifiable_events_df,parallel_strict_gain_events[,!colnames(parallel_strict_gain_events) %in% c("strict_gain_maj_cn")],
                                                                                                                          by.x=c("seqnames","start","end"),by.y=c("seqnames","start","end"),all.x=TRUE)
    for (i in 1:nrow(modifiable_events_df)) {if (!is.na(modifiable_events_df$n[i])) {modifiable_events_df[[paste0(cn_events_vec["gain"], "_strict_parallel")]][i] <- TRUE}}; modifiable_events_df$n <- NULL}
    
    ### TOCHECK: TW legacy code
    #  group_by(seqnames, start, end) %>%
    #    summarise(
    #    parallel_amp = ifelse(any("TRUE_TRUE" %in% amp_maj_cn) && any("TRUE_FALSE" %in% amp_maj_cn), TRUE, FALSE),
    #    parallel_gain = ifelse(any("TRUE_TRUE" %in% gain_maj_cn) && any("TRUE_FALSE" %in% gain_maj_cn), TRUE, FALSE),
    #    parallel_loss = ifelse(any("TRUE_TRUE" %in% loss_maj_cn) && any("TRUE_FALSE" %in% loss_maj_cn), TRUE, FALSE),
    #    parallel_strict_gain = ifelse(any("TRUE_FALSE_TRUE" %in% strict_gain_maj_cn) && any("TRUE_FALSE_FALSE" %in% strict_gain_maj_cn), TRUE, FALSE)
    #) %>% ungroup()
    #modifiable_events_df[, paste0(cn_events_vec["amplification"], "_parallel")] <- parallel_summary_events$parallel_amp
    #modifiable_events_df[, paste0(cn_events_vec["gain"], "_parallel")] <- parallel_summary_events$parallel_gain
    #modifiable_events_df[, paste0(cn_events_vec["loss"], "_parallel")] <- parallel_summary_events$parallel_loss
    #modifiable_events_df[, paste0(cn_events_vec["gain"], "_strict", "_parallel")] <- parallel_summary_events$parallel_strict_gain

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
  events$is_ai_subclonal_nomsai <- FALSE; events$is_ai_subclonal_msai <- FALSE
  
  events
  
}

### Redefining clonal events as subclonal if the segment has MSAI
accounting_for_msai <- function(x,events_df) {
  
  clonalcall <- paste0(x,"_clonal")
  subclonalcall <- paste0(x,"_subclonal")
  clonalnomsaicall <- paste0(x,"_clonal_nomsai")
  subclonalnomsaicall <- paste0(x,"_subclonal_nomsai")
  #clonalmsaicall <- paste0(x,"_clonal_msai")
  subclonalmsaicall <- paste0(x,"_subclonal_msai")
  
  for (j in 1:nrow(events_df)) {
    if ((events_df$is_msai[j] == TRUE) & (events_df[,clonalcall][j] == TRUE) & (!is.na(events_df[,clonalcall][j]))) {
      events_df[,subclonalmsaicall][j] <- TRUE
    } else if ((events_df$is_msai[j] == FALSE) & (events_df[,clonalcall][j] == TRUE) & (!is.na(events_df[,clonalcall][j]))) {
      events_df[,clonalnomsaicall][j] <- TRUE 
    } else if ((events_df$is_msai[j] == TRUE) & (events_df[,subclonalcall][j] == TRUE) & (!is.na(events_df[,subclonalcall][j]))) {
      events_df[,subclonalmsaicall][j] <- TRUE 
    } else if ((events_df$is_msai[j] == FALSE) & (events_df[,subclonalcall][j] == TRUE) & (!is.na(events_df[,subclonalcall][j]))) {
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
    events$is_relative_anyloss_mean_clonal_nomsai[i] <- ifelse((events$is_relative_loss_mean_clonal_nomsai[i] == TRUE) | (events$is_LOH_clonal_nomsai[i] == TRUE), TRUE, FALSE)
    events$is_relative_anyloss_mean_subclonal[i] <- ifelse((events$is_relative_loss_mean_clonal[i] == FALSE) & (events$is_LOH_clonal[i] == FALSE) & ((events$is_relative_loss_mean_subclonal[i] == TRUE) | (events$is_LOH_subclonal[i] == TRUE)), TRUE, FALSE)
    events$is_relative_anyloss_mean_subclonal_nomsai[i] <- ifelse((events$is_relative_loss_mean_clonal_nomsai[i] == FALSE) & (events$is_LOH_clonal_nomsai[i] == FALSE) & ((events$is_relative_loss_mean_subclonal_nomsai[i] == TRUE) | (events$is_LOH_subclonal_nomsai[i] == TRUE)), TRUE, FALSE)
    events$is_relative_anyloss_mean_subclonal_msai[i] <- ifelse((events$is_relative_loss_mean_clonal_nomsai[i] == FALSE) & (events$is_LOH_clonal_nomsai[i] == FALSE) & ((events$is_relative_loss_mean_subclonal_msai[i] == TRUE) | (events$is_LOH_subclonal_msai[i] == TRUE)), TRUE, FALSE)
    events$is_relative_anyloss_ttest_clonal[i] <- ifelse((events$is_relative_loss_ttest_clonal[i] == TRUE) | (events$is_LOH_clonal[i] == TRUE), TRUE, FALSE)
    events$is_relative_anyloss_ttest_clonal_nomsai[i] <- ifelse((events$is_relative_loss_ttest_clonal_nomsai[i] == TRUE) | (events$is_LOH_clonal_nomsai[i] == TRUE), TRUE, FALSE)
    events$is_relative_anyloss_ttest_subclonal[i] <- ifelse((events$is_relative_loss_ttest_clonal[i] == FALSE) & (events$is_LOH_clonal[i] == FALSE) & ((events$is_relative_loss_ttest_subclonal[i] == TRUE) | (events$is_LOH_subclonal[i] == TRUE)), TRUE, FALSE)
    events$is_relative_anyloss_ttest_subclonal_nomsai[i] <- ifelse((events$is_relative_loss_ttest_clonal_nomsai[i] == FALSE) & (events$is_LOH_clonal_nomsai[i] == FALSE) & ((events$is_relative_loss_ttest_subclonal_nomsai[i] == TRUE) | (events$is_LOH_subclonal_nomsai[i] == TRUE)), TRUE, FALSE)
    events$is_relative_anyloss_ttest_subclonal_msai[i] <- ifelse((events$is_relative_loss_ttest_clonal_nomsai[i] == FALSE) & (events$is_LOH_clonal_nomsai[i] == FALSE) & ((events$is_relative_loss_ttest_subclonal_msai[i] == TRUE) | (events$is_LOH_subclonal_msai[i] == TRUE)), TRUE, FALSE)
    events$is_absolute_anyloss_clonal[i] <- ifelse((events$is_absolute_loss_clonal[i] == TRUE) | (events$is_LOH_clonal[i] == TRUE), TRUE, FALSE)
    events$is_absolute_anyloss_clonal_nomsai[i] <- ifelse((events$is_absolute_loss_clonal_nomsai[i] == TRUE) | (events$is_LOH_clonal_nomsai[i] == TRUE), TRUE, FALSE)
    events$is_absolute_anyloss_subclonal[i] <- ifelse((events$is_absolute_loss_clonal[i] == FALSE) & (events$is_LOH_clonal[i] == FALSE) & ((events$is_absolute_loss_subclonal[i] == TRUE) | (events$is_LOH_subclonal[i] == TRUE)), TRUE, FALSE)
    events$is_absolute_anyloss_subclonal_nomsai[i] <- ifelse((events$is_absolute_loss_clonal_nomsai[i] == FALSE) & (events$is_LOH_clonal_nomsai[i] == FALSE) & ((events$is_absolute_loss_subclonal_nomsai[i] == TRUE) | (events$is_LOH_subclonal_nomsai[i] == TRUE)), TRUE, FALSE)
    events$is_absolute_anyloss_subclonal_msai[i] <- ifelse((events$is_absolute_loss_clonal_nomsai[i] == FALSE) & (events$is_LOH_clonal_nomsai[i] == FALSE) & ((events$is_absolute_loss_subclonal_msai[i] == TRUE) | (events$is_LOH_subclonal_msai[i] == TRUE)), TRUE, FALSE)

    events$is_relative_anyloss_mean_parallel[i] <- ifelse(((events$is_relative_loss_mean_parallel[i] == TRUE) | (events$is_LOH_parallel[i] == TRUE)), TRUE, FALSE)
    events$is_relative_anyloss_ttest_parallel[i] <- ifelse(((events$is_relative_loss_ttest_parallel[i] == TRUE) | (events$is_LOH_parallel[i] == TRUE)), TRUE, FALSE)
    events$is_absolute_anyloss_parallel[i] <- ifelse(((events$is_absolute_loss_parallel[i] == TRUE) | (events$is_LOH_parallel[i] == TRUE)), TRUE, FALSE)

  }#end for (i in 1:nrow(events))
 
  events
  
}#end combine_loss_and_LOH_calls <- function

