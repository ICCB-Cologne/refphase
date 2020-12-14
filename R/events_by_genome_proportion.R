#' Calculating the proportion of the genome affected by copy number events
#' @param consensus_events A dataframe with patient-level consensus events per segment
events_by_genome_proportion <- function(consensus_events) { 

  genome_length <- sum(consensus_events$width)
  
  events_vector <- c("is_relative_amplification_mean","is_absolute_amplification_mean","is_relative_gain_mean","is_absolute_gain_mean","is_relative_loss_mean","is_absolute_loss_mean","is_relative_anyloss_mean","is_absolute_anyloss_mean",
                     "is_relative_amplification_ttest","is_absolute_amplification_ttest","is_relative_gain_ttest","is_absolute_gain_ttest","is_relative_loss_ttest","is_absolute_loss_ttest","is_relative_anyloss_ttest","is_absolute_anyloss_ttest",
                     "is_ai","is_LOH")
  
  events_premsai <- c(paste0(events_vector[1:(length(events_vector))],"_clonal"),paste0(events_vector[1:(length(events_vector))],"_subclonal"))
  events_nomsai <- c(paste0(c(paste0(events_vector[1:(length(events_vector))],"_clonal"),paste0(events_vector[1:(length(events_vector))],"_subclonal")),"_nomsai"))
  events_msai <- c(paste0(events_vector[1:(length(events_vector))],"_subclonal_msai"))
  events_parallel <- c(paste0(events_vector[c(1:6,9:14)],"_parallel"),"is_relative_gain_mean_strict_parallel","is_absolute_gain_mean_strict_parallel","is_relative_gain_ttest_strict_parallel","is_absolute_gain_ttest_strict_parallel")
  events <- c(events_premsai,events_nomsai,events_msai,events_parallel,"is_homozygous_deletion_clonal","is_homozygous_deletion_subclonal") #treating homozygous deletion as a special case
  
  genomeproportions <- lapply(consensus_events[,events],function(x) {proportion_genome(x,events_df=consensus_events,total_genome_length = genome_length)})
  
  ### creating a list of proportion-of-genome metrics for each of relative/absolute mean/ttest events sets 
  
  ### with MSAI AND LOH included
  ### used in final patient summary plot
  
  relative_events_scores_mean <- events_scores(c("is_relative_amplification_mean_clonal_nomsai","is_relative_gain_mean_clonal_nomsai","is_relative_anyloss_mean_clonal_nomsai",
                                                 "is_relative_amplification_mean_subclonal_nomsai","is_relative_amplification_mean_subclonal_msai","is_relative_gain_mean_subclonal_nomsai",
                                                 "is_relative_gain_mean_subclonal_msai","is_relative_anyloss_mean_subclonal_nomsai","is_relative_anyloss_mean_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(relative_events_scores_mean) <- c("Relative Events (Mean) - Proportion of Genome with any Amplification, Gain or Loss Event",
                                                 "Relative Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event",
                                                 "Relative Events (Mean) - Proportion of Event Segments with at least one Subclonal Event") 
  
  absolute_events_scores_mean <- events_scores(c("is_absolute_amplification_mean_clonal_nomsai","is_absolute_gain_mean_clonal_nomsai","is_absolute_anyloss_mean_clonal_nomsai",
                                                 "is_absolute_amplification_mean_subclonal_nomsai","is_absolute_amplification_mean_subclonal_msai","is_absolute_gain_mean_subclonal_nomsai",
                                                 "is_absolute_gain_mean_subclonal_msai","is_absolute_anyloss_mean_subclonal_nomsai","is_absolute_anyloss_mean_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(absolute_events_scores_mean) <- c("Absolute Events (Mean) - Proportion of Genome with any Amplification, Gain or Loss Event",
                                          "Absolute Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event",
                                          "Absolute Events (Mean) - Proportion of Event Segments with at least one Subclonal Event") 
  
  relative_events_scores_ttest <- events_scores(c("is_relative_amplification_ttest_clonal_nomsai","is_relative_gain_ttest_clonal_nomsai","is_relative_anyloss_ttest_clonal_nomsai",
                                                 "is_relative_amplification_ttest_subclonal_nomsai","is_relative_amplification_ttest_subclonal_msai","is_relative_gain_ttest_subclonal_nomsai",
                                                 "is_relative_gain_ttest_subclonal_msai","is_relative_anyloss_ttest_subclonal_nomsai","is_relative_anyloss_ttest_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(relative_events_scores_ttest) <- c("Relative Events (T-test) - Proportion of Genome with any Amplification, Gain or Loss Event",
                                          "Relative Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event",
                                          "Relative Events (T-test) - Proportion of Event Segments with at least one Subclonal Event") 
  
  absolute_events_scores_ttest <- events_scores(c("is_absolute_amplification_ttest_clonal_nomsai","is_absolute_gain_ttest_clonal_nomsai","is_absolute_anyloss_ttest_clonal_nomsai",
                                                  "is_absolute_amplification_ttest_subclonal_nomsai","is_absolute_amplification_ttest_subclonal_msai","is_absolute_gain_ttest_subclonal_nomsai",
                                                  "is_absolute_gain_ttest_subclonal_msai","is_absolute_anyloss_ttest_subclonal_nomsai","is_absolute_anyloss_ttest_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(absolute_events_scores_ttest) <- c("Absolute Events (T-test) - Proportion of Genome with any Amplification, Gain or Loss Event",
                                           "Absolute Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event",
                                           "Absolute Events (T-test) - Proportion of Event Segments with at least one Subclonal Event") 
  
  ### without MSAI but with LOH included
  ### for debugging only
  
  relative_events_scores_mean_nomsai <- events_scores(c("is_relative_amplification_mean_clonal","is_relative_gain_mean_clonal","is_relative_anyloss_mean_clonal",
                                                 "is_relative_amplification_mean_subclonal","is_relative_gain_mean_subclonal","is_relative_anyloss_mean_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(relative_events_scores_mean_nomsai) <- c("Relative Events (Mean) - Proportion of Genome with any Amplification, Gain or Loss Event (No MSAI)",
                                          "Relative Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No MSAI)",
                                          "Relative Events (Mean) - Proportion of Event Segments with at least one Subclonal Event (No MSAI)") 
  
  absolute_events_scores_mean_nomsai <- events_scores(c("is_absolute_amplification_mean_clonal","is_absolute_gain_mean_clonal","is_absolute_anyloss_mean_clonal",
                                                 "is_absolute_amplification_mean_subclonal","is_absolute_gain_mean_subclonal","is_absolute_anyloss_mean_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(absolute_events_scores_mean_nomsai) <- c("Absolute Events (Mean) - Proportion of Genome with any Amplification, Gain or Loss Event (No MSAI)",
                                          "Absolute Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No MSAI)",
                                          "Absolute Events (Mean) - Proportion of Event Segments with at least one Subclonal Event (No MSAI)") 
  
  relative_events_scores_ttest_nomsai <- events_scores(c("is_relative_amplification_ttest_clonal","is_relative_gain_ttest_clonal","is_relative_anyloss_ttest_clonal",
                                                  "is_relative_amplification_ttest_subclonal","is_relative_gain_ttest_subclonal","is_relative_anyloss_ttest_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(relative_events_scores_ttest_nomsai) <- c("Relative Events (T-test) - Proportion of Genome with any Amplification, Gain or Loss Event (No MSAI)",
                                           "Relative Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No MSAI)",
                                           "Relative Events (T-test) - Proportion of Event Segments with at least one Subclonal Event (No MSAI)") 
  
  absolute_events_scores_ttest_nomsai <- events_scores(c("is_absolute_amplification_ttest_clonal","is_absolute_gain_ttest_clonal","is_absolute_anyloss_ttest_clonal",
                                                  "is_absolute_amplification_ttest_subclonal","is_absolute_gain_ttest_subclonal","is_absolute_anyloss_ttest_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(absolute_events_scores_ttest_nomsai) <- c("Absolute Events (T-test) - Proportion of Genome with any Amplification, Gain or Loss Event (No MSAI)",
                                           "Absolute Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No MSAI)",
                                           "Absolute Events (T-test) - Proportion of Event Segments with at least one Subclonal Event (No MSAI)") 
  
  ### with MSAI but without LOH included
  ### for debugging only
  
  relative_events_scores_mean_noloh <- events_scores(c("is_relative_amplification_mean_clonal_nomsai","is_relative_gain_mean_clonal_nomsai","is_relative_loss_mean_clonal_nomsai",
                                                 "is_relative_amplification_mean_subclonal_nomsai","is_relative_amplification_mean_subclonal_msai","is_relative_gain_mean_subclonal_nomsai",
                                                 "is_relative_gain_mean_subclonal_msai","is_relative_loss_mean_subclonal_nomsai","is_relative_loss_mean_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(relative_events_scores_mean_noloh) <- c("Relative Events (Mean) - Proportion of Genome with any Amplification, Gain or Loss Event (No LOH)",
                                          "Relative Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No LOH)",
                                          "Relative Events (Mean) - Proportion of Event Segments with at least one Subclonal Event (No LOH)") 
  
  absolute_events_scores_mean_noloh <- events_scores(c("is_absolute_amplification_mean_clonal_nomsai","is_absolute_gain_mean_clonal_nomsai","is_absolute_loss_mean_clonal_nomsai",
                                                 "is_absolute_amplification_mean_subclonal_nomsai","is_absolute_amplification_mean_subclonal_msai","is_absolute_gain_mean_subclonal_nomsai",
                                                 "is_absolute_gain_mean_subclonal_msai","is_absolute_loss_mean_subclonal_nomsai","is_absolute_loss_mean_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(absolute_events_scores_mean_noloh) <- c("Absolute Events (Mean) - Proportion of Genome with any Amplification, Gain or Loss Event (No LOH)",
                                          "Absolute Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No LOH)",
                                          "Absolute Events (Mean) - Proportion of Event Segments with at least one Subclonal Event (No LOH)") 
  
  relative_events_scores_ttest_noloh <- events_scores(c("is_relative_amplification_ttest_clonal_nomsai","is_relative_gain_ttest_clonal_nomsai","is_relative_loss_ttest_clonal_nomsai",
                                                  "is_relative_amplification_ttest_subclonal_nomsai","is_relative_amplification_ttest_subclonal_msai","is_relative_gain_ttest_subclonal_nomsai",
                                                  "is_relative_gain_ttest_subclonal_msai","is_relative_loss_ttest_subclonal_nomsai","is_relative_loss_ttest_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(relative_events_scores_ttest_noloh) <- c("Relative Events (T-test) - Proportion of Genome with any Amplification, Gain or Loss Event (No LOH)",
                                           "Relative Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No LOH)",
                                           "Relative Events (T-test) - Proportion of Event Segments with at least one Subclonal Event (No LOH)") 
  
  absolute_events_scores_ttest_noloh <- events_scores(c("is_absolute_amplification_ttest_clonal_nomsai","is_absolute_gain_ttest_clonal_nomsai","is_absolute_loss_ttest_clonal_nomsai",
                                                  "is_absolute_amplification_ttest_subclonal_nomsai","is_absolute_amplification_ttest_subclonal_msai","is_absolute_gain_ttest_subclonal_nomsai",
                                                  "is_absolute_gain_ttest_subclonal_msai","is_absolute_loss_ttest_subclonal_nomsai","is_absolute_loss_ttest_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(absolute_events_scores_ttest_noloh) <- c("Absolute Events (T-test) - Proportion of Genome with any Amplification, Gain or Loss Event (No LOH)",
                                           "Absolute Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No LOH)",
                                           "Absolute Events (T-test) - Proportion of Event Segments with at least one Subclonal Event (No LOH)") 
  
  ### without MSAI or LOH included
  ### for debugging only
  
  relative_events_scores_mean_nomsainoloh <- events_scores(c("is_relative_amplification_mean_clonal","is_relative_gain_mean_clonal","is_relative_loss_mean_clonal",
                                                 "is_relative_amplification_mean_subclonal","is_relative_gain_mean_subclonal","is_relative_loss_mean_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(relative_events_scores_mean_nomsainoloh) <- c("Relative Events (Mean) - Proportion of Genome with any Amplification, Gain or Loss Event (No MSAI or LOH)",
                                          "Relative Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No MSAI or LOH)",
                                          "Relative Events (Mean) - Proportion of Event Segments with at least one Subclonal Event (No MSAI or LOH)") 
  
  absolute_events_scores_mean_nomsainoloh <- events_scores(c("is_absolute_amplification_mean_clonal","is_absolute_gain_mean_clonal","is_absolute_loss_mean_clonal",
                                                 "is_absolute_amplification_mean_subclonal","is_absolute_gain_mean_subclonal","is_absolute_loss_mean_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(absolute_events_scores_mean_nomsainoloh) <- c("Absolute Events (Mean) - Proportion of Genome with any Amplification, Gain or Loss Event (No MSAI or LOH)",
                                          "Absolute Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No MSAI or LOH)",
                                          "Absolute Events (Mean) - Proportion of Event Segments with at least one Subclonal Event (No MSAI or LOH)") 
  
  relative_events_scores_ttest_nomsainoloh <- events_scores(c("is_relative_amplification_ttest_clonal","is_relative_gain_ttest_clonal","is_relative_loss_ttest_clonal",
                                                  "is_relative_amplification_ttest_subclonal","is_relative_gain_ttest_subclonal","is_relative_loss_ttest_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(relative_events_scores_ttest_nomsainoloh) <- c("Relative Events (T-test) - Proportion of Genome with any Amplification, Gain or Loss Event (No MSAI or LOH)",
                                           "Relative Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No MSAI or LOH)",
                                           "Relative Events (T-test) - Proportion of Event Segments with at least one Subclonal Event (No MSAI or LOH)") 
  
  absolute_events_scores_ttest_nomsainoloh <- events_scores(c("is_absolute_amplification_ttest_clonal","is_absolute_gain_ttest_clonal","is_absolute_loss_ttest_clonal",
                                                  "is_absolute_amplification_ttest_subclonal","is_absolute_gain_ttest_subclonal","is_absolute_loss_ttest_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(absolute_events_scores_ttest_nomsainoloh) <- c("Absolute Events (T-test) - Proportion of Genome with any Amplification, Gain or Loss Event (No MSAI or LOH)",
                                           "Absolute Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No MSAI or LOH)",
                                           "Absolute Events (T-test) - Proportion of Event Segments with at least one Subclonal Event (No MSAI or LOH)") 
  
  ##################
  
  # creating a scores vector containing these patient-level genome proportion scores
  scores <- c(relative_events_scores_mean,absolute_events_scores_mean,relative_events_scores_ttest,absolute_events_scores_ttest,relative_events_scores_mean_noloh,absolute_events_scores_mean_noloh,relative_events_scores_ttest_noloh,absolute_events_scores_ttest_noloh,
              relative_events_scores_mean_nomsai,absolute_events_scores_mean_nomsai,relative_events_scores_ttest_nomsai,absolute_events_scores_ttest_nomsai,relative_events_scores_mean_nomsainoloh,absolute_events_scores_mean_nomsainoloh,relative_events_scores_ttest_nomsainoloh,absolute_events_scores_ttest_nomsainoloh)
  list(genomeproportions,scores)
}

# function to determine proportion of genome affected by certain events
proportion_genome <- function(x,events_df,total_genome_length) { 
  indices <- which(x == TRUE)
  event_genome_length <- sum(events_df$width[indices])
  proportion_genome_length <- event_genome_length / total_genome_length
  proportion_genome_length
}

# function to only retain rows in which at least one value is TRUE (e.g. at least one copy number event in selected columns is called)
keep <- function(selectevents,totaleventsdf) {apply(totaleventsdf[selectevents], 1, function(x) any(x))}

# function to return patient-level proportion of genome scores for selected events
events_scores <- function(events,events_df,total_genome_length) {
  
  # calculating proportion of genome subject to any (of amplification, gain, loss or LOH) events
  columns_of_interest <- events_df[c("width",events)] 
  events_to_sum <- keep(events,columns_of_interest)
  events_genomeprop <- (sum(columns_of_interest[events_to_sum,]$width)) / total_genome_length
  
  # calculating proportion of genome subject to subclonal events
  # EC: Note this includes MSAI events in otherwise clonal segments
  events_subclonal_to_sum <- keep(c(grep("subclonal", events, value=TRUE)),columns_of_interest)
  events_subclonal_genomeprop <- (sum(columns_of_interest[events_subclonal_to_sum,]$width)) / total_genome_length 
  
  # calculating proportion of events which are subclonal 
  subclonal_events_proportion <- (nrow(columns_of_interest[events_subclonal_to_sum,]))/(nrow(columns_of_interest[events_to_sum,]))  
  
  list(events_genomeprop,events_subclonal_genomeprop,subclonal_events_proportion)
  
}

