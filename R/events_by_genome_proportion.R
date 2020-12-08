#' Calculating the proportion of the genome affected by copy number events
#' @param consensus_events A dataframe with patient-level consensus events per segment
events_by_genome_proportion <- function(consensus_events) { 

  genome_length <- sum(consensus_events$width)
  
  events_vector <- c("is_relative_amplification_mean","is_absolute_amplification_mean","is_relative_gain_mean","is_absolute_gain_mean","is_relative_loss_mean","is_absolute_loss_mean",
                     "is_relative_amplification_ttest","is_absolute_amplification_ttest","is_relative_gain_ttest","is_absolute_gain_ttest","is_relative_loss_ttest","is_absolute_loss_ttest",
                     "is_ai","is_LOH","is_homozygous_deletion")
  
  events_premsai <- c(paste0(events_vector,"_clonal"),paste0(events_vector,"_subclonal"))
  events_postmsai <- c(paste0(c(paste0(events_vector[1:(length(events_vector)-1)],"_clonal"),paste0(events_vector[1:(length(events_vector)-1)],"_subclonal")),"_msai"))
  events <- c(events_premsai,events_postmsai)
  
  genomeproportions <- lapply(consensus_events[,events],function(x) {proportion_genome(x,events_df=consensus_events,total_genome_length = genome_length)})
  
  # creating a list of proportion-of-genome metrics for each of relative/absolute mean/ttest events sets 
  # TODO: streamline into a mapping function # EC 20201119
  
  ####
  ## without LOH included
  
  premsai_relative_events_scores_mean <- events_scores(c("is_relative_amplification_mean_clonal","is_relative_amplification_mean_subclonal","is_relative_gain_mean_clonal",
                                                         "is_relative_gain_mean_subclonal","is_relative_loss_mean_clonal","is_relative_loss_mean_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(premsai_relative_events_scores_mean) <- c("Pre-MSAI Relative Events (Mean) - Proportion of Genome with any Amplification, Gain or Loss Event",
                                                 "Pre-MSAI Relative Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event",
                                                 "Pre-MSAI Relative Events (Mean) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  postmsai_relative_events_scores_mean <- events_scores(c("is_relative_amplification_mean_clonal_msai","is_relative_amplification_mean_subclonal_msai","is_relative_gain_mean_clonal_msai",
                                                          "is_relative_gain_mean_subclonal_msai","is_relative_loss_mean_clonal_msai","is_relative_loss_mean_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(postmsai_relative_events_scores_mean) <- c("Post-MSAI Relative Events (Mean) - Proportion of Genome with any Amplification, Gain or Loss Event",
                                                 "Post-MSAI Relative Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event",
                                                 "Post-MSAI Relative Events (Mean) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  premsai_absolute_events_scores_mean <- events_scores(c("is_absolute_amplification_mean_clonal","is_absolute_amplification_mean_subclonal","is_absolute_gain_mean_clonal",
                                                         "is_absolute_gain_mean_subclonal","is_absolute_loss_mean_clonal","is_absolute_loss_mean_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(premsai_absolute_events_scores_mean) <- c("Pre-MSAI Absolute Events (Mean) - Proportion of Genome with any Amplification, Gain or Loss Event",
                                                 "Pre-MSAI Absolute Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event",
                                                 "Pre-MSAI Absolute Events (Mean) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  postmsai_absolute_events_scores_mean <- events_scores(c("is_absolute_amplification_mean_clonal_msai","is_absolute_amplification_mean_subclonal_msai","is_absolute_gain_mean_clonal_msai",
                                                          "is_absolute_gain_mean_subclonal_msai","is_absolute_loss_mean_clonal_msai","is_absolute_loss_mean_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(postmsai_absolute_events_scores_mean) <- c("Post-MSAI Absolute Events (Mean) - Proportion of Genome with any Amplification, Gain or Loss Event",
                                                 "Post-MSAI Absolute Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event",
                                                 "Post-MSAI Absolute Events (Mean) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  premsai_relative_events_scores_ttest <- events_scores(c("is_relative_amplification_ttest_clonal","is_relative_amplification_ttest_subclonal","is_relative_gain_ttest_clonal",
                                                         "is_relative_gain_ttest_subclonal","is_relative_loss_ttest_clonal","is_relative_loss_ttest_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(premsai_relative_events_scores_ttest) <- c("Pre-MSAI Relative Events (T-test) - Proportion of Genome with any Amplification, Gain or Loss Event",
                                                 "Pre-MSAI Relative Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event",
                                                 "Pre-MSAI Relative Events (T-test) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  postmsai_relative_events_scores_ttest <- events_scores(c("is_relative_amplification_ttest_clonal_msai","is_relative_amplification_ttest_subclonal_msai","is_relative_gain_ttest_clonal_msai",
                                                          "is_relative_gain_ttest_subclonal_msai","is_relative_loss_ttest_clonal_msai","is_relative_loss_ttest_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(postmsai_relative_events_scores_ttest) <- c("Post-MSAI Relative Events (T-test) - Proportion of Genome with any Amplification, Gain or Loss Event",
                                                 "Post-MSAI Relative Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event",
                                                 "Post-MSAI Relative Events (T-test) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  premsai_absolute_events_scores_ttest <- events_scores(c("is_absolute_amplification_ttest_clonal","is_absolute_amplification_ttest_subclonal","is_absolute_gain_ttest_clonal",
                                                         "is_absolute_gain_ttest_subclonal","is_absolute_loss_ttest_clonal","is_absolute_loss_ttest_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(premsai_absolute_events_scores_ttest) <- c("Pre-MSAI Absolute Events (T-test) - Proportion of Genome with any Amplification, Gain or Loss Event",
                                                 "Pre-MSAI Absolute Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event",
                                                 "Pre-MSAI Absolute Events (T-test) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  postmsai_absolute_events_scores_ttest <- events_scores(c("is_absolute_amplification_ttest_clonal_msai","is_absolute_amplification_ttest_subclonal_msai","is_absolute_gain_ttest_clonal_msai",
                                                          "is_absolute_gain_ttest_subclonal_msai","is_absolute_loss_ttest_clonal_msai","is_absolute_loss_ttest_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(postmsai_absolute_events_scores_ttest) <- c("Post-MSAI Absolute Events (T-test) - Proportion of Genome with any Amplification, Gain or Loss Event",
                                                 "Post-MSAI Absolute Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event",
                                                 "Post-MSAI Absolute Events (T-test) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  ##############
  ## with LOH included
  
  premsai_relative_events_scores_mean_with_LOH <- events_scores(c("is_relative_amplification_mean_clonal","is_relative_amplification_mean_subclonal","is_relative_gain_mean_clonal",
                                                         "is_relative_gain_mean_subclonal","is_relative_loss_mean_clonal","is_relative_loss_mean_subclonal","is_LOH_clonal","is_LOH_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(premsai_relative_events_scores_mean_with_LOH) <- c("Pre-MSAI Relative Events (Mean) - Proportion of Genome with any Amplification, Gain, Loss or LOH Event",
                                                  "Pre-MSAI Relative Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain, Subclonal Loss or Subclonal LOH Event",
                                                  "Pre-MSAI Relative Events (Mean) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  postmsai_relative_events_scores_mean_with_LOH <- events_scores(c("is_relative_amplification_mean_clonal_msai","is_relative_amplification_mean_subclonal_msai","is_relative_gain_mean_clonal_msai",
                                                          "is_relative_gain_mean_subclonal_msai","is_relative_loss_mean_clonal_msai","is_relative_loss_mean_subclonal_msai","is_LOH_clonal_msai","is_LOH_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(postmsai_relative_events_scores_mean_with_LOH) <- c("Post-MSAI Relative Events (Mean) - Proportion of Genome with any Amplification, Gain, Loss or LOH Event",
                                                   "Post-MSAI Relative Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain, Subclonal Loss or Subclonal LOH Event",
                                                   "Post-MSAI Relative Events (Mean) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  premsai_absolute_events_scores_mean_with_LOH <- events_scores(c("is_absolute_amplification_mean_clonal","is_absolute_amplification_mean_subclonal","is_absolute_gain_mean_clonal",
                                                         "is_absolute_gain_mean_subclonal","is_absolute_loss_mean_clonal","is_absolute_loss_mean_subclonal","is_LOH_clonal","is_LOH_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(premsai_absolute_events_scores_mean_with_LOH) <- c("Pre-MSAI Absolute Events (Mean) - Proportion of Genome with any Amplification, Gain, Loss or LOH Event",
                                                  "Pre-MSAI Absolute Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain, Subclonal Loss or Subclonal LOH Event",
                                                  "Pre-MSAI Absolute Events (Mean) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  postmsai_absolute_events_scores_mean_with_LOH <- events_scores(c("is_absolute_amplification_mean_clonal_msai","is_absolute_amplification_mean_subclonal_msai","is_absolute_gain_mean_clonal_msai",
                                                          "is_absolute_gain_mean_subclonal_msai","is_absolute_loss_mean_clonal_msai","is_absolute_loss_mean_subclonal_msai","is_LOH_clonal_msai","is_LOH_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(postmsai_absolute_events_scores_mean_with_LOH) <- c("Post-MSAI Absolute Events (Mean) - Proportion of Genome with any Amplification, Gain, Loss or LOH Event",
                                                   "Post-MSAI Absolute Events (Mean) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain, Subclonal Loss or Subclonal LOH Event",
                                                   "Post-MSAI Absolute Events (Mean) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  premsai_relative_events_scores_ttest_with_LOH <- events_scores(c("is_relative_amplification_ttest_clonal","is_relative_amplification_ttest_subclonal","is_relative_gain_ttest_clonal",
                                                          "is_relative_gain_ttest_subclonal","is_relative_loss_ttest_clonal","is_relative_loss_ttest_subclonal","is_LOH_clonal","is_LOH_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(premsai_relative_events_scores_ttest_with_LOH) <- c("Pre-MSAI Relative Events (T-test) - Proportion of Genome with any Amplification, Gain, Loss or LOH Event",
                                                   "Pre-MSAI Relative Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain, Subclonal Loss or Subclonal LOH Event",
                                                   "Pre-MSAI Relative Events (T-test) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  postmsai_relative_events_scores_ttest_with_LOH <- events_scores(c("is_relative_amplification_ttest_clonal_msai","is_relative_amplification_ttest_subclonal_msai","is_relative_gain_ttest_clonal_msai",
                                                           "is_relative_gain_ttest_subclonal_msai","is_relative_loss_ttest_clonal_msai","is_relative_loss_ttest_subclonal_msai","is_LOH_clonal_msai","is_LOH_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(postmsai_relative_events_scores_ttest_with_LOH) <- c("Post-MSAI Relative Events (T-test) - Proportion of Genome with any Amplification, Gain, Loss or LOH Event",
                                                    "Post-MSAI Relative Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain, Subclonal Loss or Subclonal LOH Event",
                                                    "Post-MSAI Relative Events (T-test) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  premsai_absolute_events_scores_ttest_with_LOH <- events_scores(c("is_absolute_amplification_ttest_clonal","is_absolute_amplification_ttest_subclonal","is_absolute_gain_ttest_clonal",
                                                          "is_absolute_gain_ttest_subclonal","is_absolute_loss_ttest_clonal","is_absolute_loss_ttest_subclonal","is_LOH_clonal","is_LOH_subclonal"),events_df = consensus_events,total_genome_length = genome_length)
  names(premsai_absolute_events_scores_ttest_with_LOH) <- c("Pre-MSAI Absolute Events (T-test) - Proportion of Genome with any Amplification, Gain, Loss or LOH Event",
                                                   "Pre-MSAI Absolute Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain, Subclonal Loss or Subclonal LOH Event",
                                                   "Pre-MSAI Absolute Events (T-test) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  postmsai_absolute_events_scores_ttest_with_LOH <- events_scores(c("is_absolute_amplification_ttest_clonal_msai","is_absolute_amplification_ttest_subclonal_msai","is_absolute_gain_ttest_clonal_msai",
                                                           "is_absolute_gain_ttest_subclonal_msai","is_absolute_loss_ttest_clonal_msai","is_absolute_loss_ttest_subclonal_msai","is_LOH_clonal_msai","is_LOH_subclonal_msai"),events_df = consensus_events,total_genome_length = genome_length)
  names(postmsai_absolute_events_scores_ttest_with_LOH) <- c("Post-MSAI Absolute Events (T-test) - Proportion of Genome with any Amplification, Gain, Loss or LOH Event",
                                                    "Post-MSAI Absolute Events (T-test) - Proportion of Genome with any Subclonal Amplification, Subclonal Gain, Subclonal Loss or Subclonal LOH Event",
                                                    "Post-MSAI Absolute Events (T-test) - Proportion of Segments with at least one Event called for which at least one is Subclonal") 
  
  ##################
  
  # creating a scores vector containing these patient-level genome proportion scores
  scores <- c(premsai_relative_events_scores_mean,postmsai_relative_events_scores_mean,premsai_absolute_events_scores_mean,postmsai_absolute_events_scores_mean,
              premsai_relative_events_scores_ttest,postmsai_relative_events_scores_ttest,premsai_absolute_events_scores_ttest,postmsai_absolute_events_scores_ttest,
              premsai_relative_events_scores_mean_with_LOH,postmsai_relative_events_scores_mean_with_LOH,premsai_absolute_events_scores_mean_with_LOH,postmsai_absolute_events_scores_mean_with_LOH,
              premsai_relative_events_scores_ttest_with_LOH,postmsai_relative_events_scores_ttest_with_LOH,premsai_absolute_events_scores_ttest_with_LOH,postmsai_absolute_events_scores_ttest_with_LOH)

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
  events_subclonal_to_sum <- keep((grep("subclonal", events, value=TRUE)),columns_of_interest)
  events_subclonal_genomeprop <- (sum(columns_of_interest[events_subclonal_to_sum,]$width)) / total_genome_length 
  
  # calculating proportion of events which are subclonal 
  subclonal_events_proportion <- (nrow(columns_of_interest[events_subclonal_to_sum,]))/(nrow(columns_of_interest[events_to_sum,]))  
  
  list(events_genomeprop,events_subclonal_genomeprop,subclonal_events_proportion)
  
}

