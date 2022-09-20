#' Calculating the proportion of the genome affected by copy number events
#' @param consensus_events A dataframe with patient-level consensus events per segment
events_by_genome_proportion <- function(consensus_events) {
  genome_length <- sum(consensus_events$width)

  events <- colnames(consensus_events)[which(grepl("is", colnames(consensus_events)) & (!grepl("prop", colnames(consensus_events))))]

  genomeproportions <- lapply(consensus_events[, events], function(x) {
    proportion_genome(x, events_df = consensus_events, total_genome_length = genome_length)
  })

  ### creating a list of proportion-of-genome metrics for each of relative/absolute mean/ttest events sets

  ### with MSAI AND LOH included
  ### used in final patient summary plot

  relative_events_scores_mean <- events_scores(c(
    #"is_relative_amplification_mean_clonal_nomsai", 
    "is_relative_gain_mean_clonal_nomsai",
    "is_relative_anyloss_mean_clonal_nomsai",
    #"is_relative_amplification_mean_subclonal_nomsai", "is_relative_amplification_mean_parallel", 
    "is_relative_gain_mean_subclonal_nomsai","is_relative_gain_mean_parallel",
    "is_relative_anyloss_mean_subclonal_nomsai", "is_relative_anyloss_mean_parallel"
  ), events_df = consensus_events, total_genome_length = genome_length)
  names(relative_events_scores_mean) <- c(
    "Relative Events (Mean) - Proportion of Genome with any Gain or Loss Event", #Amplification, 
    "Relative Events (Mean) - Proportion of Genome with any Clonal Gain or Clonal Loss Event", #Clonal Amplification, 
    "Relative Events (Mean) - Proportion of Genome with any Subclonal Gain or Subclonal Loss Event", #Subclonal Amplification, 
    "Relative Events (Mean) - Proportion of Event Segments with at least one Subclonal Event",
    "Relative Events (Mean) - Proportion of Genome with any Parallel Event"
  )

  relative_events_scores_ttest <- events_scores(c(
    #"is_relative_amplification_ttest_clonal_nomsai",
    "is_relative_gain_ttest_clonal_nomsai",
    "is_relative_anyloss_ttest_clonal_nomsai",
    #"is_relative_amplification_ttest_subclonal_nomsai", "is_relative_amplification_ttest_parallel",
    "is_relative_gain_ttest_subclonal_nomsai","is_relative_gain_ttest_parallel",
    "is_relative_anyloss_ttest_subclonal_nomsai", "is_relative_anyloss_ttest_parallel"
  ), events_df = consensus_events, total_genome_length = genome_length)
  names(relative_events_scores_ttest) <- c(
    "Relative Events (T-test) - Proportion of Genome with any Gain or Loss Event", #Amplification, 
    "Relative Events (T-test) - Proportion of Genome with any Clonal Gain or Clonal Loss Event", #Clonal Amplification, 
    "Relative Events (T-test) - Proportion of Genome with any Subclonal Gain or Subclonal Loss Event",#Subclonal Amplification, 
    "Relative Events (T-test) - Proportion of Event Segments with at least one Subclonal Event",
    "Relative Events (T-test) - Proportion of Genome with any Parallel Event"
  )

  absolute_events_scores <- events_scores(c(
    #"is_absolute_amplification_clonal_nomsai", 
    "is_absolute_gain_clonal_nomsai", 
    "is_absolute_anyloss_clonal_nomsai",
    #"is_absolute_amplification_subclonal_nomsai", "is_absolute_amplification_parallel", 
    "is_absolute_gain_subclonal_nomsai","is_absolute_gain_parallel",
    "is_absolute_anyloss_subclonal_nomsai","is_absolute_anyloss_parallel"
  ), events_df = consensus_events, total_genome_length = genome_length)
  names(absolute_events_scores) <- c(
    "Absolute Events - Proportion of Genome with any Gain or Loss Event", #Amplification, 
    "Absolute Events - Proportion of Genome with any Clonal Gain or Clonal Loss Event", #Clonal Amplification, 
    "Absolute Events - Proportion of Genome with any Subclonal Gain or Subclonal Loss Event", #Subclonal Amplification, 
    "Absolute Events - Proportion of Event Segments with at least one Subclonal Event",
    "Absolute Events - Proportion of Genome with any Parallel Event"
  )

  ### without MSAI but with LOH included
  ### for debugging only

  relative_events_scores_mean_nomsai <- events_scores(c(
    #"is_relative_amplification_mean_clonal", 
    "is_relative_gain_mean_clonal", 
    "is_relative_anyloss_mean_clonal",
    #"is_relative_amplification_mean_subclonal", 
    "is_relative_gain_mean_subclonal", 
    "is_relative_anyloss_mean_subclonal"
  ), events_df = consensus_events, total_genome_length = genome_length)
  names(relative_events_scores_mean_nomsai) <- c(
    "Relative Events (Mean) - Proportion of Genome with any Gain or Loss Event (No MSAI)", #Amplification, 
    "Relative Events (Mean) - Proportion of Genome with any Clonal Gain or Clonal Loss Event (No MSAI)", #Clonal Amplification, 
    "Relative Events (Mean) - Proportion of Genome with any Subclonal Gain or Subclonal Loss Event (No MSAI)", #Subclonal Amplification, 
    "Relative Events (Mean) - Proportion of Event Segments with at least one Subclonal Event (No MSAI)",
    "Relative Events (Mean) - Proportion of Genome with any Parallel Event (No MSAI)"
  )

  relative_events_scores_ttest_nomsai <- events_scores(c(
    #"is_relative_amplification_ttest_clonal", 
    "is_relative_gain_ttest_clonal", 
    "is_relative_anyloss_ttest_clonal",
    #"is_relative_amplification_ttest_subclonal",
    "is_relative_gain_ttest_subclonal",
    "is_relative_anyloss_ttest_subclonal"
  ), events_df = consensus_events, total_genome_length = genome_length)
  names(relative_events_scores_ttest_nomsai) <- c(
    "Relative Events (T-test) - Proportion of Genome with any Gain or Loss Event (No MSAI)", #Amplification, 
    "Relative Events (T-test) - Proportion of Genome with any Clonal Gain or Clonal Loss Event (No MSAI)", #Clonal Amplification, 
    "Relative Events (T-test) - Proportion of Genome with any Subclonal Gain or Subclonal Loss Event (No MSAI)", #Subclonal Amplification, 
    "Relative Events (T-test) - Proportion of Event Segments with at least one Subclonal Event (No MSAI)",
    "Relative Events (T-test) - Proportion of Genome with any Parallel Event (No MSAI)"
  )

  absolute_events_scores_nomsai <- events_scores(c(
    #"is_absolute_amplification_clonal", 
    "is_absolute_gain_clonal", 
    "is_absolute_anyloss_clonal",
    #"is_absolute_amplification_subclonal", 
    "is_absolute_gain_subclonal", 
    "is_absolute_anyloss_subclonal"
  ), events_df = consensus_events, total_genome_length = genome_length)
  names(absolute_events_scores_nomsai) <- c(
    "Absolute Events - Proportion of Genome with any Gain or Loss Event (No MSAI)", #Amplification, 
    "Absolute Events - Proportion of Genome with any Clonal Gain or Clonal Loss Event (No MSAI)", #Clonal Amplification, 
    "Absolute Events - Proportion of Genome with any Subclonal Gain or Subclonal Loss Event (No MSAI)", #Subclonal Amplification, 
    "Absolute Events - Proportion of Event Segments with at least one Subclonal Event (No MSAI)",
    "Absolute Events - Proportion of Genome with any Parallel Event (No MSAI)"
  )

  ### with MSAI but without LOH included
  ### for debugging only

  relative_events_scores_mean_noloh <- events_scores(c(
    #"is_relative_amplification_mean_clonal_nomsai", 
    "is_relative_gain_mean_clonal_nomsai", 
    "is_relative_loss_mean_clonal_nomsai",
    #"is_relative_amplification_mean_subclonal_nomsai", "is_relative_amplification_mean_parallel", 
    "is_relative_gain_mean_subclonal_nomsai","is_relative_gain_mean_parallel", 
    "is_relative_loss_mean_subclonal_nomsai", "is_relative_loss_mean_parallel"
  ), events_df = consensus_events, total_genome_length = genome_length)
  names(relative_events_scores_mean_noloh) <- c(
    "Relative Events (Mean) - Proportion of Genome with any Gain or Loss Event (No LOH)", #Amplification, 
    "Relative Events (Mean) - Proportion of Genome with any Clonal Gain or Clonal Loss Event (No LOH)",#Clonal Amplification, 
    "Relative Events (Mean) - Proportion of Genome with any Subclonal Gain or Subclonal Loss Event (No LOH)", #Subclonal Amplification, 
    "Relative Events (Mean) - Proportion of Event Segments with at least one Subclonal Event (No LOH)",
    "Relative Events (Mean) - Proportion of Genome with any Parallel Event (No LOH)"
  )

  relative_events_scores_ttest_noloh <- events_scores(c(
    #"is_relative_amplification_ttest_clonal_nomsai", 
    "is_relative_gain_ttest_clonal_nomsai", 
    "is_relative_loss_ttest_clonal_nomsai",
    #"is_relative_amplification_ttest_subclonal_nomsai", "is_relative_amplification_ttest_parallel", 
    "is_relative_gain_ttest_subclonal_nomsai","is_relative_gain_ttest_parallel",
    "is_relative_loss_ttest_subclonal_nomsai", "is_relative_loss_ttest_parallel"
  ), events_df = consensus_events, total_genome_length = genome_length)
  names(relative_events_scores_ttest_noloh) <- c(
    "Relative Events (T-test) - Proportion of Genome with any Gain or Loss Event (No LOH)", #Amplification, 
    "Relative Events (T-test) - Proportion of Genome with any Clonal Gain or Clonal Loss Event (No LOH)", #Clonal Amplification, 
    "Relative Events (T-test) - Proportion of Genome with any Subclonal Gain or Subclonal Loss Event (No LOH)", #Subclonal Amplification, 
    "Relative Events (T-test) - Proportion of Event Segments with at least one Subclonal Event (No LOH)",
    "Relative Events (T-test) - Proportion of Genome with any Parallel Event (No LOH)"
  )

  absolute_events_scores_noloh <- events_scores(c(
    #"is_absolute_amplification_clonal_nomsai", 
    "is_absolute_gain_clonal_nomsai", 
    "is_absolute_loss_clonal_nomsai",
    #"is_absolute_amplification_subclonal_nomsai", "is_absolute_amplification_parallel", 
    "is_absolute_gain_subclonal_nomsai","is_absolute_gain_parallel",
    "is_absolute_loss_subclonal_nomsai", "is_absolute_loss_parallel"
  ), events_df = consensus_events, total_genome_length = genome_length)
  names(absolute_events_scores_noloh) <- c(
    "Absolute Events - Proportion of Genome with any Gain or Loss Event (No LOH)", #Amplification, 
    "Absolute Events - Proportion of Genome with any Clonal Gain or Clonal Loss Event (No LOH)", #Clonal Amplification, 
    "Absolute Events - Proportion of Genome with any Subclonal Gain or Subclonal Loss Event (No LOH)", #Subclonal Amplification, 
    "Absolute Events - Proportion of Event Segments with at least one Subclonal Event (No LOH)",
    "Absolute Events - Proportion of Genome with any Parallel Event (No LOH)"
  )

  ### without MSAI or LOH included
  ### for debugging only

  relative_events_scores_mean_nomsainoloh <- events_scores(c(
    #"is_relative_amplification_mean_clonal", 
    "is_relative_gain_mean_clonal", 
    "is_relative_loss_mean_clonal",
    #"is_relative_amplification_mean_subclonal", 
    "is_relative_gain_mean_subclonal", 
    "is_relative_loss_mean_subclonal"
  ), events_df = consensus_events, total_genome_length = genome_length)
  names(relative_events_scores_mean_nomsainoloh) <- c(
    "Relative Events (Mean) - Proportion of Genome with any Gain or Loss Event (No MSAI or LOH)", #Amplification, 
    "Relative Events (Mean) - Proportion of Genome with any Clonal Gain or Clonal Loss Event (No MSAI or LOH)", #Clonal Amplification, 
    "Relative Events (Mean) - Proportion of Genome with any Subclonal Gain or Subclonal Loss Event (No MSAI or LOH)", #Subclonal Amplification, 
    "Relative Events (Mean) - Proportion of Event Segments with at least one Subclonal Event (No MSAI or LOH)",
    "Relative Events (Mean) - Proportion of Genome with any Parallel Event (No MSAI or LOH)"
  )

  relative_events_scores_ttest_nomsainoloh <- events_scores(c(
    #"is_relative_amplification_ttest_clonal", 
    "is_relative_gain_ttest_clonal", 
    "is_relative_loss_ttest_clonal",
    #"is_relative_amplification_ttest_subclonal", 
    "is_relative_gain_ttest_subclonal", 
    "is_relative_loss_ttest_subclonal"
  ), events_df = consensus_events, total_genome_length = genome_length)
  names(relative_events_scores_ttest_nomsainoloh) <- c(
    "Relative Events (T-test) - Proportion of Genome with any Gain or Loss Event (No MSAI or LOH)", #Amplification, 
    "Relative Events (T-test) - Proportion of Genome with any Clonal Gain or Clonal Loss Event (No MSAI or LOH)", #Clonal Amplification, 
    "Relative Events (T-test) - Proportion of Genome with any Subclonal Gain or Subclonal Loss Event (No MSAI or LOH)", #Subclonal Amplification, 
    "Relative Events (T-test) - Proportion of Event Segments with at least one Subclonal Event (No MSAI or LOH)",
    "Relative Events (T-test) - Proportion of Genome with any Parallel Event (No MSAI or LOH)"
  )

  absolute_events_scores_nomsainoloh <- events_scores(c(
    #"is_absolute_amplification_clonal", 
    "is_absolute_gain_clonal", 
    "is_absolute_loss_clonal",
    #"is_absolute_amplification_subclonal", 
    "is_absolute_gain_subclonal", 
    "is_absolute_loss_subclonal"
  ), events_df = consensus_events, total_genome_length = genome_length)
  names(absolute_events_scores_nomsainoloh) <- c(
    "Absolute Events - Proportion of Genome with any Gain or Loss Event (No MSAI or LOH)", #Amplification, 
    "Absolute Events - Proportion of Genome with any Clonal Gain or Clonal Loss Event (No MSAI or LOH)", #Clonal Amplification, 
    "Absolute Events - Proportion of Genome with any Subclonal Gain or Subclonal Loss Event (No MSAI or LOH)", #Subclonal Amplification, 
    "Absolute Events - Proportion of Event Segments with at least one Subclonal Event (No MSAI or LOH)",
    "Absolute Events - Proportion of Genome with any Parallel Event (No MSAI or LOH)"
  )

  ##################

  # creating a scores vector containing these patient-level genome proportion scores
  scores <- c(
    relative_events_scores_mean, relative_events_scores_ttest, absolute_events_scores, relative_events_scores_mean_noloh, relative_events_scores_ttest_noloh, absolute_events_scores_noloh,
    relative_events_scores_mean_nomsai, relative_events_scores_ttest_nomsai, absolute_events_scores_nomsai, relative_events_scores_mean_nomsainoloh, relative_events_scores_ttest_nomsainoloh, absolute_events_scores_nomsainoloh
  )
  list(genomeproportions, scores)
}

# function to determine proportion of genome affected by certain events
proportion_genome <- function(x, events_df, total_genome_length) {
  indices <- which(x == TRUE)
  event_genome_length <- sum(events_df$width[indices])
  proportion_genome_length <- event_genome_length / total_genome_length
  proportion_genome_length
}

# function to only retain rows in which at least one value is TRUE (e.g. at least one copy number event in selected columns is called)
keep <- function(selectevents, totaleventsdf) {
  apply(totaleventsdf[selectevents], 1, function(x) any(x))
}

# function to return patient-level proportion of genome scores for selected events
events_scores <- function(events, events_df, total_genome_length) {

  # calculating proportion of genome subject to any (of amplification, gain, loss or LOH) events
  columns_of_interest <- events_df[c("width", events)]
  events_to_sum <- keep(events, columns_of_interest)
  events_genomeprop <- (sum(columns_of_interest[events_to_sum, ]$width)) / total_genome_length

  # calculating proportion of genome subject to clonal events
  events_clonal_to_sum <- keep(c(grep("_clonal", events, value = TRUE)), columns_of_interest)
  events_clonal_genomeprop <- (sum(columns_of_interest[events_clonal_to_sum, ]$width)) / total_genome_length
  
  # calculating proportion of genome subject to subclonal events
  # EC: Note this includes MSAI events in otherwise clonal segments
  events_subclonal_to_sum <- keep(c(grep("subclonal", events, value = TRUE), grep("parallel", events, value = TRUE)), columns_of_interest)
  events_subclonal_genomeprop <- (sum(columns_of_interest[events_subclonal_to_sum, ]$width)) / total_genome_length

  # calculating proportion of events which are subclonal
  subclonal_events_proportion <- (nrow(columns_of_interest[events_subclonal_to_sum, ])) / (nrow(columns_of_interest[events_to_sum, ]))

  # calculating proportion of genome subject to parallel events
  if(any(grepl("parallel", events)==TRUE)) {
    events_parallel_to_sum <- keep(c(grep("parallel", events, value = TRUE)), columns_of_interest)
    parallel_events_genomeprop <- (sum(columns_of_interest[events_parallel_to_sum, ]$width)) / total_genome_length
  } else {parallel_events_genomeprop <- NA}
    
  list(events_genomeprop, events_clonal_genomeprop, events_subclonal_genomeprop, subclonal_events_proportion, parallel_events_genomeprop)
}
