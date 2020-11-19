#' Calculating the proportion of the genome affected by copy number events
#' @param consensus_events A dataframe with patient-level consensus events per segment
events_by_genome_proportion <- function(consensus_events) { 

  genome_length <- sum(consensus_events$width)
  
  events_vector <- c("is_relative_amplification_mean","is_absolute_amplification_mean","is_relative_gain_mean","is_absolute_gain_mean","is_relative_loss_mean","is_absolute_loss_mean",
                     "is_relative_amplification_ttest","is_absolute_amplification_ttest","is_relative_gain_ttest","is_absolute_gain_ttest","is_relative_loss_ttest","is_absolute_loss_ttest",
                     "is_ai","is_LOH","is_homozygous_deletion")
  
  events_vector_msai <- c("is_relative_amplification_mean","is_absolute_amplification_mean","is_relative_gain_mean","is_absolute_gain_mean","is_relative_loss_mean","is_absolute_loss_mean",
                          "is_relative_amplification_ttest","is_absolute_amplification_ttest","is_relative_gain_ttest","is_absolute_gain_ttest","is_relative_loss_ttest","is_absolute_loss_ttest",
                          "is_ai","is_LOH")
  
  events_premsai <- c(paste0(events_vector,"_clonal"),paste0(events_vector,"subclonal"))
  events_postmsai <- c(paste0(events_vector_msai,"_clonal"),paste0(events_vector_msai,"_subclonal"))
  events <- c(events_premsai,events_postmsai)
  
  genomeproportions <- lapply(consensus_events[events],proportion_genome)
  
  # function to only retain rows in which at least one value is TRUE (e.g. at least one copy number event in selected columns is called)
  keep <- function(selectevents,totaleventsdf) {apply(totaleventsdf[selectevents], 1, function(x) length(unique(x[!is.na(x)])) != 1)}
  
  # TODO: efficiently expand these options to all groupings (t-test, absolute, etc.)
  list(premsai_relative_events_mean_genomeprop,premsai_relative_events_mean_subclonal_genomeprop,premsai_relative_events_mean_subclonal_events_proportion) <- 
    events_scores(c("is_relative_amplification_mean_clonal","is_relative_amplification_mean_subclonal","is_relative_gain_mean_clonal","is_relative_gain_mean_subclonal","is_relative_loss_mean_clonal","is_relative_loss_mean_subclonal"))
  
  list(postmsai_relative_events_mean_genomeprop,postmsai_relative_events_mean_subclonal_genomeprop,postmsai_relative_events_mean_subclonal_events_proportion) <- 
    events_scores(c("is_relative_amplification_mean_clonal_msai","is_relative_amplification_mean_subclonal_msai","is_relative_gain_mean_clonal_msai","is_relative_gain_mean_subclonal_msai","is_relative_loss_mean_clonal_msai","is_relative_loss_mean_subclonal_msai"))
  
  # creating a scores vector containing these patient-level genome proportion scores
  scores <- c(premsai_events_genomeprop,premsai_events_subclonal_genomeprop,premsai_subclonal_events_proportion,postmsai_events_genomeprop,postmsai_events_subclonal_genomeprop,postmsai_subclonal_events_proportion)
  names(scores) <- c("Proportion of genome with events - unamended","Proportion of genome with subclonal events - unamended", "Proportion of events that are subclonal - unamended", "Proportion of genome with events - accounting for MSAI","Proportion of genome with subclonal events - accounting for MSAI", "Proportion of events that are subclonal - accounting for MSAI")
  
  list(genomeproportions,scores)
}

# function to determine proportion of genome affected by certain events
proportion_genome <- function(x) { 
  indices <- which(x == TRUE)
  event_genome_length <- sum(consensus_events$width[indices])
  proportion_genome_length <- event_genome_length / genome_length
  proportion_genome_length
}

# function to return patient-level proportion of genome scores for selected events
events_scores <- function(events) {
  
  # calculating proportion of genome subject to any (of amplification, gain, loss or LOH) events
  columns_of_interest <- consensus_events[c("width",events)] 
  events_to_sum <- keep(events,columns_of_interest)
  events_genomeprop <- (sum(columns_of_interest[events_to_sum,]$width)) / genome_length
  
  # calculating proportion of genome subject to subclonal events
  events_subclonal_to_sum <- keep((Filter(function(x) any(c("subclonal") %in% x), events)),columns_of_interest)
  events_subclonal_genomeprop <- (sum(events[events_subclonal_to_sum,]$width)) / genome_length 
  
  # calculating proportion of events which are subclonal 
  subclonal_events_proportion <- (nrow(events[events_subclonal_to_sum,]))/(nrow(events[events_to_sum,]))
  
  list(events_genomeprop,events_subclonal_genomeprop,subclonal_events_proportion)
  
}
