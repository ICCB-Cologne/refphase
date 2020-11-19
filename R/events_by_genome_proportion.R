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
  
  genomeproportions <- lapply(consensus_events[events],proportion_genome)
  
  # function to only retain rows in which at least one value is TRUE (e.g. at least one copy number event in selected columns is called)
  keep <- function(selectevents,totaleventsdf) {apply(totaleventsdf[selectevents], 1, function(x) length(unique(x[!is.na(x)])) != 1)}
  
  #TODO: Can streamline this further by applying to two vectors in mapping function; EC 20201119
  # calculating pre-MSAI proportion of genome subject to any events
  premsai_events <- consensus_events[c("width",events_premsai)] 
  premsai_events_to_sum <- keep(events_premsai,premsai_events)
  premsai_events_genomeprop <- (sum(premsai_events[premsai_events_to_sum,]$width)) / genome_length
  
  # calculating pre-MSAI proportion of genome subject to subclonal events
  premsai_events_subclonal_to_sum <- keep((paste0(events_vector,"subclonal")),premsai_events)
  premsai_events_subclonal_genomeprop <- (sum(premsai_events[premsai_events_subclonal_to_sum,]$width)) / genome_length 
  
  # calculating pre-MSAI proportion of events which are subclonal 
  premsai_subclonal_events_proportion <- (nrow(premsai_events[premsai_events_subclonal_to_sum,]))/(nrow(premsai_events[premsai_events_to_sum,]))

  # calculating post-MSAI proportion of genome subject to any events
  postmsai_events <- consensus_events[c("width",events_postmsai)] 
  postmsai_events_to_sum <- keep(events_postmsai,postmsai_events)
  postmsai_events_genomeprop <- (sum(postmsai_events[postmsai_events_to_sum,]$width)) / genome_length
  
  # calculating post-MSAI proportion of genome subject to subclonal events
  postmsai_events_subclonal_to_sum <- keep((paste0(events_vector,"subclonal")),postmsai_events)
  postmsai_events_subclonal_genomeprop <- (sum(postmsai_events[postmsai_events_subclonal_to_sum,]$width)) / genome_length 
  
  # calculating post-MSAI proportion of events which are subclonal 
  postmsai_subclonal_events_proportion <- (nrow(postmsai_events[postmsai_events_subclonal_to_sum,]))/(nrow(postmsai_events[postmsai_events_to_sum,]))
  
  # creating a scores vector containing these patient-level genome proportion scores
  scores <- c(premsai_events_genomeprop,premsai_events_subclonal_genomeprop,premsai_subclonal_events_proportion,postmsai_events_genomeprop,postmsai_events_subclonal_genomeprop,postmsai_subclonal_events_proportion)
  names(scores) <- c("Proportion of genome with events - Unamended","Proportion of genome with subclonal events - Unamended", "Proportion of events that are subclonal - Unamended", "Proportion of genome with events - accounting for MSAI","Proportion of genome with subclonal events - accounting for MSAI", "Proportion of events that are subclonal - accounting for MSAI")
  
  list(genomeproportions,scores)
}

# function to determine proportion of genome affected by certain events
proportion_genome <- function(x) { 
  indices <- which(x == TRUE)
  event_genome_length <- sum(consensus_events$width[indices])
  proportion_genome_length <- event_genome_length / genome_length
  proportion_genome_length
}
