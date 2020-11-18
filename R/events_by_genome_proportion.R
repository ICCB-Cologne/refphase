## Calculating proportion genome affected by certain events

events_by_genome_proportion <- function(patient_summary) { #patient_summary is a dataframe with events summary per segment 

  total_genomelength <- sum(patient_summary$width)
  
  # function to determine proportion of genome affected by certain events
  proportion_genome <- function(x) { 
    indices <- which(x == TRUE)
    event_genomelength <- sum(patient_summary$width[indices])
    proportion_genomelength <- event_genomelength / total_genomelength
    proportion_genomelength
    }

  events_of_interest <- c("clonalamplificationmean","subclonalamplificationmean","clonalgainmean","subclonalgainmean","clonallossmean","subclonallossmean","clonalai","subclonalai","clonalhomodel","subclonalhomodel","msai","clonalamplificationmsai","subclonalamplificationmsai","clonalgainmsai","subclonalgainmsai","clonallossmsai","subclonallossmsai","clonalaimsai","subclonalaimsai","clonalLOH","subclonalLOH","clonalLOHmsai","subclonalLOHmsai","clonalhomodelmsai","subclonalhomodelmsai")
    
  genomeproportions <- lapply(patient_summary[events_of_interest],proportion_genome)

  # calculating proportion of genome subject to any events
  # EC to simplify
  
  raw_events.df <- patient_summary[c("width",events_of_interest[1:6])] # retaining columns pre-MSAI
  keep <- apply(raw_events.df[2:7], 1, function(x) length(unique(x[!is.na(x)])) != 1)
  raw_events.affectedportion.df <- raw_events.df[keep, ]
  raw_events.genomeeventprop <- (sum(raw_events.affectedportion.df$width)) / total_genomelength
  keep.subclonal <- apply(raw_events.df[c(3,5,7)], 1, function(x) length(x[x==TRUE]) != 0)
  raw_events.subclonal.df <- raw_events.df[keep.subclonal, ]
  raw_events.nosubclonal.df <- raw_events.df[!keep.subclonal,]
  raw_events.genomesubclonaleventprop <- (sum(raw_events.subclonal.df$width)) / total_genomelength
  raw_events.prop.subclonal.events <- (nrow(raw_events.subclonal.df))/(nrow(raw_events.affectedportion.df))
  
  msai_events.df <- patient_summary[c("width",events_of_interest[12:17])] # retaining columns post-MSAI
  keep <- apply(msai_events.df[2:7], 1, function(x) length(unique(x[!is.na(x)])) != 1)
  msai_events.affectedportion.df <- msai_events.df[keep, ]
  msai_events.genomeeventprop <- (sum(msai_events.affectedportion.df$width)) / total_genomelength
  keep.subclonal <- apply(msai_events.df[c(3,5,7)], 1, function(x) length(x[x==TRUE]) != 0)
  msai_events.subclonal.df <- msai_events.df[keep.subclonal, ]
  msai_events.nosubclonal.df <- msai_events.df[!keep.subclonal,]
  msai_events.genomesubclonaleventprop <- (sum(msai_events.subclonal.df$width)) / total_genomelength
  msai_events.prop.subclonal.events <- (nrow(msai_events.subclonal.df))/(nrow(msai_events.affectedportion.df))
  
  scores <- c(raw_events.genomeeventprop,raw_events.genomesubclonaleventprop,raw_events.prop.subclonal.events,msai_events.genomeeventprop,msai_events.genomesubclonaleventprop,msai_events.prop.subclonal.events)
  names(scores) <- c("Proportion of genome with events - Raw","Proportion of genome with subclonal events - Raw", "Proportion of events that are subclonal - Raw", "Proportion of genome with events - MSAI","Proportion of genome with subclonal events - MSAI", "Proportion of events that are subclonal - MSAI")
  
  list(genomeproportions,scores)
}
