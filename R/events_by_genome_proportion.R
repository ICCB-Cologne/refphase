## Calculating proportion genome affected by certain events

events_by_genome_proportion <- function(patient_summary) { #patient_summary is a dataframe with events summary per segment 

  # function to determine proportion of genome affected by certain events
  proportion_genome <- function(x) { # need to add y
    total_genomelength <- sum(patient_summary$width)
    indices <- which(x == TRUE)
    event_genomelength <- sum(patient_summary$width[indices])
    proportion_genomelength <- event_genomelength / total_genomelength
    proportion_genomelength
    }

  genomeproportions <- lapply(patient_summary[c("clonalamplificationmean","subclonalamplificationmean","clonalgainmean","subclonalgainmean","clonallossmean","subclonallossmean","clonalai","subclonalai","clonalhomodel","subclonalhomodel","msai","clonalamplificationmsai","subclonalamplificationmsai","clonalgainmsai","subclonalgainmsai","clonallossmsai","subclonallossmsai","clonalaimsai","subclonalaimsai","clonalLOH","subclonalLOH","clonalLOHmsai","subclonalLOHmsai","clonalhomodelmsai","subclonalhomodelmsai")],proportion_genome)

  genomeproportions
  
}
