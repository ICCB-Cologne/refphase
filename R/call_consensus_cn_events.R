#' Deriving patient-level summaries from cn_event_calls and segmentation output
#' @param cn_event_calls Dataframe with copy number event calling per region
#' @param segs copy number segmentation
#' @param snps phased snps
#' #EC to write a simpler function to call on here to avoid repetition 20/10/2020
## 
call_consensus_cn_events <- function(cn_event_calls,segs) {

  #library(plyr) #EC check environment
  # columns to drop
  drops <- c("purity","ploidy","meanlogR","amplification_logRthreshold","gain_logRthreshold","loss_logRthreshold")
  # resulting dataframe with dropped columns removed
  cn_events_reduced <- cn_event_calls[,!(names(cn_event_calls) %in% drops)]
  # initialising a dataframe with consensus information on each segment
  segments_onecopy <- cn_events_reduced[!duplicated(cn_events_reduced[c("seqnames","start","end")]),c("seqnames","start","end","width")]

  regionnumber <- length(segs) # gives denominator for fraction
  
  ### Mean amplifications called against purity-ploidy derived thresholds
  meanamplificationcalls <- cn_events_reduced[,c("amplification_called_mean","seqnames","start","end","width","sample_id")]
  meanamplificationfrequencytable <- ddply(meanamplificationcalls, .(meanamplificationcalls$amplification_called_mean, meanamplificationcalls$seqnames, meanamplificationcalls$start), nrow)
 
  segments_onecopy$clonalamplificationmean <- FALSE
  segments_onecopy$subclonalamplificationmean <- FALSE
  segments_onecopy$subclonalamplificationextent <- NA
  
  for (i in 1:nrow(meanamplificationfrequencytable)) {
    if ((meanamplificationfrequencytable$`meanamplificationcalls$amplification_called_mean`[i] == TRUE) & (meanamplificationfrequencytable$V1[i] == regionnumber)) {
      segments_onecopy[which((segments_onecopy$seqnames == meanamplificationfrequencytable$`meanamplificationcalls$seqnames`[i]) & (segments_onecopy$start == meanamplificationfrequencytable$`meanamplificationcalls$start`[i])),]$clonalamplificationmean <- TRUE
    } else if ((meanamplificationfrequencytable$`meanamplificationcalls$amplification_called_mean`[i] == TRUE) & (meanamplificationfrequencytable$V1[i] != regionnumber)) {
      segments_onecopy[which((segments_onecopy$seqnames == meanamplificationfrequencytable$`meanamplificationcalls$seqnames`[i]) & (segments_onecopy$start == meanamplificationfrequencytable$`meanamplificationcalls$start`[i])),]$subclonalamplificationmean <- TRUE
      segments_onecopy[which((segments_onecopy$seqnames == meanamplificationfrequencytable$`meanamplificationcalls$seqnames`[i]) & (segments_onecopy$start == meanamplificationfrequencytable$`meanamplificationcalls$start`[i])),]$subclonalamplificationextent <- ((meanamplificationfrequencytable$V1[i])/regionnumber)
    }
  }
        
### T-test amplifications

#ttestamplificationcalls <- cn_events_reduced[!duplicated(cn_events_reduced[c("amplification_called_ttest","seqnames","start","end")]),c("amplification_called_ttest","seqnames","start","end","sample_id")]
#orderedttestamplificationcalls <- ttestamplificationcalls[order(ttestamplificationcalls$seqnames,ttestamplificationcalls$start),]
#ttestamplificationfrequencytable <- ddply(orderedttestamplificationcalls, .(orderedttestamplificationcalls$seqnames, orderedttestamplificationcalls$start), nrow)
#clonalttestamplificationfrequencytable <- ttestamplificationfrequencytable[ttestamplificationfrequencytable$V1 == 1,]
#subclonalttestamplificationfrequencytable <- ttestamplificationfrequencytable[ttestamplificationfrequencytable$V1 !=1,]

#segments_onecopy$clonalamplificationttest <- FALSE
#segments_onecopy$subclonalamplificationttest <- FALSE

#for (i in 1:nrow(orderedttestamplificationcalls)) {
#  for (j in 1:nrow(clonalttestamplificationfrequencytable)) {
#    if ((orderedttestamplificationcalls$seqnames[i] == clonalttestamplificationfrequencytable$`orderedttestamplificationcalls$seqnames`[j]) & (orderedttestamplificationcalls$start[i] == clonalttestamplificationfrequencytable$`orderedttestamplificationcalls$start`[j]) & (orderedttestamplificationcalls$amplification_called_ttest[i] == TRUE)) {
#      segments_onecopy[which((segments_onecopy$seqnames == orderedttestamplificationcalls$seqnames[i]) & (segments_onecopy$start == orderedttestamplificationcalls$start[i])),]$clonalamplificationttest <- TRUE
#    } 
#  }
#  for (j in 1:nrow(subclonalttestamplificationfrequencytable)) {
#    if ((orderedttestamplificationcalls$seqnames[i] == subclonalttestamplificationfrequencytable$`orderedttestamplificationcalls$seqnames`[j]) & (orderedttestamplificationcalls$start[i] == subclonalttestamplificationfrequencytable$`orderedttestamplificationcalls$start`[j])) {
#      segments_onecopy[which((segments_onecopy$seqnames == orderedttestamplificationcalls$seqnames[i]) & (segments_onecopy$start == orderedttestamplificationcalls$start[i])),]$subclonalamplificationttest <- TRUE
#    } 
#  } 
#}

  ### Mean gains called against purity-ploidy derived thresholds
  
  meangaincalls <- cn_events_reduced[,c("gain_called_mean","seqnames","start","end","width","sample_id")]
  meangainfrequencytable <- ddply(meangaincalls, .(meangaincalls$gain_called_mean, meangaincalls$seqnames, meangaincalls$start), nrow)
  
  segments_onecopy$clonalgainmean <- FALSE
  segments_onecopy$subclonalgainmean <- FALSE
  segments_onecopy$subclonalgainextent <- NA
  
  for (i in 1:nrow(meangainfrequencytable)) {
    if ((meangainfrequencytable$`meangaincalls$gain_called_mean`[i] == TRUE) & (meangainfrequencytable$V1[i] == regionnumber)) {
      segments_onecopy[which((segments_onecopy$seqnames == meangainfrequencytable$`meangaincalls$seqnames`[i]) & (segments_onecopy$start == meangainfrequencytable$`meangaincalls$start`[i])),]$clonalgainmean <- TRUE
    } else if ((meangainfrequencytable$`meangaincalls$gain_called_mean`[i] == TRUE) & (meangainfrequencytable$V1[i] != regionnumber)) {
      segments_onecopy[which((segments_onecopy$seqnames == meangainfrequencytable$`meangaincalls$seqnames`[i]) & (segments_onecopy$start == meangainfrequencytable$`meangaincalls$start`[i])),]$subclonalgainmean <- TRUE
      segments_onecopy[which((segments_onecopy$seqnames == meangainfrequencytable$`meangaincalls$seqnames`[i]) & (segments_onecopy$start == meangainfrequencytable$`meangaincalls$start`[i])),]$subclonalgainextent <- ((meangainfrequencytable$V1[i])/regionnumber)
    }
  }

### T-test gains

#ttestgaincalls <- cn_events_reduced[!duplicated(cn_events_reduced[c("gain_called_ttest","seqnames","start","end")]),c("gain_called_ttest","seqnames","start","end","sample_id")]
#orderedttestgaincalls <- ttestgaincalls[order(ttestgaincalls$seqnames,ttestgaincalls$start),]
#ttestgainfrequencytable <- ddply(orderedttestgaincalls, .(orderedttestgaincalls$seqnames, orderedttestgaincalls$start), nrow)
#clonalttestgainfrequencytable <- ttestgainfrequencytable[ttestgainfrequencytable$V1 == 1,]
#subclonalttestgainfrequencytable <- ttestgainfrequencytable[ttestgainfrequencytable$V1 !=1,]

#segments_onecopy$clonalgainttest <- FALSE
#segments_onecopy$subclonalgainttest <- FALSE

#for (i in 1:nrow(orderedttestgaincalls)) {
#  for (j in 1:nrow(clonalttestgainfrequencytable)) {
#    if ((orderedttestgaincalls$seqnames[i] == clonalttestgainfrequencytable$`orderedttestgaincalls$seqnames`[j]) & (orderedttestgaincalls$start[i] == clonalttestgainfrequencytable$`orderedttestgaincalls$start`[j]) & (orderedttestgaincalls$gain_called_ttest[i] == TRUE)) {
#      segments_onecopy[which((segments_onecopy$seqnames == orderedttestgaincalls$seqnames[i]) & (segments_onecopy$start == orderedttestgaincalls$start[i])),]$clonalgainttest <- TRUE
#    } 
#  }
#  for (j in 1:nrow(subclonalttestgainfrequencytable)) {
#    if ((orderedttestgaincalls$seqnames[i] == subclonalttestgainfrequencytable$`orderedttestgaincalls$seqnames`[j]) & (orderedttestgaincalls$start[i] == subclonalttestgainfrequencytable$`orderedttestgaincalls$start`[j])) {
#      segments_onecopy[which((segments_onecopy$seqnames == orderedttestgaincalls$seqnames[i]) & (segments_onecopy$start == orderedttestgaincalls$start[i])),]$subclonalgainttest <- TRUE
#    } 
#  } 
#}

  ### Mean losses called against purity-ploidy derived thresholds

  meanlosscalls <- cn_events_reduced[,c("loss_called_mean","seqnames","start","end","width","sample_id")]
  meanlossfrequencytable <- ddply(meanlosscalls, .(meanlosscalls$loss_called_mean, meanlosscalls$seqnames, meanlosscalls$start), nrow)
  
  segments_onecopy$clonallossmean <- FALSE
  segments_onecopy$subclonallossmean <- FALSE
  segments_onecopy$subclonallossextent <- NA
  
  for (i in 1:nrow(meanlossfrequencytable)) {
    if ((meanlossfrequencytable$`meanlosscalls$loss_called_mean`[i] == TRUE) & (meanlossfrequencytable$V1[i] == regionnumber)) {
      segments_onecopy[which((segments_onecopy$seqnames == meanlossfrequencytable$`meanlosscalls$seqnames`[i]) & (segments_onecopy$start == meanlossfrequencytable$`meanlosscalls$start`[i])),]$clonallossmean <- TRUE
    } else if ((meanlossfrequencytable$`meanlosscalls$loss_called_mean`[i] == TRUE) & (meanlossfrequencytable$V1[i] != regionnumber)) {
      segments_onecopy[which((segments_onecopy$seqnames == meanlossfrequencytable$`meanlosscalls$seqnames`[i]) & (segments_onecopy$start == meanlossfrequencytable$`meanlosscalls$start`[i])),]$subclonallossmean <- TRUE
      segments_onecopy[which((segments_onecopy$seqnames == meanlossfrequencytable$`meanlosscalls$seqnames`[i]) & (segments_onecopy$start == meanlossfrequencytable$`meanlosscalls$start`[i])),]$subclonallossextent <- ((meanlossfrequencytable$V1[i])/regionnumber)
    }
  }

### Ttest loss

#ttestlosscalls <- cn_events_reduced[!duplicated(cn_events_reduced[c("loss_called_ttest","seqnames","start","end")]),c("loss_called_ttest","seqnames","start","end","sample_id")]
#orderedttestlosscalls <- ttestlosscalls[order(ttestlosscalls$seqnames,ttestlosscalls$start),]
#ttestlossfrequencytable <- ddply(orderedttestlosscalls, .(orderedttestlosscalls$seqnames, orderedttestlosscalls$start), nrow)
#clonalttestlossfrequencytable <- ttestlossfrequencytable[ttestlossfrequencytable$V1 == 1,]
#subclonalttestlossfrequencytable <- ttestlossfrequencytable[ttestlossfrequencytable$V1 !=1,]

#segments_onecopy$clonallossttest <- FALSE
#segments_onecopy$subclonallossttest <- FALSE

#for (i in 1:nrow(orderedttestlosscalls)) {
#  for (j in 1:nrow(clonalttestlossfrequencytable)) {
#    if ((orderedttestlosscalls$seqnames[i] == clonalttestlossfrequencytable$`orderedttestlosscalls$seqnames`[j]) & (orderedttestlosscalls$start[i] == clonalttestlossfrequencytable$`orderedttestlosscalls$start`[j]) & (orderedttestlosscalls$loss_called_ttest[i] == TRUE)) {
#      segments_onecopy[which((segments_onecopy$seqnames == orderedttestlosscalls$seqnames[i]) & (segments_onecopy$start == orderedttestlosscalls$start[i])),]$clonallossttest <- TRUE
#    } 
#  }
#  for (j in 1:nrow(subclonalttestlossfrequencytable)) {
#    if ((orderedttestlosscalls$seqnames[i] == subclonalttestlossfrequencytable$`orderedttestlosscalls$seqnames`[j]) & (orderedttestlosscalls$start[i] == subclonalttestlossfrequencytable$`orderedttestlosscalls$start`[j])) {
#      segments_onecopy[which((segments_onecopy$seqnames == orderedttestlosscalls$seqnames[i]) & (segments_onecopy$start == orderedttestlosscalls$start[i])),]$subclonallossttest <- TRUE
#    } 
#  } 
#}

  ### converting the segment level information from a GenomicRanges object to a dataframe 
  segments.df <- as.data.frame(segs)
  drops.seg <- c("group","width","strand","cn_a","cn_b","diptest_pvalue","ai_pvalue","effect_size","is_reference")
  # resulting dataframe with dropped columns removed
  segments.df.reduced <- segments.df[,!(names(segments.df) %in% drops.seg)]

  ### Defining AI events on a patient level

  aifrequencytable <- ddply(segments.df.reduced, .(segments.df.reduced$is_ai, segments.df.reduced$seqnames, segments.df.reduced$start), nrow)
  
  segments_onecopy$clonalai <- FALSE
  segments_onecopy$subclonalai <- FALSE
  segments_onecopy$subclonalaiextent <- NA
  
  for (i in 1:nrow(aifrequencytable)) { # check where AI is defined as NA
    if ((aifrequencytable$`segments.df.reduced$is_ai`[i] == TRUE) & (aifrequencytable$V1[i] == regionnumber)& (!is.na(aifrequencytable$`segments.df.reduced$is_ai`[i]))) {
      segments_onecopy[which((segments_onecopy$seqnames == aifrequencytable$`segments.df.reduced$seqnames`[i]) & (segments_onecopy$start == aifrequencytable$`segments.df.reduced$start`[i])),]$clonalai <- TRUE
    } else if ((aifrequencytable$`segments.df.reduced$is_ai`[i] == TRUE) & (aifrequencytable$V1[i] != regionnumber)& (!is.na(aifrequencytable$`segments.df.reduced$is_ai`[i]))) {
      segments_onecopy[which((segments_onecopy$seqnames == aifrequencytable$`segments.df.reduced$seqnames`[i]) & (segments_onecopy$start == aifrequencytable$`segments.df.reduced$start`[i])),]$subclonalai <- TRUE
      segments_onecopy[which((segments_onecopy$seqnames == aifrequencytable$`segments.df.reduced$seqnames`[i]) & (segments_onecopy$start == aifrequencytable$`segments.df.reduced$start`[i])),]$subclonalaiextent <- ((aifrequencytable$V1[i])/regionnumber)
    }
  }
  
  ### Defining LOH events on a patient level
  
  LOHcalls <- cn_events_reduced[,c("LOH_called","seqnames","start","end","width","sample_id")]
  LOHfrequencytable <- ddply(LOHcalls, .(LOHcalls$LOH_called, LOHcalls$seqnames, LOHcalls$start), nrow)
  
  segments_onecopy$clonalLOH <- FALSE
  segments_onecopy$subclonalLOH <- FALSE
  segments_onecopy$subclonalLOHextent <- NA
  
  for (i in 1:nrow(LOHfrequencytable)) {
    if ((LOHfrequencytable$`LOHcalls$LOH_called`[i] == TRUE) & (LOHfrequencytable$V1[i] == regionnumber)) {
      segments_onecopy[which((segments_onecopy$seqnames == LOHfrequencytable$`LOHcalls$seqnames`[i]) & (segments_onecopy$start == LOHfrequencytable$`LOHcalls$start`[i])),]$clonalLOH <- TRUE
    } else if ((LOHfrequencytable$`LOHcalls$LOH_called`[i] == TRUE) & (LOHfrequencytable$V1[i] != regionnumber)) {
      segments_onecopy[which((segments_onecopy$seqnames == LOHfrequencytable$`LOHcalls$seqnames`[i]) & (segments_onecopy$start == LOHfrequencytable$`LOHcalls$start`[i])),]$subclonalLOH <- TRUE
      segments_onecopy[which((segments_onecopy$seqnames == LOHfrequencytable$`LOHcalls$seqnames`[i]) & (segments_onecopy$start == LOHfrequencytable$`LOHcalls$start`[i])),]$subclonalLOHextent <- ((LOHfrequencytable$V1[i])/regionnumber)
    }
  }
  
  ### Defining homodel events on a patient level
  
  homodelcalls <- cn_events_reduced[,c("homodel_called","seqnames","start","end","width","sample_id")]
  homodelfrequencytable <- ddply(homodelcalls, .(homodelcalls$homodel_called, homodelcalls$seqnames, homodelcalls$start), nrow)
  
  segments_onecopy$clonalhomodel <- FALSE
  segments_onecopy$subclonalhomodel <- FALSE
  segments_onecopy$subclonalhomodelextent <- NA
  
  for (i in 1:nrow(homodelfrequencytable)) {
    if ((homodelfrequencytable$`homodelcalls$homodel_called`[i] == TRUE) & (homodelfrequencytable$V1[i] == regionnumber)) {
      segments_onecopy[which((segments_onecopy$seqnames == homodelfrequencytable$`homodelcalls$seqnames`[i]) & (segments_onecopy$start == homodelfrequencytable$`homodelcalls$start`[i])),]$clonalhomodel <- TRUE
    } else if ((homodelfrequencytable$`homodelcalls$homodel_called`[i] == TRUE) & (homodelfrequencytable$V1[i] != regionnumber)) {
      segments_onecopy[which((segments_onecopy$seqnames == homodelfrequencytable$`homodelcalls$seqnames`[i]) & (segments_onecopy$start == homodelfrequencytable$`homodelcalls$start`[i])),]$subclonalhomodel <- TRUE
      segments_onecopy[which((segments_onecopy$seqnames == homodelfrequencytable$`homodelcalls$seqnames`[i]) & (segments_onecopy$start == homodelfrequencytable$`homodelcalls$start`[i])),]$subclonalhomodelextent <- ((homodelfrequencytable$V1[i])/regionnumber)
    }
  }

  ### Defining MSAI events on a patient level

  msaicalls <- segments.df.reduced[!duplicated(segments.df.reduced[c("is_msai","seqnames","start","end")]),c("is_msai","seqnames","start","end","group_name")]
  msaifrequencytable <- ddply(segments.df.reduced, .(segments.df.reduced$is_msai, segments.df.reduced$seqnames, segments.df.reduced$start), nrow)

  segments_onecopy$msai <- FALSE

  for (i in 1:nrow(msaifrequencytable)) {
    if ((msaifrequencytable$`segments.df.reduced$is_msai`[i] == TRUE)) { # defining MSAI events
      segments_onecopy[which((segments_onecopy$seqnames == msaifrequencytable$`segments.df.reduced$seqnames`[i]) & (segments_onecopy$start == msaifrequencytable$`segments.df.reduced$start`[i])),]$msai <- TRUE
      } 
  }
  
  # consider extent of msai too
  
  ### Redefining clonal events as subclonal if the segment has MSAI
  
  segments_onecopy$clonalamplificationmsai <- segments_onecopy$clonalamplificationmean
  segments_onecopy$subclonalamplificationmsai <- segments_onecopy$subclonalamplificationmean
  segments_onecopy$clonalgainmsai <- segments_onecopy$clonalgainmean
  segments_onecopy$subclonalgainmsai <- segments_onecopy$subclonalgainmean
  segments_onecopy$clonallossmsai <- segments_onecopy$clonallossmean
  segments_onecopy$subclonallossmsai <- segments_onecopy$subclonallossmean
  segments_onecopy$clonalaimsai <- segments_onecopy$clonalai
  segments_onecopy$subclonalaimsai <- segments_onecopy$subclonalai
  segments_onecopy$clonalLOHmsai <- segments_onecopy$clonalLOH
  segments_onecopy$subclonalLOHmsai <- segments_onecopy$subclonalLOH
  segments_onecopy$clonalhomodelmsai <- segments_onecopy$clonalhomodel
  segments_onecopy$subclonalhomodelmsai <- segments_onecopy$subclonalhomodel
  
  for (i in 1:nrow(segments_onecopy)) {
      if ((segments_onecopy$msai[i] == TRUE) & (segments_onecopy$clonalamplificationmean[i] == TRUE)) {
        segments_onecopy$subclonalamplificationmsai[i] <- TRUE
        segments_onecopy$clonalamplificationmsai[i] <- FALSE
      }
    if ((segments_onecopy$msai[i] == TRUE) & (segments_onecopy$clonalgainmean[i] == TRUE)) {
      segments_onecopy$subclonalgainmsai[i] <- TRUE
      segments_onecopy$clonalgainmsai[i] <- FALSE
    }
    if ((segments_onecopy$msai[i] == TRUE) & (segments_onecopy$clonallossmean[i] == TRUE)) {
      segments_onecopy$subclonallossmsai[i] <- TRUE
      segments_onecopy$clonallossmsai[i] <- FALSE
    }
    if ((segments_onecopy$msai[i] == TRUE) & (segments_onecopy$clonalai[i] == TRUE)) {
      segments_onecopy$subclonalaimsai[i] <- TRUE
      segments_onecopy$clonalaimsai[i] <- FALSE
    }
    if ((segments_onecopy$msai[i] == TRUE) & (segments_onecopy$clonalLOH[i] == TRUE)) {
      segments_onecopy$subclonalLOHmsai[i] <- TRUE
      segments_onecopy$clonalLOHmsai[i] <- FALSE
    }
    if ((segments_onecopy$msai[i] == TRUE) & (segments_onecopy$clonalhomodel[i] == TRUE)) {
      segments_onecopy$subclonalhomodelmsai[i] <- TRUE
      segments_onecopy$clonalhomodelmsai[i] <- FALSE
    }
  }

segments_onecopy
}

