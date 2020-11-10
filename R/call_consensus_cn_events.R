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

  ### Mean amplifications called against purity-ploidy derived thresholds

  meanamplificationcalls <- cn_events_reduced[!duplicated(cn_events_reduced[c("amplification_called_mean","seqnames","start","end")]),c("amplification_called_mean","seqnames","start","end","width","sample_id")]
  orderedmeanamplificationcalls <- meanamplificationcalls[order(meanamplificationcalls$seqnames,meanamplificationcalls$start),]
  meanamplificationfrequencytable <- ddply(orderedmeanamplificationcalls, .(orderedmeanamplificationcalls$seqnames, orderedmeanamplificationcalls$start), nrow)
  clonalmeanamplificationfrequencytable <- meanamplificationfrequencytable[meanamplificationfrequencytable$V1 == 1,]
  subclonalmeanamplificationfrequencytable <- meanamplificationfrequencytable[meanamplificationfrequencytable$V1 !=1,]

  segments_onecopy$clonalamplificationmean <- FALSE
  segments_onecopy$subclonalamplificationmean <- FALSE

  for (i in 1:nrow(orderedmeanamplificationcalls)) {
    for (j in 1:nrow(clonalmeanamplificationfrequencytable)) {
      if ((orderedmeanamplificationcalls$seqnames[i] == clonalmeanamplificationfrequencytable$`orderedmeanamplificationcalls$seqnames`[j]) & (orderedmeanamplificationcalls$start[i] == clonalmeanamplificationfrequencytable$`orderedmeanamplificationcalls$start`[j]) & (orderedmeanamplificationcalls$amplification_called_mean[i] == TRUE)) {
        segments_onecopy[which((segments_onecopy$seqnames == orderedmeanamplificationcalls$seqnames[i]) & (segments_onecopy$start == orderedmeanamplificationcalls$start[i])),]$clonalamplificationmean <- TRUE
      } 
    }
    for (j in 1:nrow(subclonalmeanamplificationfrequencytable)) {
      if ((orderedmeanamplificationcalls$seqnames[i] == subclonalmeanamplificationfrequencytable$`orderedmeanamplificationcalls$seqnames`[j]) & (orderedmeanamplificationcalls$start[i] == subclonalmeanamplificationfrequencytable$`orderedmeanamplificationcalls$start`[j])) {
        segments_onecopy[which((segments_onecopy$seqnames == orderedmeanamplificationcalls$seqnames[i]) & (segments_onecopy$start == orderedmeanamplificationcalls$start[i])),]$subclonalamplificationmean <- TRUE
      } 
    } 
  }
  
  ### Mean amplifications called against purity-ploidy derived thresholds, accounting for MSAI
  
  meanamplificationcalls <- cn_events_reduced[!duplicated(cn_events_reduced[c("amplification_called_mean","seqnames","start","end")]),c("amplification_called_mean","seqnames","start","end","width","sample_id")]
  orderedmeanamplificationcalls <- meanamplificationcalls[order(meanamplificationcalls$seqnames,meanamplificationcalls$start),]
  meanamplificationfrequencytable <- ddply(orderedmeanamplificationcalls, .(orderedmeanamplificationcalls$seqnames, orderedmeanamplificationcalls$start), nrow)
  clonalmeanamplificationfrequencytable <- meanamplificationfrequencytable[meanamplificationfrequencytable$V1 == 1,]
  subclonalmeanamplificationfrequencytable <- meanamplificationfrequencytable[meanamplificationfrequencytable$V1 !=1,]
  
  segments_onecopy$clonalamplificationmean <- FALSE
  segments_onecopy$subclonalamplificationmean <- FALSE
  
  for (i in 1:nrow(orderedmeanamplificationcalls)) {
    for (j in 1:nrow(clonalmeanamplificationfrequencytable)) {
      if ((orderedmeanamplificationcalls$seqnames[i] == clonalmeanamplificationfrequencytable$`orderedmeanamplificationcalls$seqnames`[j]) & (orderedmeanamplificationcalls$start[i] == clonalmeanamplificationfrequencytable$`orderedmeanamplificationcalls$start`[j]) & (orderedmeanamplificationcalls$amplification_called_mean[i] == TRUE)) {
        segments_onecopy[which((segments_onecopy$seqnames == orderedmeanamplificationcalls$seqnames[i]) & (segments_onecopy$start == orderedmeanamplificationcalls$start[i])),]$clonalamplificationmean <- TRUE
      } 
    }
    for (j in 1:nrow(subclonalmeanamplificationfrequencytable)) {
      if ((orderedmeanamplificationcalls$seqnames[i] == subclonalmeanamplificationfrequencytable$`orderedmeanamplificationcalls$seqnames`[j]) & (orderedmeanamplificationcalls$start[i] == subclonalmeanamplificationfrequencytable$`orderedmeanamplificationcalls$start`[j])) {
        segments_onecopy[which((segments_onecopy$seqnames == orderedmeanamplificationcalls$seqnames[i]) & (segments_onecopy$start == orderedmeanamplificationcalls$start[i])),]$subclonalamplificationmean <- TRUE
      } 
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

  meangaincalls <- cn_events_reduced[!duplicated(cn_events_reduced[c("gain_called_mean","seqnames","start","end")]),c("gain_called_mean","seqnames","start","end","sample_id")]
  orderedmeangaincalls <- meangaincalls[order(meangaincalls$seqnames,meangaincalls$start),]
  meangainfrequencytable <- ddply(orderedmeangaincalls, .(orderedmeangaincalls$seqnames, orderedmeangaincalls$start), nrow)
  clonalmeangainfrequencytable <- meangainfrequencytable[meangainfrequencytable$V1 == 1,]
  subclonalmeangainfrequencytable <- meangainfrequencytable[meangainfrequencytable$V1 !=1,]

  segments_onecopy$clonalgainmean <- FALSE
  segments_onecopy$subclonalgainmean <- FALSE

  for (i in 1:nrow(orderedmeangaincalls)) {
    for (j in 1:nrow(clonalmeangainfrequencytable)) {
      if ((orderedmeangaincalls$seqnames[i] == clonalmeangainfrequencytable$`orderedmeangaincalls$seqnames`[j]) & (orderedmeangaincalls$start[i] == clonalmeangainfrequencytable$`orderedmeangaincalls$start`[j]) & (orderedmeangaincalls$gain_called_mean[i] == TRUE)) {
        segments_onecopy[which((segments_onecopy$seqnames == orderedmeangaincalls$seqnames[i]) & (segments_onecopy$start == orderedmeangaincalls$start[i])),]$clonalgainmean <- TRUE
      } 
    }
    for (j in 1:nrow(subclonalmeangainfrequencytable)) {
      if ((orderedmeangaincalls$seqnames[i] == subclonalmeangainfrequencytable$`orderedmeangaincalls$seqnames`[j]) & (orderedmeangaincalls$start[i] == subclonalmeangainfrequencytable$`orderedmeangaincalls$start`[j])) {
        segments_onecopy[which((segments_onecopy$seqnames == orderedmeangaincalls$seqnames[i]) & (segments_onecopy$start == orderedmeangaincalls$start[i])),]$subclonalgainmean <- TRUE
      } 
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

  meanlosscalls <- cn_events_reduced[!duplicated(cn_events_reduced[c("loss_called_mean","seqnames","start","end")]),c("loss_called_mean","seqnames","start","end","sample_id")]
  orderedmeanlosscalls <- meanlosscalls[order(meanlosscalls$seqnames,meanlosscalls$start),]
  meanlossfrequencytable <- ddply(orderedmeanlosscalls, .(orderedmeanlosscalls$seqnames, orderedmeanlosscalls$start), nrow)
  clonalmeanlossfrequencytable <- meanlossfrequencytable[meanlossfrequencytable$V1 == 1,]
  subclonalmeanlossfrequencytable <- meanlossfrequencytable[meanlossfrequencytable$V1 !=1,]

  segments_onecopy$clonallossmean <- FALSE
  segments_onecopy$subclonallossmean <- FALSE

  for (i in 1:nrow(orderedmeanlosscalls)) {
    for (j in 1:nrow(clonalmeanlossfrequencytable)) {
      if ((orderedmeanlosscalls$seqnames[i] == clonalmeanlossfrequencytable$`orderedmeanlosscalls$seqnames`[j]) & (orderedmeanlosscalls$start[i] == clonalmeanlossfrequencytable$`orderedmeanlosscalls$start`[j]) & (orderedmeanlosscalls$loss_called_mean[i] == TRUE)) {
        segments_onecopy[which((segments_onecopy$seqnames == orderedmeanlosscalls$seqnames[i]) & (segments_onecopy$start == orderedmeanlosscalls$start[i])),]$clonallossmean <- TRUE
      } 
    }
    for (j in 1:nrow(subclonalmeanlossfrequencytable)) {
      if ((orderedmeanlosscalls$seqnames[i] == subclonalmeanlossfrequencytable$`orderedmeanlosscalls$seqnames`[j]) & (orderedmeanlosscalls$start[i] == subclonalmeanlossfrequencytable$`orderedmeanlosscalls$start`[j])) {
        segments_onecopy[which((segments_onecopy$seqnames == orderedmeanlosscalls$seqnames[i]) & (segments_onecopy$start == orderedmeanlosscalls$start[i])),]$subclonallossmean <- TRUE
      } 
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

  aicalls <- segments.df.reduced[!duplicated(segments.df.reduced[c("is_ai","seqnames","start","end")]),c("is_ai","seqnames","start","end","group_name")]
  orderedaicalls <- aicalls[order(aicalls$seqnames,aicalls$start),]
  orderedaicalls <- orderedaicalls[!is.na(orderedaicalls$is_ai),]
  aifrequencytable <- ddply(orderedaicalls, .(orderedaicalls$seqnames, orderedaicalls$start), nrow)
  clonalaifrequencytable <- aifrequencytable[aifrequencytable$V1 == 1,]
  subclonalaifrequencytable <- aifrequencytable[aifrequencytable$V1 !=1,]

  segments_onecopy$clonalai <- FALSE
  segments_onecopy$subclonalai <- FALSE

  for (i in 1:nrow(orderedaicalls)) {
    for (j in 1:nrow(clonalaifrequencytable)) {
      if ((orderedaicalls$seqnames[i] == clonalaifrequencytable$`orderedaicalls$seqnames`[j]) & (orderedaicalls$start[i] == clonalaifrequencytable$`orderedaicalls$start`[j]) & (orderedaicalls$is_ai[i] == TRUE)) {
        segments_onecopy[which((segments_onecopy$seqnames == orderedaicalls$seqnames[i]) & (segments_onecopy$start == orderedaicalls$start[i])),]$clonalai <- TRUE
      } 
    }
    for (j in 1:nrow(subclonalaifrequencytable)) {
      if ((orderedaicalls$seqnames[i] == subclonalaifrequencytable$`orderedaicalls$seqnames`[j]) & (orderedaicalls$start[i] == subclonalaifrequencytable$`orderedaicalls$start`[j])) {
        segments_onecopy[which((segments_onecopy$seqnames == orderedaicalls$seqnames[i]) & (segments_onecopy$start == orderedaicalls$start[i])),]$subclonalai <- TRUE
      } 
    } 
  }

  ### Defining MSAI events on a patient level

  msaicalls <- segments.df.reduced[!duplicated(segments.df.reduced[c("is_msai","seqnames","start","end")]),c("is_msai","seqnames","start","end","group_name")]
  orderedmsaicalls <- msaicalls[order(msaicalls$seqnames,msaicalls$start),]
  orderedmsaicalls <- orderedmsaicalls[!is.na(orderedaicalls$is_ai),]
  msaifrequencytable <- ddply(orderedmsaicalls, .(orderedmsaicalls$seqnames, orderedmsaicalls$start), nrow)
  clonalmsaifrequencytable <- msaifrequencytable[msaifrequencytable$V1 == 1,]
  subclonalmsaifrequencytable <- msaifrequencytable[msaifrequencytable$V1 !=1,]

  segments_onecopy$clonalmsai <- FALSE
  segments_onecopy$subclonalmsai <- FALSE

  for (i in 1:nrow(orderedmsaicalls)) {
    for (j in 1:nrow(clonalmsaifrequencytable)) {
      if ((orderedmsaicalls$seqnames[i] == clonalmsaifrequencytable$`orderedmsaicalls$seqnames`[j]) & (orderedmsaicalls$start[i] == clonalmsaifrequencytable$`orderedmsaicalls$start`[j]) & (orderedmsaicalls$is_msai[i] == TRUE)) {
        segments_onecopy[which((segments_onecopy$seqnames == orderedmsaicalls$seqnames[i]) & (segments_onecopy$start == orderedmsaicalls$start[i])),]$clonalmsai <- TRUE
      } 
    }
    for (j in 1:nrow(subclonalmsaifrequencytable)) {
      if ((orderedmsaicalls$seqnames[i] == subclonalmsaifrequencytable$`orderedmsaicalls$seqnames`[j]) & (orderedmsaicalls$start[i] == subclonalmsaifrequencytable$`orderedmsaicalls$start`[j])) {
        segments_onecopy[which((segments_onecopy$seqnames == orderedmsaicalls$seqnames[i]) & (segments_onecopy$start == orderedmsaicalls$start[i])),]$subclonalmsai <- TRUE
      } 
    } 
  }
  
  ### Redefining clonal events as subclonal if the segment has subclonal MSAI
  
  segments_onecopy$clonalamplificationmsai <- segments_onecopy$clonalamplificationmean
  segments_onecopy$subclonalamplificationmsai <- segments_onecopy$subclonalamplificationmean
  segments_onecopy$clonalgainnmsai <- segments_onecopy$clonalgainnmean
  segments_onecopy$subclonalgainmsai <- segments_onecopy$subclonalgainmean
  segments_onecopy$clonallossmsai <- segments_onecopy$clonallossmean
  segments_onecopy$subclonallossmsai <- segments_onecopy$subclonallossmean
  
  for (i in 1:nrow(segments_onecopy)) {
      if ((segments_onecopy$subclonalmsai[i] == TRUE) & (segments_onecopy$clonalamplificationmean[i] == TRUE)) {
        segments_onecopy$subclonalamplificationmsai <- TRUE
        segments_onecopy$clonalamplificationmsai <- FALSE
      }
    if ((segments_onecopy$subclonalmsai[i] == TRUE) & (segments_onecopy$clonalgainmean[i] == TRUE)) {
      segments_onecopy$subclonalgainmsai <- TRUE
      segments_onecopy$clonalgainmsai <- FALSE
    }
    if ((segments_onecopy$subclonalmsai[i] == TRUE) & (segments_onecopy$clonallossmean[i] == TRUE)) {
      segments_onecopy$subclonallossmsai <- TRUE
      segments_onecopy$clonallossmsai <- FALSE
    }
  }

segments_onecopy
}
