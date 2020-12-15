plot_patient_summary_barchart_extradetail <- function(patient_summary, cn_event_type = "relative", cn_event_test = "mean") {
  
  genome_proportions <- unlist(patient_summary[[2]][[1]])
  genome_proportions.df <- as.data.frame(genome_proportions)
  genome_proportions.df$event <- rownames(genome_proportions.df)
  
  event_scores <- round((unlist(patient_summary[[2]][2])),2)
  
  regions <- unname(unlist(patient_summary[[3]]))
  
  if (cn_event_type == "relative") {
    
    event_type_label = "Relative"
    event_type_annotation = "Relative to Ploidy"
    
    if (cn_event_test == "mean") {
      
      event_test_label = " (Mean) "
      cn_event_test_name = "_mean_"
      
    } else if (cn_event_test == "ttest") {
      
      event_test_label = " (T-test) "
      cn_event_test_name = "_ttest_"
    }
    
    labels_vector <- c(paste0("Events - Relative \n","using ",cn_event_test, " logR\n","not using MSAI or LOH"),
                       paste0("Events - Relative \n","using ",cn_event_test, " logR\n","using MSAI but not LOH"),
                       paste0("Events - Relative \n","using ",cn_event_test, " logR\n","using LOH but not MSAI"),
                       paste0("Events - Relative \n","using ",cn_event_test, " logR\n","using MSAI and LOH"))
    
  } else if (cn_event_type == "absolute") {
    
    event_type_label = "Absolute"
    event_type_annotation = "Relative to Diploid"
    
    event_test_label = " "
    cn_event_test_name = "_"
    
    labels_vector <- c(paste0("Events - Absolute \n not using MSAI or LOH"),
                       paste0("Events - Absolute \n using MSAI but not LOH"),
                       paste0("Events - Absolute \n using LOH but not MSAI"),
                       paste0("Events - Absolute \n using MSAI and LOH"))
    
  }
  
  # EC Dec2020 check if necessary/can be reduced
  scores_to_use = unname(event_scores[c(paste0(event_type_label," Events",event_test_label,"- Proportion of Genome with any Amplification, Gain or Loss Event (No MSAI or LOH)"),
                                        paste0(event_type_label," Events",event_test_label,"- Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No MSAI or LOH)"),
                                        paste0(event_type_label," Events",event_test_label,"- Proportion of Event Segments with at least one Subclonal Event (No MSAI or LOH)"),
                                        paste0(event_type_label," Events",event_test_label,"- Proportion of Genome with any Amplification, Gain or Loss Event (No LOH)"),
                                        paste0(event_type_label," Events",event_test_label,"- Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No LOH)"),
                                        paste0(event_type_label," Events",event_test_label,"- Proportion of Event Segments with at least one Subclonal Event (No LOH)"),
                                        paste0(event_type_label," Events",event_test_label,"- Proportion of Genome with any Amplification, Gain or Loss Event (No MSAI)"),
                                        paste0(event_type_label," Events",event_test_label,"- Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event (No MSAI)"),
                                        paste0(event_type_label," Events",event_test_label,"- Proportion of Event Segments with at least one Subclonal Event (No MSAI)"),
                                        paste0(event_type_label," Events",event_test_label,"- Proportion of Genome with any Amplification, Gain or Loss Event"),
                                        paste0(event_type_label," Events",event_test_label,"- Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event"),
                                        paste0(event_type_label," Events",event_test_label,"- Proportion of Event Segments with at least one Subclonal Event"))])
  
  event_vector <- c(paste0("is_",cn_event_type,"_amplification",cn_event_test,"clonal"),paste0("is_",cn_event_type,"_amplification",cn_event_test,"subclonal"),
                    paste0("is_",cn_event_type,"_gain",cn_event_test,"clonal"),paste0("is_",cn_event_type,"_gain",cn_event_test,"subclonal"),
                    paste0("is_",cn_event_type,"_loss",cn_event_test,"clonal"),paste0("is_",cn_event_type,"_loss",cn_event_test,"subclonal"),
                    paste0("is_",cn_event_type,"_amplification",cn_event_test,"clonal_nomsai"),paste0("is_",cn_event_type,"_amplification",cn_event_test,"subclonal_msai"),paste0("is_",cn_event_type,"_amplification",cn_event_test,"subclonal_nomsai"),
                    paste0("is_",cn_event_type,"_gain",cn_event_test,"clonal_nomsai"),paste0("is_",cn_event_type,"_gain",cn_event_test,"subclonal_msai"),paste0("is_",cn_event_type,"_gain",cn_event_test,"subclonal_nomsai"),
                    paste0("is_",cn_event_type,"_loss",cn_event_test,"clonal_nomsai"),paste0("is_",cn_event_type,"_loss",cn_event_test,"subclonal_msai"),paste0("is_",cn_event_type,"_loss",cn_event_test,"subclonal_nomsai"),
                    paste0("is_",cn_event_type,"_amplification",cn_event_test,"clonal"),paste0("is_",cn_event_type,"_amplification",cn_event_test,"subclonal"),
                    paste0("is_",cn_event_type,"_gain",cn_event_test,"clonal"),paste0("is_",cn_event_type,"_gain",cn_event_test,"subclonal"),
                    paste0("is_",cn_event_type,"_anyloss",cn_event_test,"clonal"),paste0("is_",cn_event_type,"_anyloss",cn_event_test,"subclonal"),
                    paste0("is_",cn_event_type,"_amplification",cn_event_test,"clonal_nomsai"),paste0("is_",cn_event_type,"_amplification",cn_event_test,"subclonal_msai"),paste0("is_",cn_event_type,"_amplification",cn_event_test,"subclonal_nomsai"),
                    paste0("is_",cn_event_type,"_gain",cn_event_test,"clonal_nomsai"),paste0("is_",cn_event_type,"_gain",cn_event_test,"subclonal_msai"),paste0("is_",cn_event_type,"_gain",cn_event_test,"subclonal_nomsai"),
                    paste0("is_",cn_event_type,"_anyloss",cn_event_test,"clonal_nomsai"),paste0("is_",cn_event_type,"_anyloss",cn_event_test,"subclonal_msai"),paste0("is_",cn_event_type,"_anyloss",cn_event_test,"subclonal_nomsai")
                    )
  
  event_type_vec <- c("Amplifications","Gains","Losses")
  
  subfigure_idx <- split.screen(c(4, 1))
  
  for (i in 1:4) {
    
    screen(subfigure_idx[[i]]) 
    split_coords <- matrix(c(
      0, 0.1, 0, 1,
      0.1, 1, 0, 1
    ), ncol = 4, byrow = TRUE)
    subfigure_idxs <- split.screen(split_coords)
    
    screen(subfigure_idxs[[1]])
    par(mar = c(0, 0, 0, 0))
    plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")
    
    text(
      x = 0.5, y = 0.5, adj = 0.5,
      labels = labels_vector[i], 
      cex = 1.2, col = "black", srt = 90
    )
    
    screen(subfigure_idxs[[2]])
    
    if (i==1 | i==3) {
      subfigures_index <- split.screen(c(1,4)) 
      for (j in c(1:3)) {
        screen(subfigures_index[[j]])
        if (j==1) {
          par(mar = c(3.5, 5, 3.5, 1))
        } else {
          par(mar = c(3.5, 0.5, 3.5, 1))
        }
        #TODO, also need to fix the genome_proportions_format
        plots <- genome_proportions.df[which(genome_proportions.df$event %in% event_vector[((((i-1)/2)*15)+(2*j-1)):((((i-1)/2)*15)+(2*j))]),]
        plots <- plots[order(plots$event),]
        if (j == 1) {
          names_arg_input <- c("Clonal","Subclonal")
          yaxt_arg_input <- "s" 
        } else {
          names_arg_input <- NULL
          yaxt_arg_input  <- "n"
        }
        print(names_arg_input)
        barplot_prop <- barplot(genome_proportions ~ event,
                                  plots,
                                  names.arg = names_arg_input,
                                  col = c("dimgray","darkgoldenrod1"),
                                  main = event_type_vec[j],
                                  yaxt = yaxt_arg_input,
                                  cex.main = 1,
                                  cex.lab = 0.5,
                                  cex.axis = 0.8,
                                  cex = 0.7,
                                  xlim = c(0, 1),
                                  ylab = "",
                                  xlab = "",
                                  horiz = TRUE,
                                  las = 1)
          barplot_prop        
          x <- as.matrix(plots[, colnames(plots)[ ! colnames(plots) %in% "event"]])
          text(x + 0.1, barplot_prop, labels=as.character(round(x, digits=3)))
          title(xlab="Proportion of genome", mgp=c(2,1,0), cex.lab=1)
      }#end for (j in c(1:3)) {
      
      screen(subfigures_index[[4]])
      par(mar = c(0, 0, 0, 0))
      plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")
      
      text(
        x = 0.5, y = 0.5, adj = 0.5,
        labels = paste0("Proportion of genome","\n","with events","\n","(amps, gains and losses): ",scores_to_use[((i*3)-2)],"\n","\n",
                        "Proportion of genome","\n","with subclonal events: ",scores_to_use[((i*3)-1)],"\n","\n",
                        "Proportion of events","\n","which are subclonal: ",scores_to_use[(i*3)]), 
        cex = 0.9, col = "black"
      )#end for (j in 1:3) {
      
    } else if ((i == 2) | (i == 4)) {
      
      subfigures_index <- split.screen(c(1,4)) 
      for (j in 1:3) {
        screen(subfigures_index[[j]])
        if (j==1) {
          par(mar = c(3.5, 5, 3.5, 1))
        } else {
          par(mar = c(3.5, 0.5, 3.5, 1))
        }
        #TODO, also need to fix the genome_proportions_format
        plots <- genome_proportions.df[which(genome_proportions.df$event %in% event_vector[((((i/2)-1)*15)+6+(3*j)-2):((((i/2)-1)*15)+6+(3*j))]),]
        plots <- plots[order(plots$event),]
        if (j == 1) {
          names_arg_input <- c("Clonal","Subclonal - With MSAI","Subclonal - Without MSAI")
          yaxt_arg_input <- "s" 
        } else {
          names_arg_input <- NULL
          yaxt_arg_input  <- "n"
        }
        print(names_arg_input)
        barplot_prop <- barplot(genome_proportions ~ event,
                                plots,
                                names.arg = names_arg_input,
                                col = c("dimgray","darkgoldenrod1","darkgoldenrod1"),
                                main = event_type_vec[j],
                                yaxt = yaxt_arg_input,
                                cex.main = 1,
                                cex.lab = 0.5,
                                cex.axis = 0.8,
                                cex = 0.7,
                                xlim = c(0, 1),
                                ylab = "",
                                xlab = "",
                                horiz = TRUE,
                                las = 1)
        barplot_prop        
        x <- as.matrix(plots[, colnames(plots)[ ! colnames(plots) %in% "event"]])
        text(x + 0.1, barplot_prop, labels=as.character(round(x, digits=3)))
        title(xlab="Proportion of genome", mgp=c(2,1,0), cex.lab=1)
      }#end for (j in 1:4) {
      
      screen(subfigures_index[[4]])
      par(mar = c(0, 0, 0, 0))
      plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")
      
      text(
        x = 0.5, y = 0.5, adj = 0.5,
        labels = paste0("Proportion of genome","\n","with events (amps,","\n","gains, losses and LOH): ",scores_to_use[((i*3)-2)],"\n","\n",
                        "Proportion of genome","\n","with subclonal events: ",scores_to_use[((i*3)-1)],"\n","\n",
                        "Proportion of events","\n","which are subclonal: ",scores_to_use[(i*3)]), 
        cex = 0.9, col = "black"
      )#end for (j in 1:3) {
    }
  }#end for (i in 1:4) {
}#end plot_patient_summary_barchart <- function