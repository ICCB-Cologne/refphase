plot_patient_summary_barchart <- function(patient_summary, cn_event_type = "relative", cn_event_test = "mean") {
  
  genome_proportions <- unlist(patient_summary[[2]][[1]])
  genome_proportions.df <- as.data.frame(genome_proportions)
  genome_proportions.df$event <- rownames(genome_proportions.df)
  
  event_scores <- round((unlist(patient_summary[[2]][2])),2)
  
  if (cn_event_type == "relative") {
 
    event_type_label = "Relative"
    event_type_annotation = "Relative to Ploidy"
    
  } else if (cn_event_type == "absolute") {
 
     event_type_label = "Absolute"
     event_type_annotation = "Relative to Diploid"
 
  }
  
  if (cn_event_test == "mean") {

    event_test_label = "Mean"

  } else if (cn_event_test == "ttest") {

    event_test_label = "T-test"
  }

  labels_vector <- c(paste0("Events - ",event_type_annotation, "\n","using ",cn_event_test, " logR"),paste0("Event details - ",event_type_annotation, "\n","using ",cn_event_test, " logR"))
  
  # EC Dec2020 check if necessary/can be reduced
  scores_to_use = unname(event_scores[c(paste0(event_type_label," Events (",event_test_label,") - Proportion of Genome with any Amplification, Gain or Loss Event"),
                                        paste0(event_type_label," Events (",event_test_label,") - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event"),
                                        paste0(event_type_label," Events (",event_test_label,") - Proportion of Event Segments with at least one Subclonal Event"))])
  
  regions <- unname(unlist(patient_summary[[3]]))
  
  subfigure_idx <- split.screen(c(2, 1))
  
  event_vector <- c(paste0("is_",cn_event_type,"_amplification_",cn_event_test,"_clonal_nomsai"),
                    paste0("is_",cn_event_type,"_amplification_",cn_event_test,"_subclonal_msai"),paste0("is_",cn_event_type,"_amplification_",cn_event_test,"_subclonal_nomsai"),
                   paste0("is_",cn_event_type,"_gain_",cn_event_test,"_clonal_nomsai"),
                   paste0("is_",cn_event_type,"_gain_",cn_event_test,"_subclonal_msai"),paste0("is_",cn_event_type,"_gain_",cn_event_test,"_subclonal_nomsai"),
                   paste0("is_",cn_event_type,"_anyloss_",cn_event_test,"_clonal_nomsai"),
                   paste0("is_",cn_event_type,"_anyloss_",cn_event_test,"_subclonal_msai"),paste0("is_",cn_event_type,"_anyloss_",cn_event_test,"_subclonal_nomsai")
                   )
  
  event_type_vec <- c("Amplifications","Gains","Losses including LOH")
 
  #screen(subfigure_idx[[1]]) 
  split_coords <- matrix(c(
      0, 0.1, 0, 1,
      0.1, 1, 0, 1
    ), ncol = 4, byrow = TRUE)
  subfigure_idxs <- split.screen(split_coords)
      
  screen(subfigure_idxs[[1]])
  par(mar = c(0, 0, 0, 0))
  plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")
      
  text(
    x = 0.3, y = 0.5, adj = 0.5,
    labels = labels_vector[1], 
    cex = 1.2, col = "black", srt = 90
  )
      
  screen(subfigure_idxs[[2]])
  
    subfigures_index <- split.screen(c(1,4)) 
    for (j in c(1:3)) {
      screen(subfigures_index[[j]])
      if (j==1) {
        par(mar = c(5, 3, 3.5, 1))
      } else {
        par(mar = c(5, 0.5, 3.5, 1))
      }
          #TODO, also need to fix the genome_proportions_format
    plots <- genome_proportions.df[which(genome_proportions.df$event %in% event_vector[((j*3-2):(j*3))]),]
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
    }#end for (j in c(1:3)) {
      
    screen(subfigures_index[[4]])
    par(mar = c(0, 0, 0, 0))
    plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")
      
    text(
      x = 0.5, y = 0.5, adj = 0.5,
      labels = paste0("Proportion of genome","\n","with events","\n","(amps, gains and any losses): ",scores_to_use[1],"\n","\n",
                        "Proportion of genome","\n","with subclonal events: ",scores_to_use[2],"\n","\n",
                        "Proportion of events","\n","which are subclonal: ",scores_to_use[3]), 
                        cex = 1, col = "black"
        )
    
    screen(subfigure_idx[[2]]) 
    split_coords <- matrix(c(
      0, 0.1, 0, 1,
      0.1, 1, 0, 1
    ), ncol = 4, byrow = TRUE)
    subfigure_idxs <- split.screen(split_coords)
    
    screen(subfigure_idxs[[1]])
    par(mar = c(0, 0, 0, 0))
    plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")
    
    text(
      x = 0.3, y = 0.5, adj = 0.5,
      labels = labels_vector[2], 
      cex = 1.2, col = "black", srt = 90
    )
    
    #######
    ## Second set of plots: Event details highlighting allelic imbalance, MSAI and parallel evolution
    
    event_details_vector <- c(paste0("is_ai_clonal_nomsai"),paste0("is_ai_subclonal_msai"),paste0("is_ai_subclonal_nomsai"),
                              paste0("is_",cn_event_type,"_anyloss_",cn_event_test,"_parallel"),
                              paste0("is_",cn_event_type,"_gain_",cn_event_test,"_parallel"),
                              paste0("is_",cn_event_type,"_amplification_",cn_event_test,"_parallel"))
    
    event_details_type_vec <- c("Allelic imbalance","Parallel Events")
    
    screen(subfigure_idxs[[2]])
    
    subfigures_index <- split.screen(c(1,4)) 
    for (j in c(1:4)) {
      screen(subfigures_index[[j]])
      if (j==1 | j==2) {
        par(mar = c(5, 3, 3.5, 1))
      }
      #TODO, also need to fix the genome_proportions_format
      if (j==1) {
        plots <- genome_proportions.df[which(genome_proportions.df$event %in% event_details_vector[1:3]),]
        plots <- plots[order(plots$event),]
      } else if (j==2) {
        plots <- genome_proportions.df[which(genome_proportions.df$event %in% event_details_vector[4:6]),]
        x = event_details_vector[4:6]
        plots <- plots %>%
        mutate(event =  factor(event, levels = x)) %>%
        arrange(event)   
      }
      if (j == 1) {
        names_arg_input <- c("Clonal","Subclonal - With MSAI","Subclonal - Without MSAI")
        yaxt_arg_input <- "s" 
      } else if (j == 2) {
        names_arg_input <- c("Parallel losses \n including LOH","Parallel gains","Parallel amplifications")
        yaxt_arg_input <- "s" 
      } 
      print(names_arg_input)
      if (j == 1) {
        barplot_prop <- barplot(genome_proportions ~ event,
                              plots,
                              names.arg = names_arg_input,
                              col = c("dimgray","darkgoldenrod1","darkgoldenrod1"),
                              main = event_details_type_vec[1],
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
        } else if (j==2) {
        barplot_prop <- barplot(genome_proportions ~ event,
                                      plots,
                                      names.arg = names_arg_input,
                                      col = c("darkgoldenrod1","darkgoldenrod1","darkgoldenrod1"),
                                      main = event_details_type_vec[2],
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
        }
    }#end for (j in c(1:3)) {
}#end plot_patient_summary_barchart <- function