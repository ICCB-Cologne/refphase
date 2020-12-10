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
  
  # EC Dec2020 check if necessary/can be reduced
  scores_to_use = unname(event_scores[c(paste0("Pre-MSAI ",event_type_label," Events (",event_test_label,") - Proportion of Genome with any Amplification, Gain or Loss Event"),
                                        paste0("Pre-MSAI ",event_type_label," Events (",event_test_label,") - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event"),
                                        paste0("Pre-MSAI ",event_type_label," Events (",event_test_label,") - Proportion of Segments with at least one Event called for which at least one is Subclonal"),
                                        paste0("Post-MSAI ",event_type_label," Events (",event_test_label,") - Proportion of Genome with any Amplification, Gain or Loss Event"),
                                        paste0("Post-MSAI ",event_type_label," Events (",event_test_label,") - Proportion of Genome with any Subclonal Amplification, Subclonal Gain or Subclonal Loss Event"),
                                        paste0("Post-MSAI ",event_type_label," Events (",event_test_label,") - Proportion of Segments with at least one Event called for which at least one is Subclonal"),
                                        paste0("Pre-MSAI ",event_type_label," Events (",event_test_label,") - Proportion of Genome with any Amplification, Gain, Loss or LOH Event"),
                                        paste0("Pre-MSAI ",event_type_label," Events (",event_test_label,") - Proportion of Genome with any Subclonal Amplification, Subclonal Gain, Subclonal Loss or Subclonal LOH Event"),
                                        paste0("Pre-MSAI ",event_type_label," Events (",event_test_label,") - Proportion of Segments with at least one Event called for which at least one is Subclonal"),
                                        paste0("Post-MSAI ",event_type_label," Events (",event_test_label,") - Proportion of Genome with any Amplification, Gain, Loss or LOH Event"),
                                        paste0("Post-MSAI ",event_type_label," Events (",event_test_label,") - Proportion of Genome with any Subclonal Amplification, Subclonal Gain, Subclonal Loss or Subclonal LOH Event"),
                                        paste0("Post-MSAI ",event_type_label," Events (",event_test_label,") - Proportion of Segments with at least one Event called for which at least one is Subclonal"))])
  
  regions <- unname(unlist(patient_summary[[3]]))
  
  subfigure_idx <- split.screen(c(4, 1))
  
  event_vector <- c(paste0("is_",cn_event_type,"_amplification_",cn_event_test,"_clonal"),paste0("is_",cn_event_type,"_amplification_",cn_event_test,"_subclonal"),
                   paste0("is_",cn_event_type,"_gain_",cn_event_test,"_clonal"),paste0("is_",cn_event_type,"_gain_",cn_event_test,"_subclonal"),
                   paste0("is_",cn_event_type,"_loss_",cn_event_test,"_clonal"),paste0("is_",cn_event_type,"_loss_",cn_event_test,"_subclonal"),
                   "is_LOH_clonal","is_LOH_subclonal",
                   paste0("is_",cn_event_type,"_amplification_",cn_event_test,"_clonal_msai"),paste0("is_",cn_event_type,"_amplification_",cn_event_test,"_subclonal_msai"),
                   paste0("is_",cn_event_type,"_gain_",cn_event_test,"_clonal_msai"),paste0("is_",cn_event_type,"_gain_",cn_event_test,"_subclonal_msai"),
                   paste0("is_",cn_event_type,"_loss_",cn_event_test,"_clonal_msai"),paste0("is_",cn_event_type,"_loss_",cn_event_test,"_subclonal_msai"),
                   "is_LOH_clonal_msai","is_LOH_subclonal_msai")
  
  event_type_vec <- c("Amplifications","Gains","Losses","LOH","Amplifications","Gains","Losses","Losses including LOH")
 
  labels_vector <- c(paste0("Events - ",event_type_annotation, "\n","using ",cn_event_test, " logR\n","not using MSAI or LOH"),
                      paste0("Events - ",event_type_annotation, "\n","using ",cn_event_test, " logR\n","using MSAI but not LOH"),
                      paste0("Events - ",event_type_annotation, "\n","using ",cn_event_test, " logR\n","using LOH but not MSAI"),
                      paste0("Events - ",event_type_annotation, "\n","using ",cn_event_test, " logR\n","using MSAI and LOH"))
  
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
      
      if ((i == 1) | (i == 2)) {
        subfigures_index <- split.screen(c(1,5)) 
        for (j in c(1:3,5)) {
          screen(subfigures_index[[j]])
          if (j==1) {
            par(mar = c(3.5, 2, 1.5, 1))
            } else if (j==5) {
              par(mar = c(3.5, 4, 1.5, 2))
            } else {
              par(mar = c(3.5, 0.5, 1.5, 1))
              }
          #TODO, also need to fix the genome_proportions_format
          if (j != 5) {
            plots <- genome_proportions.df[which(genome_proportions.df$event %in% event_vector[(((i-1)*8)+(2*j-1)):(((i-1)*8)+(2*j))]),]
          } else {
            plots <- genome_proportions.df[which(genome_proportions.df$event %in% event_vector[(((i-1)*8)+(2*(j-1)-1)):(((i-1)*8)+(2*(j-1)))]),]
          }
          if (j == 1 | j == 5) {
            names_arg_input <- c("Clonal","Subclonal")
            yaxt_arg_input <- "s" 
          } else {
            names_arg_input <- NULL
            yaxt_arg_input  <- "n"
          }
          print(names_arg_input)
          if (j != 5) {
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
          } else {
            barplot_prop <- barplot(genome_proportions ~ event,
                                    plots,
                                    names.arg = names_arg_input,
                                    col = c("dimgray","darkgoldenrod1"),
                                    main = event_type_vec[j-1],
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
      }#end for (i in 1:4) {
      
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
      
      } else if ((i == 3) | (i == 4)) {
        
        subfigures_index <- split.screen(c(1,5)) 
        for (j in 1:4) {
          screen(subfigures_index[[j]])
          if (j==1) {
            par(mar = c(3.5, 2, 1.5, 1))
          } else {
            par(mar = c(3.5, 0.5, 1.5, 1))
          }
          #TODO, also need to fix the genome_proportions_format
          plots <- genome_proportions.df[which(genome_proportions.df$event %in% event_vector[(((i-3)*8)+(2*j-1)):(((i-3)*8)+(2*j))]),]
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
                                  main = event_type_vec[4+j],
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
        
        screen(subfigures_index[[5]])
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
      }#end for (i in 1:2) {
}#end plot_patient_summary_barchart <- function