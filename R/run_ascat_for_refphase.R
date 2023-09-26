#' Runs ASCAT for Refphase
#'
#' @param samples List of sample names
#' @param data_prefix Prefix of data files
#' @param img_dir Location to save images into. If NULL, images are not saved
#' @param penalty penalty parameter for ASCAT. Can be either single value or list
#' @param gamma gamma parameter for ASCAT. Can be either single value or list
#' @param run_aspcf run_aspcf parameter for ASCAT. Can be either single value or list
#' @param save_tsv Whether or not to save output as tsv. Defaults to FALSE
#' @param save_rds Whether or not to save output as rds. Defaults to FALSE
#' @param save_prefix Prefix for data if save_tsv or save_rds
#' 
#' @return Ascat input and output
#' @export
#' @importFrom utils write.table
run_ascat_for_refphase <- function(samples, data_prefix, img_dir = ".",
                                   penalty = 100, gamma = 1, run_aspcf = TRUE, 
                                   save_tsv = FALSE, save_rds = FALSE, 
                                   save_prefix = NULL) {
    if (!requireNamespace("ASCAT", quietly = TRUE)) {
      stop("The ASCAT package must be installed to use this functionality")
    }

  ascat_input <- list()
  ascat_output <- list()

  # Create parameter data.frame
  parameters <- data.frame(row.names = samples)
  parameters$penalty <- penalty
  parameters$gamma <- gamma
  parameters$run_aspcf <- run_aspcf

  for (sample in samples) {
    cur_ascat_input <- ASCAT::ascat.loadData(
      paste0(data_prefix, sample, "_tumor_logR.tsv"),
      paste0(data_prefix, sample, "_tumor_baf.tsv"),
      paste0(data_prefix, sample, "_germline_logR.tsv"),
      paste0(data_prefix, sample, "_germline_baf.tsv")
    )
    if (!is.null(img_dir)) ASCAT::ascat.plotRawData(cur_ascat_input, img.dir = img_dir)

    if (parameters[sample, "run_aspcf"]) {
      cur_ascat_input <- ASCAT::ascat.aspcf(cur_ascat_input, penalty = parameters[sample, "penalty"], out.dir = img_dir)
      if (!is.null(img_dir)) ASCAT::ascat.plotSegmentedData(cur_ascat_input, img.dir = img_dir)
    }

    if (is.null(img_dir)) img_dir <- "."
    cur_ascat_output <- ASCAT::ascat.runAscat(cur_ascat_input, img.dir = img_dir, gamma = parameters[sample, "gamma"])

    ascat_input[[sample]] <- cur_ascat_input
    ascat_output[[sample]] <- cur_ascat_output
  }

  output <- list("ascat_input" = ascat_input, "ascat_output" = ascat_output)

  if (save_rds) saveRDS(output, file = paste0(save_prefix, "ascat_data.rds"))
  if (save_tsv) save_ascat_as_tsv(samples, ascat_input, ascat_output, prefix = ifelse(is.null(save_prefix), data_prefix, save_prefix))

  output
}

save_ascat_as_tsv <- function(samples, ascat_input, ascat_output, prefix){

  snps <- NULL
  segs <- NULL
  purity_ploidy <- data.frame(matrix(ncol = 3, nrow = length(samples)), row.names = samples)
  names(purity_ploidy) <- c("sample", "purity", "ploidy")

  for (sample in samples) {
    cur_ascat_input <- ascat_input[[sample]]
    cur_ascat_output <- ascat_output[[sample]]

    cur_snps <- data.frame(
      chrom = Rle(cur_ascat_input$SNPpos$chrom),
      pos = cur_ascat_input$SNPpos$pos,
      baf = cur_ascat_input$Tumor_BAF$BAF,
      logR = cur_ascat_input$Tumor_LogR[[1]],
      germline_baf = cur_ascat_input$Germline_BAF$BAF,
    )
    cur_segs <- cur_ascat_output$segments
    names(cur_segs) <- c("sample_id", "chrom", "start", "end", "cn_major", "cn_minor")

    cur_snps$sample_id <- sample
    cur_segs$sample_id <- sample

    if (is.null(segs)) {
      segs <- cur_segs
      snps <- cur_snps
    } else {
      segs <- rbind(segs, cur_segs)
      snps <- rbind(snps, cur_snps)
    }

    purity_ploidy$sample <- samples
    purity_ploidy[sample, "purity"] <- cur_ascat_output$aberrantcellfraction[[1]]
    purity_ploidy[sample, "ploidy"] <- cur_ascat_output$ploidy[[1]]
  }

  utils::write.table(segs, paste0(prefix, "segments.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(snps, paste0(prefix, "snps.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(purity_ploidy, paste0(prefix, "purity_ploidy.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
