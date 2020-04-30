#' Load data for all samples (segmentations, logR and BAF)
#'
#' Note: See other "experiment"-objects in R for a good way to do this.
#' GenomicRanges::SummarizedExperiment for example
#'
#' @param samples a data frame with the following columns:
#' - sample_id
#' - segmentation (path to segmentation in tab-delimited format)
#' - snps (path to snp data)
#' - purity
#' - ploidy
#' @return RPhaseInputData object
#' @export
rphase_load <- function(samples) {
  required_columns <- c("sample_id", "segmentation", "snps")
  optional_columns <- c("ploidy", "purity")
  if (!all(required_columns %in% colnames(samples))) {
    message("Missing columns in sample table:")
    message("expected: ", paste(required_columns, sep = ", "))
    message("found: ", paste(colnames(samples), sep = ", "))
    stop()
  }

  data <- list()
  data[["segs"]] <- load_segmentations(samples)
  data[["snps"]] <- load_snps(samples)
  data[["sample_data"]] <- samples
  class(data) <- "RPhaseInputData"

  data
}

# helper functions -----------------------
load_segmentations <- function(samples, input_format) {
  print(samples)
  if (missing(input_format)) {
    input_format <- guess_segs_format(samples[1, "segmentation"])
  }
  message("Input format for segmentations: ", input_format)

  snps <- list()

  if (input_format == "sequenza") {
    snps <- load_segs_sequenza(samples)
  } else if (input_format == "rphase") {
    snps <- load_segs_rphase(samples)
  } else {
    stop(paste0("Format not recognized: ", input_format))
  }

  snps
}

guess_segs_format <- function(filename) {
  if (grepl("_segments.txt", filename, ignore.case = FALSE, fixed = TRUE)) {
    return("sequenza")
  } else if (grepl(".rphase", filename, ignore.case = FALSE, fixed = TRUE)) {
    return("rphase")
  } else {
    stop("Segmentations: Input format unknown, and could not be guessed.")
  }
}


load_snps <- function(samples, input_format) {
  if (missing(input_format)) {
    input_format <- guess_snps_format(samples[1, "snps"])
  }
  message("Input format for SNPs: ", input_format)

  snps <- list()

  if (input_format == "seqz") {
    snps <- load_snps_seqz(samples)
  } else if (input_format == "rphase") {
    snps <- load_snps_rphase(samples)
  } else {
    stop(paste0("Format not recognized: ", input_format))
  }

  snps
}

guess_snps_format <- function(filename) {
  if (grepl(".seqz", filename, ignore.case = FALSE, fixed = TRUE)) {
    return("seqz")
  } else if (grepl(".rphase", filename, ignore.case = FALSE, fixed = TRUE)) {
    return("rphase")
  } else {
    stop("SNPs: Input format unknown, and could not be guessed.")
  }
}
