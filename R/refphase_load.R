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
#' @param segs_format File format of the segmentation data (options: "sequenza", "refphase")
#' @param snps_format File format of the SNP data (options: "seqz", "ascat", "refphase")
#' @param verbosity Verbosity of logging output (possible values: DEBUG, INFO, WARN, ERROR) default = INFO
#' @return RefphaseInput object
#' @export
refphase_load <- function(samples, segs_format, snps_format, verbosity = "INFO") {
  setLevel(verbosity)

  validate_sample_data(samples)

  rownames(samples) <- samples$sample_id

  data <- list()
  data$segs <- load_segmentations(samples, input_format = segs_format)
  data$snps <- load_snps(samples, snps_format)
  data$sample_data <- samples

  data$segs <- GenomicRanges::GRangesList(data$segs)
  names(data$snps) <- samples$sample_id
  names(data$segs) <- samples$sample_id
  GenomeInfoDb::seqlevelsStyle(data$segs) <- "NCBI"
  for (sample in samples$sample_id) {
    GenomeInfoDb::seqlevelsStyle(data$snps[[sample]]) <- "NCBI"
  }

  class(data) <- "RefphaseInput"

  data
}

# helper functions -----------------------
load_segmentations <- function(samples, input_format) {
  if (missing(input_format)) {
    input_format <- guess_segs_format(samples[1, "segmentation"])
  }
  logdebug(paste("Input format for segmentations:", input_format))

  segs <- list()

  if (input_format == "sequenza") {
    segs <- load_segs_sequenza(samples)
  } else if (input_format == "refphase") {
    segs <- load_segs_refphase(samples)
  } else if (input_format == "fst") {
    segs <- load_segs_refphase(samples, "fst")
  } else {
    stop(paste("Segmentations: Format not recognized:", input_format))
  }

  segs
}

guess_segs_format <- function(filename) {
  if (grepl("_segments.txt", filename, ignore.case = FALSE, fixed = TRUE)) {
    return("sequenza")
  } else if (grepl("refphase_segs", filename, ignore.case = FALSE, fixed = TRUE)) {
    return("refphase")
  } else if (grepl("segments.fst", filename, ignore.case = FALSE, fixed = TRUE)) {
    return("fst")
  } else {
    stop("Segmentations: Input format unknown, and could not be guessed.")
  }
}


load_snps <- function(samples, input_format) {
  if (missing(input_format)) {
    input_format <- guess_snps_format(samples[1, "snps"])
  }
  logdebug(paste("Input format for SNPs:", input_format))

  snps <- list()

  if (input_format == "seqz") {
    snps <- load_snps_seqz(samples)
  } else if (input_format == "ascat") {
    snps <- load_snps_ascat(samples)
  } else if (input_format == "refphase") {
    snps <- load_snps_refphase(samples)
  } else {
    stop(paste0("SNPs: Format not recognized: ", input_format))
  }

  snps
}

guess_snps_format <- function(filename) {
  if (grepl(".seqz", filename, ignore.case = FALSE, fixed = TRUE)) {
    return("seqz")
  } else if (grepl(".ascat.bc.", filename, ignore.case = FALSE, fixed = TRUE)) {
    return("ascat")
  } else if (grepl("refphase_snps", filename, ignore.case = FALSE, fixed = TRUE)) {
    return("refphase")
  } else {
    stop("SNPs: Input format unknown, and could not be guessed.")
  }
}
