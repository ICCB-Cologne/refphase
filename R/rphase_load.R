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
  #required_columns <- c("sample_id", "segmentation", "snps", "purity", "ploidy")
  required_columns <- c("sample_id", "segmentation", "snps")
  #if (!all(c("sample_id", "segmentation", "snps", "purity", "ploidy") %in% colnames(samples))) {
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

#' Load segmentations into a GRangesList object
#' @param samples Sample information containing sample_id and segmentation path
#' @return GRangesList object containing input segmentations with copy numbers
#' as metadata (columns = major, minor)
load_segmentations <- function(samples) {
  segs_list <- list()

  for (i in seq_len(nrow(samples))) {
    sample_id <- samples$sample_id[[i]]
    segments <- utils::read.delim(samples[i, "segmentation"])
    segments$chromosome <- chrom2integer(segments$chromosome)
    segs_list[[sample_id]] <- GenomicRanges::makeGRangesFromDataFrame(segments,
      keep.extra.columns = TRUE,
      ignore.strand = TRUE,
      start.field = c("start", "startpos", "start.pos"),
      end.field = c("end", "endpos", "end.pos"),
      starts.in.df.are.0based = FALSE
    )
  }

  GenomicRanges::GRangesList(segs_list)
}

load_snps <- function(samples, input_format) {
  if (missing(input_format)) {
    input_format <- guess_snps_format(samples[1, "snps"])
  }
  message("input_format:", input_format)

  snps <- list()

  if (input_format == "seqz") {
    snps <- load_snps_seqz(samples)
  } else {
    stop(paste0("Format not recognized: ", input_format))
  }

  snps
}

guess_snps_format <- function(filename) {
  if (grepl(".seqz", filename, ignore.case = FALSE, fixed = TRUE)) {
    return("seqz")
  } else {
    stop("Input format unknown, and could not be guessed.")
  }
}
