#' Load data for all samples (segmentations, logR and BAF)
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
  data <- list()
  data[["segs"]] <- load_segmentations(samples)
  data[["snps"]] <- load_snps(samples)
  data[["sample_data"]] <- samples
  names(data) <- samples$sample_id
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

  for (i in samples) {
    sample_id <- samples$sample_id[[i]]
    segments <- utils::read.delim(samples[i, "segs"])
    segs_list[[sample_id]] <- GenomicRanges::makeGRangesFromDataFrame(segments,
      keep.extra.columns = TRUE,
      ignore.strand = TRUE,
      start.field = c("start", "startpos"),
      end.field = c("end", "endpos"),
      starts.in.df.are.0based = FALSE)
  }

  GenomicRanges::GRangesList(segs_list)
}

load_snps <- function(samples, format) {
  if (!exists(format)) {
    format <- guess_snps_format(samples[1, "snps"])
  }

  snps <- list()

  if (format == "seqz") {
    snps <- load_snps_seqz(samples)
  } else {
    stop(paste0("Format not recognized: ", format))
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
