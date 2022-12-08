#' Validate all input
#'
#' @param refphase_input An RefphaseInput object containing the experiment to
#'   validate. Includes segmentations and SNP data to validate.
#' @return invisbly return TRUE if validation passes
#' @importFrom GenomeInfoDb seqlevels
#'
validate_input <- function(refphase_input, do_hash = TRUE) {
  stopifnot(inherits(refphase_input, "RefphaseInput"))
  stopifnot(all(c("sample_data", "segs", "snps") %in% names(refphase_input)))

  validate_sample_data(refphase_input$sample_data)
  validate_segs(refphase_input$segs)
  validate_snps(refphase_input$snps)

  # Make sure the same samples are present in all objects, in the same order
  sample_ids <- as.character(refphase_input$sample_data$sample_id)
  stopifnot(identical(sample_ids, names(refphase_input$snps)))
  stopifnot(identical(sample_ids, names(refphase_input$segs)))

  # Ensure that chromosome names match between snps and segmentations,
  # specifically that every chromosome present in the segmentation is present
  # in the SNP data
  for (i in seq_along(refphase_input$snps)) {
    stopifnot(all(seqlevels(refphase_input$segs) %in% seqlevels(refphase_input$snps[[i]])))
  }

  if (do_hash) {
    hash <- digest::digest(refphase_input, "md5", serialize = TRUE)
  } else {
    hash <- NULL
  }
  return(hash)
}

#' Validate data about each sample
#'
#' @param samples data.frame describing the samples in the experiment
#' @return nothing
validate_sample_data <- function(samples) {
  stopifnot(inherits(samples, "data.frame"))

  required_columns <- c("sample_id", "segmentation", "snps", "purity", "ploidy")
  stopifnot(all(required_columns %in% colnames(samples)))
}

#' Validate segmentations
#'
#' @param segs GRangesList, with a set of ranges per sample
#' @return nothing
validate_segs <- function(segs) {
  stopifnot(inherits(segs, "GRangesList"))

  required_metadata <- c("cn_major", "cn_minor")
  for (i in seq_along(segs)) {
    seg <- segs[[i]]
    stopifnot(all(required_metadata %in% colnames(mcols(seg))))
    stopifnot(all(!is.na(mcols(seg)[, required_metadata])))
  }
}

#' Validate SNP data
#'
#' @param snps list of GPos objects, one per sample
#' @return nothing
validate_snps <- function(snps) {
  stopifnot(inherits(snps, "GRangesList"))

  required_metadata <- c("baf", "logr", "germline_zygosity")
  for (i in seq_along(snps)) {
    snp <- snps[[i]]
    stopifnot(inherits(snp, "GRanges"))
    stopifnot(all(required_metadata %in% colnames(mcols(snp))))
    stopifnot(all(!is.na(mcols(snp)[, c("logr", "germline_zygosity")])))
  }
}
