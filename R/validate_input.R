#' Validate all input
validate_input <- function(exp) {
  stopifnot(inherits(exp, "RPhaseInputData"))
  stopifnot(all(c("sample_data", "segs", "snps") %in% names(exp)))

  validate_sample_data(exp$sample_data)
  validate_segs(exp$segs)
  validate_snps(exp$snps)

  # Make sure the same samples are present in all objects, in the same order
  sample_ids <- exp$sample_data$sample_id
  stopifnot(identical(sample_ids, names(exp$snps)))
  stopifnot(identical(sample_ids, names(exp$segs)))

  # Ensure that chromosome names match between snps and segmentations,
  # specifically that every chromosome present in the segmentation is present
  # in the SNP data
  for (i in seq_along(exp$snps)) {
    message("Segmentation names: ", seqlevels(exp$segs))
    message("SNP names: ", seqlevels(exp$snps[[i]]))
    stopifnot(all(seqlevels(exp$segs) %in% seqlevels(exp$snps[[i]])))
  }

  message("Input validation passed.")
  invisible(TRUE)
}

validate_sample_data <- function(samples) {
  stopifnot(inherits(samples, "data.frame"))

  required_columns <- c("sample_id", "segmentation", "snps", "purity", "ploidy")
  stopifnot(all(required_columns %in% colnames(samples)))
}

validate_segs <- function(segs) {
  stopifnot(inherits(segs, "GRangesList"))

  required_metadata <- c("cn_major", "cn_minor")
  for (i in seq_along(segs)) {
    seg <- segs[[i]]
    stopifnot(all(required_metadata %in% colnames(mcols(seg))))
    stopifnot(all(!is.na(mcols(seg)[, required_metadata])))
  }
}

validate_snps <- function(snps) {
  stopifnot(inherits(snps, "list"))

  required_metadata <- c("baf", "logr", "germline_zygosity")
  for (i in seq_along(snps)) {
    snp <- snps[[i]]
    stopifnot(inherits(snp, "GRanges"))
    stopifnot(all(required_metadata %in% colnames(mcols(snp))))
    stopifnot(all(!is.na(mcols(snp)[, c("logr", "germline_zygosity")])))
  }
}
