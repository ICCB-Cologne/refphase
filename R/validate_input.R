#' Validate all input
validate_input <- function(exp) {
  stopifnot(inherits(exp, "RPhaseInputData"))
  stopifnot(all(c("sample_data", "segs", "snps") %in% names(exp)))

  validate_sample_data(exp$sample_data)
  validate_segs(exp$segs)
  validate_snps(exp$snps)

  # Ensure that chromosome names match between snps and segmentations

  message("Input validation passed.")
  invisible(TRUE)
}

validate_sample_data <- function(samples) {
  stopifnot(inherits(samples, "data.frame"))

  required_columns <- c("sample_id", "segmentation", "snps")
  stopifnot(all(required_columns %in% colnames(samples)))

  #required_columns <- c("sample_id", "segmentation", "snps")
  #optional_columns <- c("ploidy", "purity")
  #if (!all(required_columns %in% colnames(samples))) {
  #  message("Missing columns in sample table:")
  #  message("expected: ", paste(required_columns, sep = ", "))
  #  message("found: ", paste(colnames(samples), sep = ", "))
  #  stop()
  #}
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
  stopifnot(inherits(snps, "GRangesList"))

  required_metadata <- c("baf", "logr", "germline_zygosity")
  for (i in seq_along(snps)) {
    snp <- snps[[i]]
    stopifnot(all(required_metadata %in% colnames(mcols(snp))))
    stopifnot(all(!is.na(mcols(snp)[, c("logr", "germline_zygosity")])))
  }
}
