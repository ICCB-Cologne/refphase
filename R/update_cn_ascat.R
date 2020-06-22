#' Update copy number in a region using the ASCAT copy number formula
#'
#' @param sample_idx Index of the sample whose copy number we are re-estimating
#' @param seg_idx Index of the segment whose copy number we are re-estimating
#' @param segs Segmentations for all samples
#' @param snps SNP data for all samples
#' @param samples Sample data including ploidy and purity
#' @param has_dip a logical scalar. Is the BAF bimodal. Currently not used in
#'   this function.
#' @return Two numeric valuesl. A copy number for each allele, the first CN is
#'   for allele a and the second for allele b.
update_cn_ascatraw <- function(sample_idx, seg_idx, segs, snps, samples, has_dip) {
  samp_snps <- snps[[sample_idx]]
  seg_to_correct <- segs[[sample_idx]][seg_idx]

  # Initialize default shift and scale
  logr_shift <- 0
  logr_scale <- 1

  if (!is.null(attr(samp_snps, "logr_shift"))) {
    logr_shift <- attr(samp_snps, "logr_shift")
  }

  if (!is.null(attr(samp_snps, "logr_scale"))) {
    logr_scale <- attr(samp_snps, "logr_scale")
  }

  ov2 <- findOverlaps(seg_to_correct, samp_snps)
  mean_logr <- mean(mcols(samp_snps[subjectHits(ov2)])$logr, na.rm = TRUE)

  tmp <- mcols(seg_to_correct)[1, c("cn_a", "cn_b")]
  cn_orig <- c(tmp$cn_a, tmp$cn_b)

  baf_a <- mean(mcols(samp_snps[subjectHits(ov2)])$baf[mcols(samp_snps[subjectHits(ov2)])$phasing == "a"], na.rm = TRUE)
  baf_b <- mean(mcols(samp_snps[subjectHits(ov2)])$baf[mcols(samp_snps[subjectHits(ov2)])$phasing == "b"], na.rm = TRUE)

  # If there is only one possible copy number, we return it immediately
  if (any(is.nan(c(baf_a, baf_b, mean_logr)))) {
    message("NaN found, returning existing copy number")
    tmp <- mcols(seg_to_correct)[1, c("cn_a", "cn_b")]
    return(c(tmp$cn_a, tmp$cn_b))
  }

  cn_a <- estimate_cn_ascat(baf_a, logr_shift + (mean_logr * logr_scale), samples[, "purity"], samples[, "ploidy"])
  cn_b <- estimate_cn_ascat(baf_b, logr_shift + (mean_logr * logr_scale), samples[, "purity"], samples[, "ploidy"])

  cn <- c(cn_a, cn_b)

  if (any(is.na(cn))) {
    return(cn_orig)
  }

  cn
}


#' Wrapper around ASCAT CN estimation, but returning integer copy numbers
#' (rounded from the raw ASCAT copy numbers)
#'
#' @inheritParams update_cn_ascatraw
#' @param ... all parameters are passed on to update_cn_ascatraw
#' @return Integer copy numbers as extimated using the ASCAT formula. Two
#'   values, the first for allele a and the second allele b.
update_cn_ascat <- function(...) {
  round(update_cn_ascatraw(...))
}


#' Estimate the copy number in a region using the same formula as ASCAT
#'
#' @param baf Mean baf in the region
#' @param logr Mean logr in the region
#' @param purity Purity estimation
#' @param ploidy Average ploidy estimation
#' @param logr_compaction supposedly 1.0 for sequencing, 0.55 for Illumina 109K microarrays
#' @return a numeric scalar. A single real number copy number (not necessarily an integer).
estimate_cn_ascat <- function(baf, logr, purity, ploidy, logr_compaction = 1.0) {
  cn <- (purity - 1 + baf * 2^(logr / logr_compaction) * ((1 - purity) * 2 + purity * ploidy)) / purity
  return(cn)
}
