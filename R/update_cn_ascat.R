update_cn_ascatraw <- function(seg_to_correct, has_ai, samp_segs, samp_snps, samples) {
  ov2 <- findOverlaps(seg_to_correct, samp_snps)
  mean_logr <- mean(mcols(samp_snps[subjectHits(ov2)])$logr, na.rm = TRUE)

  tmp <- mcols(seg_to_correct)[1, c("cn_a", "cn_b")]
  cn_orig <- c(tmp$cn_a, tmp$cn_b)

  if (isTRUE(has_ai)) {
    baf_a <- mean(mcols(samp_snps[subjectHits(ov2)])$baf[mcols(samp_snps[subjectHits(ov2)])$phasing == "a"], na.rm = TRUE)
    baf_b <- mean(mcols(samp_snps[subjectHits(ov2)])$baf[mcols(samp_snps[subjectHits(ov2)])$phasing == "b"], na.rm = TRUE)

    # If there is only one possible copy number, we return it immediately
    if (any(is.nan(c(baf_a, baf_b, mean_logr)))) {
      message("NaN found, returning existing copy number")
      tmp <- mcols(seg_to_correct)[1, c("cn_a", "cn_b")]
      return(c(tmp$cn_a, tmp$cn_b))
    }

    cn_a <- estimate_cn_ascat(baf_a, mean_logr, samples[, "purity"], samples[, "ploidy"])
    cn_b <- estimate_cn_ascat(baf_b, mean_logr, samples[, "purity"], samples[, "ploidy"])

    cn <- c(cn_a, cn_b)
  } else {
    # baf <- mean(mcols(samp_snps[subjectHits(ov2)])$baf, na.rm = TRUE)
    baf <- 0.5

    # If there is only one possible copy number, we return it immediately
    if (any(is.nan(c(baf, mean_logr)))) {
      message("NaN found, returning existing copy number")
      tmp <- mcols(seg_to_correct)[1, c("cn_a", "cn_b")]
      return(c(tmp$cn_a, tmp$cn_b))
    }

    cn_both <- estimate_cn_ascat(baf, mean_logr, samples[, "purity"], samples[, "ploidy"])
    cn <- c(cn_both, cn_both)
  }

  if (any(is.na(cn))) {
    return(cn_orig)
  }

  cn
}


#' Wrapper around ASCAT CN estimation, but returning integer copy numbers
#' (rounded from the raw ASCAT copy numbers)
update_cn_ascat <- function(...) {
  return(round(update_cn_ascatraw(...)))
}


#' Estimate the copy number in a region using the same formula as ASCAT
#'
#'   nA <- (rho - 1 - (s[, "b"] - 1) * 2^(s[, "r"] / gamma) * ((1 - rho) * 2 + rho * psi)) / rho
#'   nB <- (rho - 1 + s[, "b"] * 2^(s[, "r"] / gamma) * ((1 - rho) * 2 + rho * psi)) / rho
#'
#' @param baf_a Mean BAF of the A allele in the region
#' @param baf_b Mean BAF of the B allele in the region
#' @param logr Mean logR in the region
#' @param purity Purity estimation
#' @param ploidy Average ploidy estimation
#' @param logr_compaction supposedly 1.0 for sequencing, 0.55 for Illumina 109K microarrays
estimate_cn_ascat <- function(baf, logr, purity, ploidy, logr_compaction = 1.0) {
  cn <- (purity - 1 + baf * 2^(logr / logr_compaction) * ((1 - purity) * 2 + purity * ploidy)) / purity
  #  cn_b <- (purity - 1 + baf_b * 2^(logr / logr_compaction) * ((1 - purity) * 2 + purity * ploidy)) / purity

  # message("ASCAT: CN A=", cn_a, " CN B=", cn_b, " rounded: CN A=", round(cn_a), " CN B=", round(cn_b), " purity=", purity, " ploidy=", ploidy)

  # return(c(cn_a, cn_b))
  return(cn)
}
