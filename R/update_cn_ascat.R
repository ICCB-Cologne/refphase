#' Estimate the copy number in a region using the same formula as ASCAT
#'
#'   nA <- (rho - 1 - (s[, "b"] - 1) * 2^(s[, "r"] / gamma) * ((1 - rho) * 2 + rho * psi)) / rho
#'   nB <- (rho - 1 + s[, "b"] * 2^(s[, "r"] / gamma) * ((1 - rho) * 2 + rho * psi)) / rho
#'
#' @param baf Mean BAF in the region
#' @param logr Mean logR in the region
#' @param purity Purity estimation
#' @param ploidy Average ploidy estimation
#' @param logr_compaction supposedly 1.0 for sequencing, 0.55 for Illumina 109K microarrays
estimate_cn_ascat <- function(baf_a, baf_b, logr, purity, ploidy, logr_compaction = 1.0) {

    cn_a <- (purity - 1 + baf_a * 2^(logr / logr_compaction) * ((1 - purity) * 2 + purity * ploidy)) / purity
    cn_b <- (purity - 1 + baf_b * 2^(logr / logr_compaction) * ((1 - purity) * 2 + purity * ploidy)) / purity

    message("ASCAT: CN A=", cn_a, " CN B=", cn_b, " rounded: CN A=", round(cn_a), " CN B=", round(cn_b), " purity=", purity, " ploidy=", ploidy)

    #ploidy <- sum((nA + nB) * s[, "length"]) / sum(s[, "length"])
    return(c(cn_a, cn_b))
}
