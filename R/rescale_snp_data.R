#' Adjust BAF values so that the mean is ~0.5 and range is 0.0-1.0
#'
#' Mapping bias can cause the
#'
#' @param exper RPhaseInputData object as created by refphase_load()
#' @return RPhaseInputData object with BAF data scaled
#' @export
#' @importFrom diptest dip
center_baf <- function(exper) {
  samples <- exper$sample_data
  segs <- exper$segs
  snps <- exper$snps

  for (sample_name in samples$sample_id) {
    seg <- segs[[sample_name]]
    snp <- snps[[sample_name]]

    # -- BAF --
    # Rescale BAF so that the mean is at 0.5 (deals with reference bias), but
    # the range is still between 0.0 and 1.0
    mean_baf <- mean(snp$baf[snp$germline_zygosity == "het"], na.rm = TRUE)
    scaling_factor <- 0.5 / mean_baf
    baf <- snp$baf

    baf <- baf * scaling_factor
    baf_idx <- which(baf > 0.5)
    max_baf <- max(baf[baf_idx] - 0.5, na.rm = TRUE)
    new_scale <- 0.5 / max_baf
    baf[baf_idx] <- ((baf[baf_idx] - 0.5) * new_scale) + 0.5
    exper$snps[[sample_name]]$baf <- baf
  }

  exper
}


#' Adjust SNP logr values to match what is expected by ASCAT copy number
#' formulas
#'
#' @param exper RPhaseInputData object as returned by refphase_load()
#' @returns RPhaseInput object with fit shift and scale parameters added to
#' snps attributes, to be later used by ascat copy number prediction method
#' @export
#' @importFrom mclust Mclust
#' @importFrom stats optim
fit_logr_to_ascat <- function(exper) {
  sample_data <- exper$sample_data
  sample_names <- sample_data[, "sample_id"]

  for (sample_idx in seq_along(sample_names)) {
    snps <- exper$snps[[sample_idx]]
    segs <- exper$segs[[sample_idx]]
    sample_name <- names(exper$snps)[[sample_idx]]

    purity <- sample_data[sample_idx, "purity"]
    ploidy <- sample_data[sample_idx, "ploidy"]

    refphase_data <- NULL
    for (seg_idx in seq_len(length(segs))) {
      seg_snps <- subsetByOverlaps(snps, segs[seg_idx])
      mean_logr <- mean(seg_snps$logr, na.rm = TRUE)

      if (sum(seg_snps$germline_zygosity == "het") > 100) {
        mc <- mclust::Mclust(seg_snps$baf[seg_snps$germline_zygosity == "het"], 1:2, verbose = FALSE)
        mean_baf <- 1 - mc$parameters$mean[[1]]
        refphase_data <- rbind(refphase_data, data.frame(baf = mean_baf, logr = mean_logr, cn_a = segs[seg_idx]$cn_major, cn_b = segs[seg_idx]$cn_minor))
      }
    }

    optim_results <- optim(list(c0 = 0, c1 = 1), ascatoptim, baf = refphase_data$baf, logr = refphase_data$logr, cn_a = refphase_data$cn_a, cn_b = refphase_data$cn_b, purity = purity, ploidy = ploidy)

    attr(exper$snps[[sample_idx]], "logr_shift") <- optim_results$par[["c0"]]
    attr(exper$snps[[sample_idx]], "logr_scale") <- optim_results$par[["c1"]]

    logdebug(paste(sample_name, " shift=", optim_results$par[["c0"]], " scale=", optim_results$par[["c1"]]))
  }

  exper
}

#' Tiny function used for optimizing logr data fit to what ascat expects
#'
#' @param params list with two values, c0 = shift and c1 = scale
#' @param baf mean baf in the region
#' @param logr mean logr in the region
#' @param cn_a copy number from input segmentation (= cn_major)
#' @param cn_b copy number from input segmentation (= cn_minor)
#' @param purity purity from input sample data table
#' @param ploidy ploidy from input sample data table
#' @return a numeric scalar. Distance between input copy numbers and those
#'   predicted by the ASCAT formula
ascatoptim <- function(params, baf, logr, cn_a, cn_b, purity, ploidy) {
  cn_orig <- data.frame(cn_a, cn_b)

  logr <- params[["c0"]] + (params[["c1"]] * logr)
  ascat_cn_a <- estimate_cn_ascat(baf, logr, purity, ploidy)
  ascat_cn_b <- estimate_cn_ascat(1.0 - baf, logr, purity, ploidy)
  cn_ascat <- data.frame(ascat_cn_a, ascat_cn_b)

  x <- cn_orig - cn_ascat
  d <- sum(x[, 1]^2 + x[, 2]^2)
  d
}

