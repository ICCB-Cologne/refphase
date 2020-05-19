#' Shift and scale logR values to fit expected values by the ASCAT formulas
#'
#' @param samples Sample data table with sample IDs, purity and ploidy
#' @param segs A copy number segmentation with major and minor copy numbers
#' @param snps SNP data including logR
#' @return SNP data with logR values scaled
#' @export
rescale_logr <- function(samples, segs, snps) {
  for (sample_name in samples$sample_id) {
    seg <- segs[[sample_name]]
    snp <- snps[[sample_name]]

    # Shift 1-1 segments to 0
    seg_cn2 <- seg[seg$cn_major + seg$cn_minor == 2]
    if (length(seg_cn2) < 1) {
      next
    }

    snp_cn2 <- subsetByOverlaps(snp, seg_cn2)
    cn2_mean_logr <- mean(mcols(snp_cn2)$logr)
    message(sample_name, "logr", cn2_mean_logr)
    snps[[sample_name]]$logr <- snps[[sample_name]]$logr - cn2_mean_logr
  }
  snps
}
