#' Convert "chr1"-style chromosome names to integers
#'
#' chr1 -> 1, ..., chrX -> 23, chrY -> 24
#' @param chrom a vector of chr1-style chromosome names
#' @return an integer vector of chromosome numbers of the same length as chrom
chrom2integer <- function(chrom) {
  return(as.integer(gsub("Y", "24",
    gsub("X", "23",
      gsub("chr", "", chrom, fixed = TRUE),
      fixed = TRUE
    ),
    fixed = TRUE
  )))
}


#' Calculate the mean logr and baf modes for all segments
#'
#' @param seg segmentation for a single sample
#' @param snps SNP data for the matching sample
#' @import mclust
per_segment_baf_logr <- function(seg, snps) {
  ov <- findOverlaps(seg, snps)

  mcols(seg)[, "mean_logr"] <- NA
  mcols(seg)[, "mean_baf"] <- NA

  for (seg_idx in seq_len(length(seg))) {
    seg_snps <- snps[subjectHits(ov)[queryHits(ov) == seg_idx]]

    # logr
    mcols(seg[seg_idx])$mean_logr <- mean(seg_snps$logr, na.rm = TRUE)

    # baf
    mc <- Mclust(seg_snps$baf[seg_snps$germline_zygosity == "het"], 1:2)
    mean_baf <- 1 - mc$parameters$mean[[1]]
    mcols(seg[seg_idx])$mean_baf <- mean_baf
  }

  seg
}
