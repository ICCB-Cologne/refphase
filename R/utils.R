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
per_segment_baf_logr <- function(seg, snps, min_hz_snps = 3) {
  ov <- findOverlaps(seg, snps)

  mcols(seg)[, "mean_logr"] <- NA
  mcols(seg)[, "mean_baf"] <- NA

  for (seg_idx in seq_len(length(seg))) {
    seg_snps <- snps[subjectHits(ov)[queryHits(ov) == seg_idx]]

    # logr
    mcols(seg[seg_idx])$mean_logr <- mean(seg_snps$logr, na.rm = TRUE)

    # baf
    het_snps <- seg_snps[seg_snps$germline_zygosity == "het"]
    if (length(het_snps) < 1) {
      # TODO: what do we do when there are no SNPs to call BAF from? Default to
      # 0.5 for now
      message("Zero heterozygous snps in a region so we are defaulting that region to BAF = 0.5")
      mcols(seg[seg_idx])$mean_baf <- 0.5
    } else if (length(het_snps) < min_hz_snps) {
      # Below minimum number of heterozygous snps in a region so we are simply
      # taking mean mirrored BAF value
      mcols(seg[seg_idx])$mean_baf <- mean(mirror_baf(mcols(het_snps)$baf))
    } else {
      mc <- Mclust(mcols(het_snps)$baf, 1:2, verbose = FALSE)
      if (length(mc$parameters$pro) == 1) {
        # BAF values seem to be unimodal (no allelic imbalance)
        mcols(seg[seg_idx])$mean_baf <- mirror_baf(mc$parameters$mean[[1]])
      } else {
        # We deal carefully with the case where there is apparent bimodality.
        # Specifically we remove any cases that do not have a large mixing
        # proportion (> 35%).
        minimum_proportion <- 0.35
        mirror_mean <- mirror_baf(mc$parameters$mean)
        large_proportion <- mc$parameters$pro > minimum_proportion
        mcols(seg[seg_idx])$mean_baf <- mean(mirror_mean[large_proportion])
      }
    }
  }

  seg
}

mirror_baf <- function(baf) {
  0.5 + abs(0.5 - baf)
}
