#' Calculate the mean logr and baf modes for all segments
#'
#' @param seg segmentation for a single sample
#' @param snps SNP data for the matching sample
#' @param min_hz_snps minimum number of snps to use when trying to fit mixture
#'   model. If less than this number then just return the mean mirrored BAF.
#' @param variance_threshold minimum variance in BAF values to use mixture
#' modeling to estimate BAF modes
#' @return GRanges segmentation object with mean_logr and mean_baf metadata
#'   added
#' @import mclust
per_segment_baf_logr <- function(seg, snps, min_hz_snps = 3, variance_threshold = 1e-5) {
  ov <- findOverlaps(seg, snps)

  mcols(seg)[, "mean_logr"] <- NA
  mcols(seg)[, "mean_baf"] <- NA

  for (seg_idx in seq_len(length(seg))) {
    logdebug(paste("Calculating baf and logr for segment:", seg_idx, "/", length(seg)))
    seg_snps <- snps[subjectHits(ov)[queryHits(ov) == seg_idx]]

    # logr
    mcols(seg[seg_idx])$mean_logr <- mean(seg_snps$logr, na.rm = TRUE)

    # baf
    het_snps <- seg_snps[seg_snps$germline_zygosity == "het"]
    if (length(het_snps) < 1) {
      # TODO: what do we do when there are no SNPs to call BAF from? Default to
      # 0.5 for now
      logdebug("Zero heterozygous snps in a region so we are defaulting that region to BAF = 0.5")
      mcols(seg[seg_idx])$mean_baf <- 0.5
    } else if (length(het_snps) < min_hz_snps || var(mcols(het_snps)$baf) <= variance_threshold) {
      # Below minimum number of heterozygous snps in a region so we are simply
      # taking mean mirrored BAF value
      # Also Mclust fails when you give it data with 0 variance, so we set a
      # threshold on that directly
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

#' Calculate mirrored BAF for one or more BAF values
#'
#' @param baf one or more numeric values
#' @return BAFs mirrored around 0.5, output is between 0.5 - 1.0
mirror_baf <- function(baf) {
  0.5 + abs(0.5 - baf)
}

#' Convert "cn_major" and "cn_minor" to "cn_a" and "cn_b"
#'
#' @param segs GRanges with cn_major and cn_minor metadata columns
#' @return GRanges object with cn_major renamed to cn_a, and cn_minor to cn_a
major_to_ab <- function(segs) {

  if ("cn_major" %in% colnames(mcols(segs))) {
    mcols(segs)$cn_a <- mcols(segs)$cn_major
    mcols(segs)$cn_major <- NULL
  }

  if ("cn_minor" %in% colnames(mcols(segs))) {
    mcols(segs)$cn_b <- mcols(segs)$cn_minor
    mcols(segs)$cn_minor <- NULL
  }

  segs

}


wilcox_test_with_error_handling <- function(x, y = NULL,
            alternative = c("two.sided", "less", "greater"),
            mu = 0, paired = FALSE, exact = FALSE, correct = TRUE,
            conf.int = FALSE, conf.level = 0.95, errors.not.permitted="")
             {
    test.results <- tryCatch({

      test.results <- wilcox.test(x = x,
                                  y = y,
                                  alternative = alternative,
                                  mu = mu,
                                  paired = paired,
                                  exact = exact,
                                  correct = correct,
                                  conf.int = conf.int,
                                  conf.level = conf.level)

      if ( is.na(test.results[["p.value"]]) | is.nan(test.results[["p.value"]])) {

        test.results[["stat"]] <- 1
        test.results[["conf.int"]] <- c(NA, NA)
        test.results[["p.value"]] <- 1
        test.results[["p.val"]] <- 1

      }
      
      return(test.results)

      },
       error = function(err) {
          message(err)
          write(paste(err$message, "\n"), stderr())
          write("\n", stderr())
          if(grepl("NULL", err$message) & "NULL" %in% errors.not.permitted){
            stop("t.test ERROR with a NULL")
          } else if (grepl("enough", err$message) & "enough" %in% errors.not.permitted){
            stop("t.test ERROR with not enough")
          } else if (grepl("constant", err$message) & "constant" %in% errors.not.permitted){
            stop("t.test ERROR with constant data")
          } else if(grepl("enough|constant|NULL", err$message) & "other" %in% errors.not.permitted){
            stop(err$message)
          }
          # cat("\n")
          # paste("Input for wilcox test")
          # print("x")
          # print(x)
          # print("y")
          # print(y)
          # print("mu")
          # print(mu)
          # print("paired")
          # print(paired)
          # print("conf.level")
          # print(conf.level)
          test.results <- list()
          test.results[["stat"]] <- 1
          test.results[["conf.int"]] <- c(NA, NA)
          test.results[["p.val"]] <- 1
          return(test.results)
        })

        if (is.na(test.results$p.val)) {

            test.results$p.val <- 1
        }

        return(test.results)
}#end wilcoxTestWithErrorHandling
  



#
t_test_with_error_handling <- function(x, y = NULL, alternative = c("two.sided", "less", "greater"),
                                   mu = 0, paired = FALSE, var.equal = FALSE, conf.level = 0.95, errors.not.permitted=""){
  
  test.results <- tryCatch({
    test.results <- t.test(x = x, y = y, alternative = alternative, mu = mu, paired = paired, var.equal = var.equal, conf.level = conf.level)

    if ( is.na(test.results[["p.value"]]) | is.nan(test.results[["p.value"]])) {

      test.results[["stat"]] <- 1
      test.results[["conf.int"]] <- c(NA, NA)
      test.results[["p.value"]] <- 1
      test.results[["p.val"]] <- 1

    }
    return(test.results)

    },
    error = function(err) {
      message(err)
      write(paste(err$message, "\n"), stderr())
      write("\n", stderr())
      if(grepl("NULL", err$message) & "NULL"%in% errors.not.permitted){
        stop("t.test ERROR with a NULL")
      } else if (grepl("enough", err$message) & "enough"%in% errors.not.permitted){
        stop("t.test ERROR with not enough")
      } else if (grepl("constant", err$message) & "constant" %in% errors.not.permitted){
        stop("t.test ERROR with constant data")
      } else if(grepl("enough|constant|NULL", err$message) & "other" %in% errors.not.permitted){
        stop(err$message)
      }
      # cat("\n")
      # paste("Input for t test")
      # print("x")
      # print(x)
      # print("y")
      # print(y)
      # print("mu")
      # print(mu)
      # print("paired")
      # print(paired)
      # print("conf.level")
      # print(conf.level)
      test.results <- list()
      test.results[["stat"]] <- 1
      test.results[["conf.int"]] <- c(NA, NA)
      test.results[["p.value"]] <- 1
      test.results[["p.val"]] <- 1
      return(test.results)
    })
  return(test.results)
}



