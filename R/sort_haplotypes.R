#' Sort haplotypes a and b per chromosome such that on average cn_a > cn_b
#'
#' This function loops over all chromosomes, calculates the fraction where
#' cn_a > cn_b (summed over all samples) and flips haplotypes a and b if
#' less than half of the chromosome has cn_a > cn_b.
#' Note that this is purely cosmetic as the assignment to haplotype a and b
#' are only meaningful by comparison and not by themselves. This function does
#' however create more uniformly looking copy-number profiles.
#'
#' @param segs GRangesList Phased segments
#' @return List with two entries: GRangesList object with updated copy-numbers
#' and List with updated SNPs
#' @export
#' @import GenomicRanges
#' @importFrom logging logdebug
sort_haplotypes <- function(segs, snps) {

  samples <- names(segs)
  for (chrom in unique(seqnames(segs[[1]]))) {
    logging::logdebug(paste0("Checking for sorting haplotypes for chromosome ", chrom))
    chrom_segs <- segs[chrom_segs_ind <- GenomicRanges::seqnames(segs) == chrom]
    chrom_snps <- snps[chrom_snps_ind <- GenomicRanges::seqnames(snps) == chrom]

    chrom_snps_ind_2 <- lapply(
      chrom_snps,
      (function(x) GenomicRanges::mcols(x)[["phasing"]] != "none")
    )

    if (length(chrom_segs[[1]]) <= 1) next

    fraction_a_larger_than_b <- sapply(
      chrom_segs,
      (function(x) sum(
        GenomicRanges::width(x)
        * (GenomicRanges::mcols(x)[["cn_a"]] > GenomicRanges::mcols(x)[["cn_b"]]))
        / sum(width(x))
      ))
    fraction_b_larger_than_a <- sapply(
      chrom_segs,
      (function(x) sum(
        GenomicRanges::width(x)
        * (GenomicRanges::mcols(x)[["cn_a"]] < GenomicRanges::mcols(x)[["cn_b"]]))
        / sum(width(x))
      ))

    if (mean(fraction_a_larger_than_b) < mean(fraction_b_larger_than_a)) {
      logging::logdebug(paste0(
        "Sorting haplotypes on chrom: ", chrom,
        " (mean fraction where cn_a > cn_b: ", round(mean(fraction_a_larger_than_b), 3),
        " (mean fraction where cn_a < cn_b: ", round(mean(fraction_b_larger_than_a), 3),
        ")"
      ))

      # flip SNPs
      ov <- GenomicRanges::findOverlaps(chrom_segs[[1]], chrom_snps[[1]][chrom_snps_ind_2[[1]]])

      # no phased, heterogenous SNPs on this chromosome
      if (length(ov) == 0) next

      snp_flip_ids <- subjectHits(ov)[sapply(
        queryHits(ov),
        (function(x) x %in% seq_len(length(chrom_segs[[1]])))
      )]

      for (sample in samples) {
        # flip fractional copy numbers. Integer copy-numbers are not assigned here but in the next step in refphase.R
        tmp <- GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_a"]]
        GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_a"]] <- GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_b"]]
        GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_b"]] <- tmp

        # flip SNPs
        GenomicRanges::mcols(snps[chrom_snps_ind][[sample]][chrom_snps_ind_2[[1]]][snp_flip_ids])["phasing"] <- sapply(
          GenomicRanges::mcols(snps[chrom_snps_ind][[sample]][chrom_snps_ind_2[[1]]][snp_flip_ids])["phasing"],
          (function(x) ifelse(x == "a", "b", ifelse(x == "b", "a", "none")))
        )
      }
    }
  }

  list(segs = segs, snps = snps)
}

#' Sort haplotypes a and b per chromosome such that on average cn_a > cn_b only on segments
#'
#' This function loops over all chromosomes, calculates the fraction where
#' cn_a > cn_b (summed over all samples) and flips haplotypes a and b if
#' less than half of the chromosome has cn_a > cn_b.
#' Note that this is purely cosmetic as the assignment to haplotype a and b
#' are only meaningful by comparison and not by themselves. This function does
#' however create more uniformly looking copy-number profiles.
#'
#' @param segs GRangesList Phased segments
#' @return GRangesList object with updated copy-numbers
#' @export
#' @import GenomicRanges
#' @importFrom logging logdebug
sort_haplotypes_just_segs <- function(segs) {

  samples <- names(segs)
  for (chrom in unique(seqnames(segs[[1]]))) {
    logging::logdebug(paste0("Checking for sorting haplotypes for chromosome ", chrom))
    chrom_segs <- segs[chrom_segs_ind <- GenomicRanges::seqnames(segs) == chrom]

    if (length(chrom_segs[[1]]) <= 1) next

    fraction_a_larger_than_b <- sapply(
      chrom_segs,
      (function(x) sum(
        GenomicRanges::width(x)
        * (GenomicRanges::mcols(x)[["cn_a"]] > GenomicRanges::mcols(x)[["cn_b"]]))
        / sum(width(x))
      ))
    fraction_b_larger_than_a <- sapply(
      chrom_segs,
      (function(x) sum(
        GenomicRanges::width(x)
        * (GenomicRanges::mcols(x)[["cn_a"]] < GenomicRanges::mcols(x)[["cn_b"]]))
        / sum(width(x))
      ))

    if (mean(fraction_a_larger_than_b) < mean(fraction_b_larger_than_a)) {
      logging::logdebug(paste0(
        "Sorting haplotypes on chrom: ", chrom,
        " (mean fraction where cn_a > cn_b: ", round(mean(fraction_a_larger_than_b), 3),
        " (mean fraction where cn_a < cn_b: ", round(mean(fraction_b_larger_than_a), 3),
        ")"
      ))

      for (sample in samples) {
        # flip fractional copy numbers. Integer copy-numbers are not assigned here but in the next step in refphase.R
        tmp <- GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_a"]]
        GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_a"]] <- GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_b"]]
        GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_b"]] <- tmp
      }
    }
  }

  segs
}


#' Sort haplotypes a and b per chromosome such that on average cn_a > cn_b only on segments for every sample individually
#'
#' This function loops over all chromosomes, calculates the fraction where
#' cn_a > cn_b (individually for every sample) and flips haplotypes a and b if
#' less than half of the chromosome has cn_a > cn_b.
#' Note that this is purely cosmetic as the assignment to haplotype a and b
#' are only meaningful by comparison and not by themselves. This function does
#' however create more uniformly looking copy-number profiles.
#'
#' @param segs GRangesList Phased segments
#' @return GRangesList object with updated copy-numbers
#' @export
#' @import GenomicRanges
#' @importFrom logging logdebug
sort_haplotypes_just_segs_per_sample <- function(segs) {

  samples <- names(segs)
  for (chrom in unique(seqnames(segs[[1]]))) {
    logging::logdebug(paste0("Checking for sorting haplotypes for chromosome ", chrom))
    chrom_segs <- segs[chrom_segs_ind <- GenomicRanges::seqnames(segs) == chrom]
    for (sample in samples) {
      logging::logdebug(paste0("Checking for sorting haplotypes for sample ", sample))

      if (length(chrom_segs[[sample]]) <= 1) next

      fraction_a_larger_than_b <- sapply(
        chrom_segs[sample],
        (function(x) sum(
          GenomicRanges::width(x)
          * (GenomicRanges::mcols(x)[["cn_a"]] > GenomicRanges::mcols(x)[["cn_b"]]))
          / sum(width(x))
        ))
      fraction_b_larger_than_a <- sapply(
        chrom_segs[sample],
        (function(x) sum(
          GenomicRanges::width(x)
          * (GenomicRanges::mcols(x)[["cn_a"]] < GenomicRanges::mcols(x)[["cn_b"]]))
          / sum(width(x))
        ))

      if (mean(fraction_a_larger_than_b) < mean(fraction_b_larger_than_a)) {
        logging::logdebug(paste0(
          "Sorting haplotypes on chrom: ", chrom,
          " (mean fraction where cn_a > cn_b: ", round(mean(fraction_a_larger_than_b), 3),
          " (mean fraction where cn_a < cn_b: ", round(mean(fraction_b_larger_than_a), 3),
          ")"
        ))

        # flip fractional copy numbers. Integer copy-numbers are not assigned here but in the next step in refphase.R
        tmp <- GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_a"]]
        GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_a"]] <- GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_b"]]
        GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_b"]] <- tmp
      }
    }
  }

  segs
}