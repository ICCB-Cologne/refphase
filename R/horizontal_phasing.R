#' Phases neighboring segments relative to each other for all samples along the genome (i.e. horizontal)
#'
#' Phasing is done simultaneously for all samples. The copy-number of two neighboring
#' segments are compared to each other. If flipping the segment leads to a smaller distance betwen
#' neighboring segments (summed over all samples), the segment is flipped. Different metrics can
#' be select (default is hamming).
#' Note that this works on the rounded copy-number columns "cn_a_integer" and "cn_b_integer"
#'
#' @param segs GRangesList Phased segments
#' @param metric Metric to use for distance calculation.
#' Has to be in [manhattan, euclidean, hamming]. Defaults to "hamming".
#' @return List with two entries: GRangesList object with updated copy-numbers
#' and List with updated SNPs
#' @export
#' @import data.table
#' @import GenomicRanges
#' @importFrom logging logdebug
horizontal_phasing <- function(segs, snps, metric = "hamming") {

  segs <- GenomicRanges::sort(segs)

  samples <- names(segs)
  for (chrom in unique(seqnames(segs[[1]]))) {
    logging::logdebug(paste0("horizontal phasing for chromosome ", chrom))
    chrom_segs <- segs[chrom_segs_ind <- GenomicRanges::seqnames(segs) == chrom]
    chrom_snps <- snps[chrom_snps_ind <- GenomicRanges::seqnames(snps) == chrom]

    chrom_snps_ind_2 <- lapply(
      chrom_snps,
      (function(x) GenomicRanges::mcols(x)[["phasing"]] != "none")
    )

    if (length(chrom_segs[[1]]) <= 1) next

    copy_numbers <- list()
    copy_numbers_flipped <- list()
    for (sample in samples) {
      copy_numbers[[sample]] <- data.frame(
        cn_a = mcols(chrom_segs[[sample]])[["cn_a_integer"]],
        cn_b = mcols(chrom_segs[[sample]])[["cn_b_integer"]]
      )
      copy_numbers_flipped[[sample]] <- copy_numbers[[sample]]
      copy_numbers_flipped[[sample]][c(FALSE, TRUE), "cn_a"] <- copy_numbers[[sample]][c(FALSE, TRUE), "cn_b"]
      copy_numbers_flipped[[sample]][c(FALSE, TRUE), "cn_b"] <- copy_numbers[[sample]][c(FALSE, TRUE), "cn_a"]
    }

    distance_current <- distance_function(copy_numbers, metric = metric)
    distance_flipped <- distance_function(copy_numbers_flipped, metric = metric)
    flip_ids <- distance_current > distance_flipped

    equal_distances <- c(FALSE, (distance_current == distance_flipped)[2:length(distance_current)])
    lag <- 2
    while (any(equal_distances) && lag < length(flip_ids)) {
      for (i in seq(lag + 1, length(equal_distances))) {
        if (!equal_distances[i]) next

        distance_current_lag <- sum(sapply(copy_numbers, function(x) {
          apply((x[i, ] - x[i - lag, ]) != 0, 1, sum)
        }))
        distance_flipped_lag <- sum(sapply(copy_numbers, function(x) {
          apply((x[i, c(2, 1)] - x[i - lag, ]) != 0, 1, sum)
        }))

        if (distance_flipped_lag < distance_current_lag) {
          equal_distances[i] <- FALSE
          flip_ids[i] <- TRUE
        }
      }
      lag <- lag + 1
    }

    flip_ids <- as.logical(cumsum(as.numeric(flip_ids)) %% 2)

    # flip the actual CNs
    # TODO: collect all flip_ids and then assign to mcols at the end of loop for speed-up
    if (any(flip_ids)) {
      logging::logdebug(paste0("Flipping segments: ", paste(which(flip_ids), collapse = ", ")))

      for (sample in samples) {
        # flip fractional copy numbers. Integer copy-numbers are not assigned here but in the next step in refphase.R
        tmp <- GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_a"]][flip_ids]
        GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_a"]][flip_ids] <- GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_b"]][flip_ids]
        GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_b"]][flip_ids] <- tmp

        # flip SNPs
        ov <- GenomicRanges::findOverlaps(chrom_segs[[sample]], chrom_snps[[sample]][chrom_snps_ind_2[[sample]]])

        if (length(ov) > 0) {

          snp_flip_ids <- subjectHits(ov)[sapply(
            queryHits(ov),
            (function(x) x %in% seq_len(length(chrom_segs[[sample]]))[flip_ids])
          )]

          GenomicRanges::mcols(snps[chrom_snps_ind][[sample]][chrom_snps_ind_2[[sample]]][snp_flip_ids])["phasing"] <- sapply(
            GenomicRanges::mcols(snps[chrom_snps_ind][[sample]][chrom_snps_ind_2[[sample]]][snp_flip_ids])["phasing"],
            (function(x) ifelse(x == "a", "b", ifelse(x == "b", "a", "none")))
          )
        }
      }
    }
  }
  list(segs = segs, snps = snps)
}

#' Phases neighboring segments relative to each other for all samples along the genome (i.e. horizontal)
#'
#' Phasing is done simultaneously for all samples. The copy-number of two neighboring
#' segments are compared to each other. If flipping the segment leads to a smaller distance betwen
#' neighboring segments (summed over all samples), the segment is flipped. Different metrics can
#' be select (default is hamming).
#' Note that this works on the rounded copy-number columns "cn_a_integer" and "cn_b_integer"
#'
#' @param segs GRangesList Phased segments
#' @param metric Metric to use for distance calculation.
#' Has to be in [manhattan, euclidean, hamming]. Defaults to "hamming".
#' @return GRangesList object with updated copy-numbers
#' @export
#' @import data.table
#' @import GenomicRanges
#' @importFrom logging logdebug
horizontal_phasing_just_segments <- function(segs, metric = "hamming") {

  segs <- GenomicRanges::sort(segs)

  samples <- names(segs)
  for (chrom in unique(seqnames(segs[[1]]))) {
    logging::logdebug(paste0("horizontal phasing for chromosome ", chrom))
    chrom_segs <- segs[chrom_segs_ind <- GenomicRanges::seqnames(segs) == chrom]

    if (length(chrom_segs[[1]]) <= 1) next

    copy_numbers <- list()
    copy_numbers_flipped <- list()
    for (sample in samples) {
      copy_numbers[[sample]] <- data.frame(
        cn_a = mcols(chrom_segs[[sample]])[["cn_a_integer"]],
        cn_b = mcols(chrom_segs[[sample]])[["cn_b_integer"]]
      )
      copy_numbers_flipped[[sample]] <- copy_numbers[[sample]]
      copy_numbers_flipped[[sample]][c(FALSE, TRUE), "cn_a"] <- copy_numbers[[sample]][c(FALSE, TRUE), "cn_b"]
      copy_numbers_flipped[[sample]][c(FALSE, TRUE), "cn_b"] <- copy_numbers[[sample]][c(FALSE, TRUE), "cn_a"]
      logging::logdebug(paste0("sample: ", sample))
      logging::logdebug(paste0("copy_numbers: ", paste(copy_numbers[[sample]], collapse = ", ")))
      logging::logdebug(paste0("copy_numbers_flipped: ", paste(copy_numbers_flipped[[sample]], collapse = ", ")))
    }

    distance_current <- distance_function(copy_numbers, metric = metric)
    distance_flipped <- distance_function(copy_numbers_flipped, metric = metric)
    flip_ids <- distance_current > distance_flipped

    equal_distances <- c(FALSE, (distance_current == distance_flipped)[2:length(distance_current)])
    lag <- 2
    while (any(equal_distances) && lag < length(flip_ids)) {
      for (i in seq(lag + 1, length(equal_distances))) {
        if (!equal_distances[i]) next

        distance_current_lag <- sum(sapply(copy_numbers, function(x) {
          apply((x[i, ] - x[i - lag, ]) != 0, 1, sum)
        }))
        distance_flipped_lag <- sum(sapply(copy_numbers, function(x) {
          apply((x[i, c(2, 1)] - x[i - lag, ]) != 0, 1, sum)
        }))

        if (distance_flipped_lag < distance_current_lag) {
          equal_distances[i] <- FALSE
          flip_ids[i] <- TRUE
        }
      }
      lag <- lag + 1
    }

    flip_ids <- as.logical(cumsum(as.numeric(flip_ids)) %% 2)

    # flip the actual CNs
    # TODO: collect all flip_ids and then assign to mcols at the end of loop for speed-up
    if (any(flip_ids)) {
      logging::logdebug(paste0("Flipping segments: ", paste(which(flip_ids), collapse = ", ")))

      for (sample in samples) {
        # flip fractional copy numbers. Integer copy-numbers are not assigned here but in the next step in refphase.R
        tmp <- GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_a"]][flip_ids]
        GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_a"]][flip_ids] <- GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_b"]][flip_ids]
        GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_b"]][flip_ids] <- tmp

      }
    }
  }
  segs
}


#' Phases neighboring segments relative to each other along the genome (i.e. horizontal) for every sample individually
#'
#' Phasing is done individually for all samples. The copy-number of two neighboring
#' segments are compared to each other. If flipping the segment leads to a smaller distance betwen
#' neighboring segments, the segment is flipped. Different metrics can be select (default is hamming).
#' Note that this works on the rounded copy-number columns "cn_a_integer" and "cn_b_integer"
#'
#' @param segs GRangesList Phased segments
#' @param metric Metric to use for distance calculation.
#' Has to be in [manhattan, euclidean, hamming]. Defaults to "hamming".
#' @return GRangesList object with updated copy-numbers
#' @export
#' @import data.table
#' @import GenomicRanges
#' @importFrom logging logdebug
horizontal_phasing_just_segments_per_sample <- function(segs, metric = "hamming") {

  segs <- GenomicRanges::sort(segs)

  samples <- names(segs)
  for (chrom in unique(seqnames(segs[[1]]))) {
    logging::logdebug(paste0("horizontal phasing for chromosome ", chrom))
    chrom_segs <- segs[chrom_segs_ind <- GenomicRanges::seqnames(segs) == chrom]

    if (length(chrom_segs[[1]]) <= 1) next

    copy_numbers <- list()
    copy_numbers_flipped <- list()
    for (sample in samples) {
      logging::logdebug(paste0("horizontal phasing for sample ", sample))
      copy_numbers[[sample]] <- data.frame(
        cn_a = mcols(chrom_segs[[sample]])[["cn_a_integer"]],
        cn_b = mcols(chrom_segs[[sample]])[["cn_b_integer"]]
      )
      copy_numbers_flipped[[sample]] <- copy_numbers[[sample]]
      copy_numbers_flipped[[sample]][c(FALSE, TRUE), "cn_a"] <- copy_numbers[[sample]][c(FALSE, TRUE), "cn_b"]
      copy_numbers_flipped[[sample]][c(FALSE, TRUE), "cn_b"] <- copy_numbers[[sample]][c(FALSE, TRUE), "cn_a"]
      logging::logdebug(paste0("copy_numbers: ", paste(copy_numbers[[sample]], collapse = ", ")))
      logging::logdebug(paste0("copy_numbers_flipped: ", paste(copy_numbers_flipped[[sample]], collapse = ", ")))

      distance_current <- distance_function(copy_numbers[sample], metric = metric)
      distance_flipped <- distance_function(copy_numbers_flipped[sample], metric = metric)
      logging::logdebug(paste0("distance_current: ", paste(distance_current, collapse = ", ")))
      logging::logdebug(paste0("distance_flipped: ", paste(distance_flipped, collapse = ", ")))
      flip_ids <- distance_current > distance_flipped

      equal_distances <- c(FALSE, (distance_current == distance_flipped)[2:length(distance_current)])
      lag <- 2
      while (any(equal_distances) && lag < length(flip_ids)) {
        for (i in seq(lag + 1, length(equal_distances))) {
          if (!equal_distances[i]) next

          distance_current_lag <- sum(sapply(copy_numbers, function(x) {
            apply((x[i, ] - x[i - lag, ]) != 0, 1, sum)
          }))
          distance_flipped_lag <- sum(sapply(copy_numbers, function(x) {
            apply((x[i, c(2, 1)] - x[i - lag, ]) != 0, 1, sum)
          }))

          if (distance_flipped_lag < distance_current_lag) {
            equal_distances[i] <- FALSE
            flip_ids[i] <- TRUE
          }
        }
        lag <- lag + 1
      }

      flip_ids <- as.logical(cumsum(as.numeric(flip_ids)) %% 2)

      # flip the actual CNs
      # TODO: collect all flip_ids and then assign to mcols at the end of loop for speed-up
      if (any(flip_ids)) {
        logging::logdebug(paste0("Flipping segments: ", paste(which(flip_ids), collapse = ", ")))

        # flip fractional copy numbers. Integer copy-numbers are not assigned here but in the next step in refphase.R
        tmp <- GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_a"]][flip_ids]
        GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_a"]][flip_ids] <- GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_b"]][flip_ids]
        GenomicRanges::mcols(segs[chrom_segs_ind][[sample]])[["cn_b"]][flip_ids] <- tmp
      }
    }
  }
  segs
}

#' Wrapper to apply horizontal_phasing to refphase output
#'
#' @param results RefphaseOutput Output from refphase function
#' @param metric Metric to use for distance calculation.
#' Has to be in [manhattan, euclidean, hamming]. Defaults to "hamming".
#' @return RefphaseOutput object with updated copy-numbers
#' @export
horizontal_phasing_for_output <- function(results, metric = "hamming") {
  horizontal_phasing_results <- horizontal_phasing(results$phased_segs, results$phased_snps, metric = metric)
  results$phased_segs <- horizontal_phasing_results$segs
  results$phased_snps <- horizontal_phasing_results$snps

  results
}


#' Calculates the distances between neighboring entries of the current copy number profiles.
#'
#' Distances are summed over both haplotypes.
#'
#' @param cur_copy_numbers data.frame with columns cn_a and cn_b and current segments as rows
#' @param metric Metric to use for distance calculation.
#' Has to be in [manhattan, euclidean, hamming]. Defaults to "hamming".
#' @return array with distances. Same length as number of current segments
distance_function <- function(cur_copy_numbers, metric = "hamming", lag = 1) {

  # ugly hack to prevent break if only 2 segments
  two_entries <- FALSE
  if (dim(cur_copy_numbers[[1]])[1] == 2) {
    for (sample in names(cur_copy_numbers)) {
      cur_copy_numbers[[sample]] <- rbind(cur_copy_numbers[[sample]], cur_copy_numbers[[sample]])
    }
    two_entries <- TRUE
  }

  if (metric == "manhattan") {
      cur_dist <- data.frame(sapply(cur_copy_numbers, function(x) {
          apply(abs(diff(as.matrix(x), lag = lag)), 1, sum)
      }))
      cur_dist <- apply(as.matrix(cur_dist), 1, sum)
  } else if (metric == "euclidean") {
      cur_dist <- data.frame(sapply(cur_copy_numbers, function(x) {
          apply((diff(as.matrix(x), lag = lag))^2, 1, sum)
      }))
      cur_dist <- sqrt(apply(as.matrix(cur_dist), 1, sum))
  } else if (metric == "hamming") {
      cur_dist <- data.frame(sapply(cur_copy_numbers, function(x) {
          apply(diff(as.matrix(x), lag = lag) != 0, 1, sum)
      }))
      cur_dist <- apply(as.matrix(cur_dist), 1, sum)
  } else {
      stop("Metric must be in [manhattan, euclidean, hamming]")
  }
  if (two_entries) {
    cur_dist <- cur_dist[1]
  }
  cur_dist <- c(rep(0, lag), cur_dist)

  cur_dist
}


#' Wrapper to apply horizontal_phasing to a tsv copy-number file
#'
#' Required columns for the input: sample_id, chrom, start, end, cn_a, cn_b
#' @param input_file Location of the input file
#' @param output_file Location of the output file
#' @param metric Metric to use for distance calculation.
#' Has to be in [manhattan, euclidean, hamming]. Defaults to "hamming".
#' @return RefphaseOutput object with updated copy-numbers
#' @export
horizontal_phasing_segment_file <- function(input_file, output_file, per_sample = FALSE, metric = "hamming") {

  segments <- refphase_load_segments_tsv(input_file)
  segments <- round_copy_numbers(segments)
  if (per_sample) {
    segments <- horizontal_phasing_just_segments_per_sample(segments, metric=metric)
    segments <- sort_haplotypes_just_segs_per_sample(segments)
  } else {
    segments <- horizontal_phasing_just_segments(segments, metric=metric)
    segments <- sort_haplotypes_just_segs(segments)
  }
  segments <- round_copy_numbers(segments)
  write_segs(segments, file = output_file, output_format='copynumbers')
}
