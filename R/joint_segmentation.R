#' Create a joint segmentation based on the input segmentations of all samples
#'
#' @param segs GRangesList with one segmentation per sample, the input
#' segmentations of each sample
#' @param threshold Merge together all segment boundaries that are smaller than this many bp
#' @return GRangesList with one segmentation per sample, where every
#' segmentation has identical chr, start and end, and then sample-specific
#' cn_major and cn_minor based on the values in the input segmentation
joint_segmentation <- function(segs, threshold = 1e5) {
  # disjoin() doesn't keep metadata, so we need to add our copy numbers back
  disjoint_segs <- GenomicRanges::disjoin(unlist(segs), with.revmap = FALSE)

  # if start and end of two sample segments coincide artifacts of width 1 are created
  disjoint_segs <- disjoint_segs[GenomicRanges::width(disjoint_segs) > 1]
  logging::logdebug(paste0("Joined all segments leading to a total of ", length(disjoint_segs), " segments"))

  # Assign metadata incl copy numbers and
  GenomicRanges::mcols(disjoint_segs)[["weight_start"]] <- 1
  GenomicRanges::mcols(disjoint_segs)[["weight_end"]] <- 1
  GenomicRanges::mcols(disjoint_segs)[["start_origin"]] <- ""
  GenomicRanges::mcols(disjoint_segs)[["end_origin"]] <- ""
  GenomicRanges::mcols(disjoint_segs)[["is_chrom_start"]] <- FALSE
  GenomicRanges::mcols(disjoint_segs)[["is_chrom_end"]] <- FALSE

  for (sample in seq_along(segs)) {
    logging::logdebug(paste0("Assign metadata for sample ", sample))
    GenomicRanges::mcols(disjoint_segs)[[paste0(sample, "_cn_major")]] <- NA
    GenomicRanges::mcols(disjoint_segs)[[paste0(sample, "_cn_minor")]] <- NA

    ov <- GenomicRanges::findOverlaps(query = segs[[sample]], subject = disjoint_segs)
    GenomicRanges::mcols(disjoint_segs)[subjectHits(ov), c(paste0(sample, "_cn_major"), paste0(sample, "_cn_minor"))] <- GenomicRanges::mcols(segs[[sample]])[queryHits(ov), c("cn_major", "cn_minor")]

    start_ind <- sapply(start(disjoint_segs), function(x) {
      x %in% start(segs[[sample]])
    })
    end_ind <- sapply(end(disjoint_segs), function(x) {
      x %in% end(segs[[sample]])
    })

    mcols(disjoint_segs)[["start_origin"]][start_ind] <- sapply(mcols(disjoint_segs)[["start_origin"]][start_ind], function(x) {
      paste(x, sample, sep = " ")
    })
    mcols(disjoint_segs)[["end_origin"]][end_ind] <- sapply(mcols(disjoint_segs)[["end_origin"]][end_ind], function(x) {
      paste(x, sample, sep = " ")
    })
  }

  all_starts <- strsplit(trimws(GenomicRanges::mcols(disjoint_segs)[["start_origin"]]), " ")
  all_ends <- strsplit(trimws(GenomicRanges::mcols(disjoint_segs)[["end_origin"]]), " ")
  GenomicRanges::mcols(disjoint_segs)[["mergable"]] <- mapply(function(x, y) length(intersect(x, y)) == 0, all_starts, all_ends)

  # assign first and last segments on each chromosome
  for (chrom in unique(seqnames(disjoint_segs))) {
    chrom_ind <- seqnames(disjoint_segs) == chrom
    GenomicRanges::mcols(disjoint_segs[chrom_ind])[1, "is_chrom_start"] <- TRUE
    GenomicRanges::mcols(disjoint_segs[chrom_ind])[length(disjoint_segs[chrom_ind]), "is_chrom_end"] <- TRUE
  }

  # Now start the mergin process
  threshold <- 1e5
  repeat {
    widths <- width(disjoint_segs)
    widths[!GenomicRanges::mcols(disjoint_segs)[["mergable"]]] <- Inf
    logging::logdebug(paste0("number of mergeable segments: ", sum(GenomicRanges::mcols(disjoint_segs)[["mergable"]])))

    min_ind <- which.min(widths)
    logging::logdebug(paste0("deleting segment ", min_ind, " with width ", widths[min_ind]))
    if (widths[min_ind] > threshold) break

    # now merge
    new_center <- floor(
      (GenomicRanges::mcols(disjoint_segs[min_ind])[["weight_end"]] * end(disjoint_segs[min_ind]) +
        GenomicRanges::mcols(disjoint_segs[min_ind])[["weight_start"]] * start(disjoint_segs[min_ind])) /
        (GenomicRanges::mcols(disjoint_segs[min_ind])[["weight_end"]] + GenomicRanges::mcols(disjoint_segs[min_ind])[["weight_start"]])
    )
    logging::logdebug(paste0("old start: ", start(disjoint_segs[min_ind]), ", old end width: ", end(disjoint_segs[min_ind]), ", new center: ", new_center))
    new_weight <- GenomicRanges::mcols(disjoint_segs[min_ind])[["weight_end"]] + GenomicRanges::mcols(disjoint_segs[min_ind])[["weight_start"]]
    new_origin <- paste(GenomicRanges::mcols(disjoint_segs[min_ind])[["start_origin"]], GenomicRanges::mcols(disjoint_segs[min_ind])[["end_origin"]], sep = " ")

    # Note: If only one segment exists on the chrom it won't ne mergable by design
    if (mcols(disjoint_segs[min_ind])[["is_chrom_end"]]) {
      GenomicRanges::mcols(disjoint_segs[min_ind - 1])[["is_chrom_end"]] <- TRUE
    } else {
      start(disjoint_segs[min_ind + 1]) <- new_center + 1
      GenomicRanges::mcols(disjoint_segs[min_ind + 1])[["weight_start"]] <- new_weight
      GenomicRanges::mcols(disjoint_segs[min_ind + 1])[["start_origin"]] <- new_origin
      GenomicRanges::mcols(disjoint_segs[min_ind + 1])[["mergable"]] <- length(intersect(new_origin, GenomicRanges::mcols(disjoint_segs[min_ind + 1])[["end_origin"]])) == 0
    }

    if (GenomicRanges::mcols(disjoint_segs[min_ind])[["is_chrom_start"]]) {
      GenomicRanges::mcols(disjoint_segs[min_ind + 1])[["is_chrom_start"]] <- TRUE
    } else {
      end(disjoint_segs[min_ind - 1]) <- new_center
      GenomicRanges::mcols(disjoint_segs[min_ind - 1])[["weight_end"]] <- new_weight
      GenomicRanges::mcols(disjoint_segs[min_ind - 1])[["end_origin"]] <- new_origin
      GenomicRanges::mcols(disjoint_segs[min_ind - 1])[["mergable"]] <- length(intersect(mcols(disjoint_segs[min_ind - 1])[["start_origin"]], new_origin)) == 0
    }

    # finally remove segment
    disjoint_segs <- disjoint_segs[-min_ind]
  }
  logging::logdebug(paste0("Total number of segments: ", length(disjoint_segs)))
  # remove gaps
  disjoint_segs <- disjoint_segs[!apply(is.na(GenomicRanges::mcols(disjoint_segs)), 1, any)]
  logging::logdebug(paste0("Removed empty segments. Final number of segments: ", length(disjoint_segs)))

  # Finally create one object per sample
  joint_segs <- list()
  for (sample in seq_along(segs)) {
    sample_disjoint <- disjoint_segs
    GenomicRanges::mcols(sample_disjoint) <- data.frame(
      cn_major = mcols(disjoint_segs)[[paste0(sample, "_cn_major")]],
      cn_minor = mcols(disjoint_segs)[[paste0(sample, "_cn_minor")]]
    )
    joint_segs[[sample]] <- sample_disjoint
  }

  joint_segs <- as(joint_segs, "GRangesList")
  names(joint_segs) <- names(segs)

  joint_segs
}



#' LEGACY VERSION: Create a joint segmentation based on the input segmentations of all samples
#'
#' @param segs GRangesList with one segmentation per sample, the input
#' segmentations of each sample
#' @return GRangesList with one segmentation per sample, where every
#' segmentation has identical chr, start and end, and then sample-specific
#' cn_major and cn_minor based on the values in the input segmentation
joint_segmentation_legacy <- function(segs) {

  # disjoin() doesn't keep metadata, so we need to add our copy numbers back
  disjoint_segs <- GenomicRanges::disjoin(unlist(segs), with.revmap = TRUE)

  # if start and end of two sample segments coincide artifacts of width 1 are created
  disjoint_segs <- disjoint_segs[GenomicRanges::width(disjoint_segs) > 1]
  logdebug(paste0("Joined all segments leading to a total of ", length(disjoint_segs), " segments"))

  # Only keep regions that have a segment in all samples
  keep_disjoint <- GenomicRanges::countOverlaps(query = disjoint_segs, subject = unlist(segs)) == length(segs)
  if (!all(keep_disjoint)) {
    logdebug(paste0("Removing regions that are not present in all segmentations. ", sum(!keep_disjoint), "/", length(keep_disjoint), " segments removed from joint segmentation."))
    disjoint_segs <- disjoint_segs[keep_disjoint]
  }

  joint_segs <- list()
  for (seg_name in names(segs)) {
    seg <- segs[[seg_name]]
    # make a copy of the disjoint segmentation, and then add metadata back to
    # it for this specific sample
    sample_disjoint <- disjoint_segs

    ov <- GenomicRanges::findOverlaps(query = seg, subject = disjoint_segs)
    # FIXME: I don't love this. Only keeping the copy numbers. This might
    # change in the future, so I'll have to update this function.
    GenomicRanges::mcols(sample_disjoint) <- data.frame(
      cn_major = rep(NA, length(sample_disjoint)),
      cn_minor = rep(NA, length(sample_disjoint))
    )

    GenomicRanges::mcols(sample_disjoint)[subjectHits(ov), c("cn_major", "cn_minor")] <- GenomicRanges::mcols(seg)[S4Vectors::queryHits(ov), c("cn_major", "cn_minor")]
    joint_segs[[seg_name]] <- sample_disjoint
  }

  as(joint_segs, "GRangesList")
}
