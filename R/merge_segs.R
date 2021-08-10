#' Merge small segments into adjacent segments
#'
#' When merging segments, we ignore small segments that are present in the
#' input segmentation, because those tend to be biologically interesting (e.g.
#' focal amplifications). Instead we focus on merging the rest of the small
#' segments together, which are usually caused by imprecise CN segment
#' boundaries in the input segmentations and lead to oversegmentation upon the
#' creation of our joint segmentation.
#'
#' Be careful to choose a max_gap that is smaller than your centromere width,
#' if you don't want centromeres to be filled in.
#'
#' @param segs Copy number segmentations after creation of joint segmentation
#' @param orig_segs Input copy number segmentations before joint segmentation
#' @param min_width Width in bp of the smallest allowed segment. Smaller
#'   segments will be merged into their neighbours.
#' @param max_gap The maximum distance to a neighbouring segment when
#'   considering to merge. If the distance is greater than this, we do not merge
#'   into that adjacent segment. This is to avoid merging across centromeres mainly.
#' @return GRangesList identical to the input segmentation, but with small
#'   segments merged together
merge_small_segments <- function(segs, orig_segs, min_width = 1e5, max_gap = 1e5) {
  last_length <- Inf

  # Special set of small segments that we want to be sure to keep
  small_keepers <- orig_segs[width(orig_segs) <= min_width]

  while (min(width(segs[[1]])) < min_width && last_length > length(segs[[1]])) {
    last_length <- length(segs[[1]])

    # Find the minimum width segment and merge it
    s <- segs[[1]]
    # keep segs that are below width threshold
    s <- s[width(s) < min_width]

    # remove segs from consideration overlapping small segments in the input
    # segmentation (these are often biologically relevant)
    overlaps_keepers <- subsetByOverlaps(s, small_keepers)
    s <- s[!s %in% overlaps_keepers]
    if (length(s) < 1) {
      break
    }
    min_idx_filtered <- which.min(width(s))
    min_idx <- which(segs[[1]] == s[min_idx_filtered])

    # Which segment do we want to merge the small segment into?
    target_idx <- NA

    # Decide which direction to merge into
    before_idx <- precede(segs[[1]][min_idx], segs[[1]])
    after_idx <- follow(segs[[1]][min_idx], segs[[1]])

    if (is.na(before_idx) & is.na(after_idx)) {
      break
    }

    if (is.na(before_idx) || distance(segs[[1]][min_idx], segs[[1]][before_idx]) > max_gap) {
      if (is.na(after_idx)) {
        break
      }
      target_idx <- after_idx
    } else if (is.na(after_idx) || distance(segs[[1]][min_idx], segs[[1]][after_idx]) > max_gap) {
      if (is.na(before_idx)) {
        break
      }
      target_idx <- before_idx
    } else {
      target_idx <- c(after_idx, before_idx)[which.min(width(segs[[1]][c(after_idx, before_idx)]))]
    }

    start_pos <- min(start(segs[[1]][c(min_idx, target_idx)]))
    end_pos <- max(end(segs[[1]][c(min_idx, target_idx)]))

    # Loop over all samples
    for (i in seq_len(length(segs))) {
      gr <- segs[[i]]

      # Adjust the target to include the small segment
      start(gr[target_idx]) <- start_pos
      end(gr[target_idx]) <- end_pos

      # Remove the small segment
      gr <- gr[-min_idx]

      # Update the list of segmentations
      segs[[i]] <- gr
    }
  }

  segs
}


#' Fill in gaps in a segmentation
#'
#' @param segs CN segmentatoin
#' @param fill_gap_width Fill all gaps that are smaller than this, by merging into adjacent segment
merge_gaps <- function(segs, fill_gap_width = 1e5) {
  last_length <- Inf
  merge_idx <- 0

  # Now fill in all of the gaps, if we want to do that
  gap_gr <- gaps(segs[[1]])
  keep <- !is.na(precede(gap_gr, segs[[1]])) & !is.na(follow(gap_gr, segs[[1]]))
  gap_gr <- gap_gr[keep]
  while (length(gap_gr) > 0 & (last_length > length(gap_gr))) {
    last_length <- length(gap_gr)
    merge_idx <- merge_idx + 1

    gap_idx <- which.min(width(gap_gr))
    gap <- gap_gr[gap_idx]
    if (width(gap) > fill_gap_width) {
      break
    }

    # Decide which direction to merge into
    before_idx <- precede(gap, segs[[1]])
    after_idx <- follow(gap, segs[[1]])

    if (is.na(before_idx) & is.na(after_idx)) {
      break
    }

    if (is.na(before_idx)) {
      target_idx <- after_idx
    } else if (is.na(after_idx)) {
      target_idx <- before_idx
    } else {
      target_idx <- c(after_idx, before_idx)[which.min(width(segs[[1]][c(after_idx, before_idx)]))]
    }

    start_pos <- min(c(start(gap), start(segs[[1]][target_idx])))
    end_pos <- max(c(end(gap), end(segs[[1]][target_idx])))

    # Loop over all samples
    for (i in seq_len(length(segs))) {
      # Adjust the target to include the gap region
      start(segs[[i]][target_idx]) <- start_pos
      end(segs[[i]][target_idx]) <- end_pos
    }

    gap_gr <- gaps(segs[[1]])
    keep <- !is.na(precede(gap_gr, segs[[1]])) & !is.na(follow(gap_gr, segs[[1]]))
    gap_gr <- gap_gr[keep]
  }

  segs
}
