#' Merge small segments into adjacent segments
#'
#' @param segs Copy number segmentations
#' @param min_width Width in bp of the smallest allowed segment. Smaller
#' segments will be merged into their neighbours.
#' @param max_gap The maximum distance to a neighbouring segment when
#' considering to merge. If the distance is greater than this, we do not merge
#' into that adjacent segment. This is to avoid merging across centromeres mainly.
merge_small_segments <- function(segs, min_width = 1e5, max_gap = 1e5) {

  merge_idx <- 0
  last_length <- Inf

  while (min(width(segs[[1]])) < min_width && last_length > length(segs[[1]])) {
    merge_idx <- merge_idx + 1
    last_length <- length(segs[[1]])

    # Find the minimum width segment and merge it
    min_idx <- which.min(width(segs[[1]]))

    # Which segment do we want to merge the small segment into?
    target_idx <- NA

    # Decide which direction to merge into
    before_idx <- precede(segs[[1]][min_idx], segs[[1]])
    after_idx <- follow(segs[[1]][min_idx], segs[[1]])

    message("before idx:", before_idx, "after idx:", after_idx)

    if (!is.na(before_idx))
      message("Distance to before:", distance(segs[[1]][min_idx], segs[[1]][before_idx]))

    if (!is.na(after_idx))
      message("Distance to after:", distance(segs[[1]][min_idx], segs[[1]][after_idx]))

    if (is.na(before_idx) & is.na(after_idx))
      break

    if (is.na(before_idx) || distance(segs[[1]][min_idx], segs[[1]][before_idx]) > max_gap) {
      if (is.na(after_idx))
        break
      message("Before is NA or too distant")
      target_idx <- after_idx
    } else if (is.na(after_idx) || distance(segs[[1]][min_idx], segs[[1]][after_idx]) > max_gap) {
      if (is.na(before_idx))
        break
      message("After is NA or too distant")
      target_idx <- before_idx
    } else {
      message("Width before:", width(segs[[1]][before_idx]))
      message("Width after:", width(segs[[1]][after_idx]))
      target_idx <- c(after_idx, before_idx)[which.min(width(segs[[1]][c(after_idx, before_idx)]))]
    }

    message("Small seg idx:", min_idx)
    message("Found a target, idx:", target_idx)

    start_pos <- min(start(segs[[1]][c(min_idx, target_idx)]))
    end_pos <- max(end(segs[[1]][c(min_idx, target_idx)]))

    message("Merging")
    message("Small seg width=", width(segs[[1]][min_idx]))
    print(segs[[1]][min_idx])
    message("Target seg width=", width(segs[[1]][target_idx]))
    print(segs[[1]][target_idx])

    message("new segment start/end/width: ", start_pos, "/", end_pos, "/", end_pos - start_pos)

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

    message("All segment widths:")
    print(width(segs[[1]]))
    print(sort(width(segs[[1]])))
    message("Number below threshold: ", sum(width(segs[[1]]) < min_width))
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
  print(gap_gr)
  print(width(gap_gr))
  print(sort(width(gap_gr)))
  message("Gaps to remove:", sum(width(gap_gr) < fill_gap_width))
  while (last_length > length(gap_gr)) {
    merge_idx <- merge_idx + 1
    message("----------------------- Starting gap filling loop ", merge_idx, " -----------------------------------")

    gap_idx <- which.min(width(gap_gr))
    gap <- gap_gr[gap_idx]
    if (width(gap) > fill_gap_width)
      break

    # Decide which direction to merge into
    before_idx <- precede(gap, segs[[1]])
    after_idx <- follow(gap, segs[[1]])

    message("before idx:", before_idx, "after idx:", after_idx)

    if (is.na(before_idx) & is.na(after_idx))
      break

    if (is.na(before_idx)) {
      message("Before is NA or too distant")
      target_idx <- after_idx
    } else if (is.na(after_idx)) {
      message("After is NA or too distant")
      target_idx <- before_idx
    } else {
      message("Width before:", width(segs[[1]][before_idx]))
      message("Width after:", width(segs[[1]][after_idx]))
      target_idx <- c(after_idx, before_idx)[which.min(width(segs[[1]][c(after_idx, before_idx)]))]
    }

    message("Found a target, idx:", target_idx)

    start_pos <- min(c(start(gap), start(segs[[1]][target_idx])))
    end_pos <- max(c(end(gap), end(segs[[1]][target_idx])))

    message("Merging")
    message("Gap seg width=", width(gap))
    print(gap)
    message("Target seg width=", width(segs[[1]][target_idx]))
    print(segs[[1]][target_idx])

    message("new segment start/end/width: ", start_pos, "/", end_pos, "/", end_pos - start_pos)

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

