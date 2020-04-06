#' Accuracy (per base pair) of a copy number segmentation, taking into account
#' possible MSAI regions
#'
#' @param seg GRangesList (per sample) that is being evaluated
#' @param ref GRangesList (per sample) that is the true positive reference
perf_accuracy_bp_msai <- function(seg, ref) {

  message("perf_accuracy_bp_msai")
  message("seg")
  str(seg)
  message("ref")
  str(ref)

  if ("cpn_a" %in% colnames(mcols(seg))) {
    mcols(seg)$A <- mcols(seg)$cpn_a
    mcols(seg)$B <- mcols(seg)$cpn_b
  }

  if ("cpn_a" %in% colnames(mcols(ref))) {
    mcols(ref)$A <- mcols(ref)$cpn_a
    mcols(ref)$B <- mcols(ref)$cpn_b
  }

  max_accuracy <- perf_accuracy_bp(seg, ref)
  message("Initial accuracy: ", max_accuracy)

  cpn_a <- sapply(seg, function(x) { mcols(x)$A })
  cpn_b <- sapply(seg, function(x) { mcols(x)$B })

  cpn_a_ref <- sapply(ref, function(x) { mcols(x)$A })
  cpn_b_ref <- sapply(ref, function(x) { mcols(x)$B })

  # If the number of segments don't match, we'll get a non-matrix object here.
  # This is a hack. In this case just ignore the MSAI switchen for now.
  #
  # We also return immediately if the accuracy is 1, since it's impossible to
  # do any better.
  if (class(cpn_a) != "matrix" || class(cpn_a_ref) != "matrix" || max_accuracy == 1) {
    message("Number of segments not matching")
    attr(max_accuracy, "seg_flipped") <- seg
    attr(max_accuracy, "flip") <- rep(FALSE, length(seg))
    return(max_accuracy)
  }

  # We care if there is MSAI on either of the two segmentations.
  # FIXME: Just the main segmentation right now. We would need to make a joint
  # segmentation to do this properly
  #is_msai <- rowSums(cpn_a < cpn_b) > 0 | rowSums(cpn_a_ref < cpn_b_ref) > 0
  #is_msai <- rowSums(cpn_a < cpn_b) > 0
  is_msai <- rowSums(cpn_a != cpn_b) > 0

  flip <- rep(FALSE, length(is_msai))

  message("Number of MSAI regions: ", sum(is_msai))

  for (idx in which(is_msai)) {
    seg_flipped <- seg
    for (samp in names(seg)) {
      cpn_tmp <- mcols(seg_flipped[[samp]][idx])$cpn_a
      mcols(seg_flipped[[samp]][idx])$cpn_a <- mcols(seg_flipped[[samp]][idx])$cpn_b
      mcols(seg_flipped[[samp]][idx])$cpn_b <- cpn_tmp
    }

    new_acc <- perf_accuracy_bp(seg_flipped, ref)
    message("New accuracy: ", new_acc)
    if (new_acc > max_accuracy) {
      max_accuracy <- new_acc
      seg <- seg_flipped

      flip[[idx]] <- TRUE
    }
  }

  attr(max_accuracy, "seg_flipped") <- seg
  attr(max_accuracy, "flip") <- flip
  max_accuracy
}

#' Accuracy (per base pair) of a copy number segmentation
#'
#' @param seg segmentation that we are evaluating
#' @param ref segmentation that we assume to be the true positive
#' @return
perf_accuracy_bp <- function(seg, ref) {

  sample_names <- intersect(names(seg), names(ref))

  bp_correct <- 0
  bp_total <- 0

  accuracy_per_sample <- list()

  for (samp in sample_names) {
    samp_seg <- seg[[samp]]
    if ("cpn_a" %in% colnames(mcols(samp_seg))) {
      mcols(samp_seg)$A <- mcols(samp_seg)$cpn_a
      mcols(samp_seg)$B <- mcols(samp_seg)$cpn_b
    }
    samp_ref <- ref[[samp]]
    if ("cpn_a" %in% colnames(mcols(samp_ref))) {
      mcols(samp_ref)$A <- mcols(samp_ref)$cpn_a
      mcols(samp_ref)$B <- mcols(samp_ref)$cpn_b
    }

    samp_disjoin <- disjoin(c(samp_seg, samp_ref), with.revmap = TRUE)
    rev <- mcols(samp_disjoin)$revmap
    hasoverlap <- sapply(rev, length) == 2

    samp_with_overlaps <- samp_disjoin[hasoverlap]

    cns <- extractList(rbind(mcols(samp_seg)[,c("A", "B")], mcols(samp_ref)[,c("A", "B")]), mcols(samp_with_overlaps)$revmap)

    identical_cns <- sapply(cns, function(y) identical(y[1,], y[2,]))

    samp_correct <- sum(width(samp_with_overlaps)[identical_cns])
    samp_total <- sum(width(samp_ref))

    accuracy_per_sample[[samp]] <- samp_correct / samp_total

    bp_correct <- bp_correct + samp_correct
    bp_total <- bp_total + samp_total
  }

  accuracy <- ifelse(bp_total < 1, 0, bp_correct / bp_total)
  attr(accuracy, "per_sample") <- accuracy_per_sample
  accuracy
}


