#' Accuracy (per base pair) of a copy number segmentation, taking into account
#' possible MSAI regions
#'
#' @inheritParams perf_accuracy_bp
#' @return Numeric value of the maximum per-bp accuracy, considering all
#'   possible flippings of MSAI regions. The flipped segmentation is returned
#'   as the `seg_flipped` attribute, and a boolean indicating which regions
#'   were flipped is returned in the `flip` attribute.
perf_accuracy_bp_msai <- function(seg, ref) {
  if ("cn_a" %in% colnames(mcols(seg))) {
    mcols(seg)$cn_major <- mcols(seg)$cn_a
    mcols(seg)$cn_minor <- mcols(seg)$cn_b
  }

  if ("cn_a" %in% colnames(mcols(ref))) {
    mcols(ref)$cn_major <- mcols(ref)$cn_a
    mcols(ref)$cn_minor <- mcols(ref)$cn_b
  }

  max_accuracy <- perf_accuracy_bp(seg, ref)

  cn_a <- sapply(seg, function(x) {
    mcols(x)$cn_major
  })
  cn_b <- sapply(seg, function(x) {
    mcols(x)$cn_minor
  })

  cn_a_ref <- sapply(ref, function(x) {
    mcols(x)$cn_major
  })
  cn_b_ref <- sapply(ref, function(x) {
    mcols(x)$cn_minor
  })

  # If the number of segments don't match, we'll get a non-matrix object here.
  # This is a hack. In this case just ignore the MSAI switchen for now.
  #
  # We also return immediately if the accuracy is 1, since it's impossible to
  # do any better.
  if(inherits(cn_a, "matrix") || inherits(cn_a_ref, "matrix") || max_accuracy == 1) {
    attr(max_accuracy, "seg_flipped") <- seg
    attr(max_accuracy, "flip") <- rep(FALSE, length(seg))
    return(max_accuracy)
  }

  # We care if there is MSAI on either of the two segmentations.
  # FIXME: Just the main segmentation right now. We would need to make a joint
  # segmentation to do this properly
  # is_msai <- rowSums(cn_a < cn_b) > 0 | rowSums(cn_a_ref < cn_b_ref) > 0
  # is_msai <- rowSums(cn_a < cn_b) > 0
  is_msai <- rowSums(cn_a != cn_b) > 0

  flip <- rep(FALSE, length(is_msai))

  for (idx in which(is_msai)) {
    seg_flipped <- seg
    for (samp in names(seg)) {
      cpn_tmp <- mcols(seg_flipped[[samp]][idx])$cn_a
      mcols(seg_flipped[[samp]][idx])$cn_a <- mcols(seg_flipped[[samp]][idx])$cn_b
      mcols(seg_flipped[[samp]][idx])$cn_b <- cpn_tmp
    }

    new_acc <- perf_accuracy_bp(seg_flipped, ref)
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
#' @return Numeric value of the accuracy between 0.0 and 1.0. Per-sample
#'   accuracy is also returned as an attribute called `per_sample`.
perf_accuracy_bp <- function(seg, ref) {
  sample_names <- intersect(names(seg), names(ref))

  bp_correct <- 0
  bp_total <- 0

  accuracy_per_sample <- list()

  for (samp in sample_names) {
    samp_seg <- seg[[samp]]
    if ("cn_a" %in% colnames(mcols(samp_seg))) {
      mcols(samp_seg)$cn_major <- mcols(samp_seg)$cn_a
      mcols(samp_seg)$cn_minor <- mcols(samp_seg)$cn_b
    }
    samp_ref <- ref[[samp]]
    if ("cn_a" %in% colnames(mcols(samp_ref))) {
      mcols(samp_ref)$cn_major <- mcols(samp_ref)$cn_a
      mcols(samp_ref)$cn_minor <- mcols(samp_ref)$cn_b
    }

    samp_disjoin <- disjoin(c(samp_seg, samp_ref), with.revmap = TRUE)
    rev <- mcols(samp_disjoin)$revmap
    hasoverlap <- sapply(rev, length) == 2

    samp_with_overlaps <- samp_disjoin[hasoverlap]

    cns <- extractList(rbind(mcols(samp_seg)[, c("cn_major", "cn_minor")], mcols(samp_ref)[, c("cn_major", "cn_minor")]), mcols(samp_with_overlaps)$revmap)

    identical_cns <- sapply(cns, function(y) identical(y[1, ], y[2, ]))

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
