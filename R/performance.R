##' @param data CN segmentation that we are evaluating
##' @param reference CN segmentation that we consider to be the true CN values
##' @return a list of performnace values, one for each performance measure
#performance <- function(data, reference, measure = "accuracy_bp") {
#
#  results <- list()
#  for (m in measure) {
#    results[[m]] <-
#  }
#
#  results
#}

perf_accuracy_bp_msai <- function(seg, ref) {

  max_accuracy <- perf_accuracy_bp(seg, ref)
  message("Default accuracy: ", max_accuracy)

  cpn_a <- sapply(seg, function(x) { mcols(x)$cpn_a })
  cpn_b <- sapply(seg, function(x) { mcols(x)$cpn_b })

  # If the number of segments don't match, we'll get a non-matrix object here.
  # This is a hack. In this case just ignore the MSAI switchen for now.
  if (class(cpn_a) != "matrix")
    return(max_accuracy)

  message("CPN A table:")
  print(cpn_a)
  message("CPN B table:")
  print(cpn_b)

  is_msai <- rowSums(cpn_a < cpn_b) > 0
  print(is_msai)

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
    }
  }
  max_accuracy
}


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
