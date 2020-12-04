stats_msai <- function(segs) {

  msai <- sapply(segs, function(seg) {
    mcols(seg)$is_msai
  })
  per_seg_msai <- apply(msai, 1, any)

  message("Number of segments with MSAI: ", sum(per_seg_msai), "/", length(per_seg_msai), " (", round(100.0 * sum(per_seg_msai)/length(per_seg_msai), 2), "%)")
  message("Number of bp in segments with MSAI: ", sum(as.numeric(width(segs[[1]][per_seg_msai]))), "/", sum(as.numeric(width(segs[[1]]))), " (", round(100.0 * sum(as.numeric(width(segs[[1]][per_seg_msai])))/sum(as.numeric(width(segs[[1]]))), 2), "%)")
}

stats_new_ai <- function(results) {

  segs_old <- results$joint_segs
  segs_new <- results$phased_segs

  total_new_ai <- 0

  for (sample_id in names(segs_old)) {
    old_samp <- segs_old[[sample_id]]
    new_samp <- segs_new[[sample_id]]

    # Normalize metadata column with copy number information
    new_samp <- major_to_ab(new_samp)
    old_samp <- major_to_ab(old_samp)

    balanced_in_old <- mcols(old_samp)$cn_a == mcols(old_samp)$cn_b
    not_balanced_in_new <- mcols(new_samp)$cn_a != mcols(new_samp)$cn_b

    new_ai <- sum(balanced_in_old & not_balanced_in_new)
    message("(Sample: ", sample_id, ") Segments with newly identified allelic imbalance: ", new_ai)

    total_new_ai <- total_new_ai + new_ai
  }
  message("(Total) Segments with newly identified allelic imbalance: ", total_new_ai)
}

stats_changed <- function(results) {

  segs <- results$phased_segs

  total_segments_changed <- 0
  total_bp_changed <- 0

  for (sample_id in names(segs)) {
    samp_segs <- segs[[sample_id]]

    segs_changed <- sum(samp_segs$was_cn_updated)
    bp_changed <- sum(as.numeric(width(samp_segs[mcols(samp_segs)$was_cn_updated])))

    message("(Sample: ", sample_id, ") Segments with changed copy number: ", segs_changed)
    message("(Sample: ", sample_id, ") Number of base pairs in changed regions: ", bp_changed)

    total_segments_changed <- total_segments_changed + segs_changed
    total_bp_changed <- total_bp_changed + bp_changed

  }

  message("(Total) Segments with changed copy number: ", total_segments_changed)
  message("(Total) Number of base pairs in changed regions: ", total_bp_changed)

}

