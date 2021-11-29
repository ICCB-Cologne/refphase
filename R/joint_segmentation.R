#' Create a joint segmentation based on the input segmentations of all samples
#'
#' @param segs GRangesList with one segmentation per sample, the input
#' segmentations of each sample
#' @return GRangesList with one segmentation per sample, where every
#' segmentation has identical chr, start and end, and then sample-specific
#' cn_major and cn_minor based on the values in the input segmentation
joint_segmentation <- function(segs) {

  # disjoin() doesn't keep metadata, so we need to add our copy numbers back
  disjoint_segs <- GenomicRanges::disjoin(unlist(segs), with.revmap = TRUE)

  # if start and end of two sample segments coincide artifacts of width 1 are created
  disjoint_segs <- disjoint_segs[GenomicRanges::width(disjoint_segs) > 1]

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
