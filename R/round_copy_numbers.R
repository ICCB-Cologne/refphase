#' Round cn_a and cn_b to nearest integer and create fractional copy number columns for segments
#'
#' @param segs copy number segmentation from phase_cn step
#' @return segs with rounded copy numbers in columns cn_a_integer and cn_b_integer
#' @export
#' @importFrom GenomicRanges mcols
round_copy_numbers <- function(segs) {
    # TODO: lapply
    for (sample in names(segs)) {
        GenomicRanges::mcols(segs[[sample]])[["cn_a_integer"]] <- round(
            GenomicRanges::mcols(segs[[sample]])[["cn_a"]], 0
        )
        GenomicRanges::mcols(segs[[sample]])[["cn_b_integer"]] <- round(
            GenomicRanges::mcols(segs[[sample]])[["cn_b"]], 0
        )
    }
    segs
}
