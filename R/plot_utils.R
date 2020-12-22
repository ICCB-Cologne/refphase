# ------------------------------------------------------------------------
# Utility functions for plotting
# ------------------------------------------------------------------------

plot_cn_text <- function(x, y, labels, cex = 1.5, col = "black") {

  text(x = x, y = y, labels = labels, cex = cex * 1.1, col = "white")
  text(x = x, y = y, labels = labels, cex = cex, col = col)

}#end plot_cn_text <- function(

plot_track_axis <- function(xlim) {

  par(mar = c(2, 5, 0, 1))
  plot(y = c(0, 0), x = xlim, xlim = xlim, type = "n", ylab = "", xlab = "", axes = FALSE)
  axis(1, at = NULL)

}#end plot_track_axis <- function


# --------------------------------------------------------------------------

plot_sample_info <- function(sample, ploidy, cellularity) {
  par(mar = c(0, 0, 0, 0))
  plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")

  text(
    x = 0.5, y = 0.5, adj = 0.5,
    labels = paste0(sample, "\n", "purity:", round(cellularity, 2), "  ploidy:", round(ploidy, 2)),
    cex = 1.3, col = "black", srt = 90
  )
}#end plot_sample_info <- function(

plot_summary_track_title <- function(cn_event_type="relative",cn_event_test="mean") {
  par(mar = c(0, 0, 0, 0))
  plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")
  
  if (cn_event_type == "relative") {
    text(
      x = 0.3, y = 0.5, adj = 0.5,
      labels = "Patient Summary", 
      cex = 1, col = "black", srt = 90
    )
    text(
      x=0.6, y=0.5, adj = 0.5,
      labels = paste0("Events relative to ploidy, using ",cn_event_test," logR"),
      cex = 0.5, col = "black", srt = 90
    )
  } else if (cn_event_type == "absolute") {
    text(
      x = 0.3, y = 0.5, adj = 0.5,
      labels = "Patient Summary", 
      cex = 1, col = "black", srt = 90
    )
    text(
      x=0.6, y=0.5, adj = 0.5,
      labels = "Events relative to diploid",
      cex = 0.5, col = "black", srt = 90
    )
  }
  
}#end plot_summary_track_title <- function

plot_chromosome_header <- function(chromosome, cex = 1.5) {
  par(mar = c(0, 0, 0, 0))
  plot(c(0, 1), c(0, 1), ann = FALSE, bty = "n", type = "n", xaxt = "n", yaxt = "n")

  text(
    x = 0.5, y = 0.5, adj = 0.5, labels = paste0("Chromosome: ", chromosome),
    cex = cex, col = "black"
  )
}#end plot_chromosome_header <- function


#' Return the subsegments which have changed copy numbers
#'
#' Returns the portions of the query segmentation that do not have the same
#' copy number in the target segmentation.
#'
#' @param query GRanges object which we want to check for changes
#' @param target GRanges object to compare the query against
#' @return a GRanges object containing segments in the query that have changed
#'   relative to the target object
get_seg_changes_exact <- function(query, target) {

  if ("cn_a" %in% colnames(mcols(query))) {

    mcols(query)$cn_major <- round(mcols(query)$cn_a) #EC added rounding to integer state
    mcols(query)$cn_minor <- round(mcols(query)$cn_b) #EC added rounding to integer state

  }

  if ("cn_a" %in% colnames(mcols(target))) {

    mcols(target)$cn_major <- round(mcols(target)$cn_a) #EC added rounding to integer state
    mcols(target)$cn_minor <- round(mcols(target)$cn_b) #EC added rounding to integer state

  }

  merged_segs <- c(query, target)
  d <- disjoin(merged_segs, with.revmap = TRUE)
  rmap <- mcols(d)$revmap
  cns <- extractList(mcols(merged_segs)[, c("cn_major", "cn_minor")], rmap)

  identical_cns <- sapply(cns, function(y) {
    ifelse(nrow(y) == 2, identical(y[1, ], y[2, ]), FALSE)
  })

  is_changed <- d[!identical_cns]

  is_changed
}#end get_seg_changes_exact <- function



