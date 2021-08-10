#' Write the patient summary consensus events and events by genome proportion to two standardized tsv formats
#'
#' @param summary patient summary object
#' @param prefix filename prefix to save the file. Output is done using
#'   readr::write_tsv, which automatically compresses outputs with the
#'   appropriate extension (.gz, .bz2 or .xz currently) See readr::write_tsv for
#'   details
#' @importFrom readr write_tsv
#' @export

write_patient_summary <- function(summary, prefix) {

  # first extracting the patient consensus events
  savefile1 <- paste0(prefix, "-consensus_events.tsv")
  write_summary_consensus_events(summary, savefile1)

  # next extracting the events by genome proportion
  savefile2 <- paste0(prefix, "-genome_proportions.tsv")
  write_summary_genome_proportions(summary, savefile2)
}

write_summary_consensus_events <- function(summary, file) {
  # "from" = "to"
  columns_to_rename <- c(
    "seqnames" = "chrom"
  )
  d1 <- summary[[1]]
  d1 <- rename(d1, columns_to_rename)

  write.table(d1, file = file, sep = "\t", quote = FALSE, row.names = FALSE)
  # invisible(write_tsv(d_filt, path = file))
}

write_summary_genome_proportions <- function(summary, file) {
  d2 <- as.data.frame(summary[[2]][[1]])

  write.table(d2, file = file, sep = "\t", quote = FALSE, row.names = FALSE)
  # invisible(write_tsv(d_filt, path = file))
}
