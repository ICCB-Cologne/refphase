#' Write SNP data to a file, including phasing data
#'
#' @param snps list of GPos objects with SNP data
#' @param file filename to save the file. Output is done using
#'   readr::write_tsv, which automatically compresses outputs with the
#'   appropriate extension (.gz, .bz2 or .xz currently) See readr::write_tsv for
#'   details
#' @importFrom readr write_tsv
#' @export
#' 
write_snps <- function(snps, file) {

  # "from" = "to"
  columns_to_rename <- c(
    "seqnames" = "chrom"
  )

  d <- NULL
  for (sample_id in names(snps)) {
    d <- rbind(d, data.frame(sample_id = sample_id, as.data.frame(snps[[sample_id]])))
  }
  d <- rename(d, columns_to_rename)

  columns_to_save <- c(
    "sample_id",
    "chrom",
    "pos",
    "baf",
    "logr",
    "germline_zygosity",
    "phasing"
  )

  d_filt <- d[, columns_to_save]
  invisible(write_tsv(d_filt, file = file))
}
