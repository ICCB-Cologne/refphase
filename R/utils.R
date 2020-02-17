#' Convert "chr1"-style chromosome names to integers
#'
#' chr1 -> 1, ..., chrX -> 23, chrY -> 24
#' @param chrom a vector of chr1-style chromosome names
#' @return an integer vector of chromosome numbers of the same length as chrom
chrom2integer <- function(chrom) {
  return(as.integer(gsub("Y", "24",
    gsub("X", "23",
      gsub("chr", "", chrom, fixed = TRUE),
      fixed = TRUE
    ),
    fixed = TRUE
  )))
}
