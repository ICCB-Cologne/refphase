#' Format refphase object as a string
#'
#' @param x refphase output object
#' @method format RefphaseOutput
#' @export
format.RefphaseOutput <- function(x, ...) {
  refobj <- x
  nsamples <- nrow(refobj$sample_data)
  nchromosomes <- length(GenomeInfoDb::seqlevelsInUse(refobj$phased_segs[[1]]))
  nsegments <- length(refobj$phased_segs[[1]])
  maxcn <- 0
  maxidx <- 0
  maxsamp <- 0
  maxsampname <- ""
  for (i in seq_len(length(refobj$phased_segs))) {
    totalcn <- GenomicRanges::mcols(refobj$phased_segs[[i]])$cn_a +
      GenomicRanges::mcols(refobj$phased_segs[[i]])$cn_b
    maxtmpcn <- max(totalcn)
    if (maxtmpcn > maxcn) {
      maxcn <- maxtmpcn
      maxidx <- which.max(totalcn)
      maxsamp <- i
      maxsampname <- names(refobj$phased_segs)[i]
    }
  }
  maxobj <- refobj$phased_segs[[maxsamp]][maxidx, ]

  text <- c(
    sprintf("Refphase output for run %s with unique ID: %s", refobj$name, refobj$hash),
    sprintf("%d samples: %s", nsamples, paste(refobj$sample_data$sample_id, collapse = ", ")),
    sprintf("%d chromosome(s), %d segments", nchromosomes, nsegments),
    sprintf("Highest CN=%d in sample %s (chr. %s:%d-%d)", round(maxcn), maxsampname, seqnames(maxobj), start(maxobj), end(maxobj))
  )
  invisible(paste0(text, collpase = "\n"))
}


format.RefphaseInput <- function(x, ...) {
  refobj <- x

  nr_snps <- lapply(refobj$snps, length)

  text <- c(
    sprintf("Refphase input with %s samples", length(refobj$snps)),
    sprintf("%s segments per sample", length(refobj$segs[[1]])),
    sprintf(
      "Average number of snps per sample %s (min: %s, max: %s)", mean(unlist(nr_snps)),
                    min(unlist(nr_snps)), max(unlist(nr_snps))
    )
  )
  invisible(paste0(text, collpase = "\n"))
}