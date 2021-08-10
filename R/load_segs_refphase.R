#' Load segmentations into a GRangesList object
#' @param samples Sample information containing sample_id and segmentation path
#' @return GRangesList object containing input segmentations with copy numbers
#' as metadata (columns = cn_major, cn_minor)
load_segs_refphase <- function(samples, input_format = "tab_delimited") {
  required_columns <- c("chrom", "start", "end", "cn_major", "cn_minor")
  metadata_columns <- c("cn_major", "cn_minor")
  segs_list <- list()

  for (i in seq_len(nrow(samples))) {
    sample_id <- samples$sample_id[[i]]

    if (input_format == "tab_delimited") {
      segments <- utils::read.delim(samples[i, "segmentation"])
    } else if (input_format == "fst") {
      region_one_seg <- read_fst(samples[i, "segmentation"])
      pull_cols_vec <- c("chrom", "start", "stop", "nMajor", "nMinor")
      rename_cols_vec <- c("chrom", "start", "end", "cn_major", "cn_minor")
      segments <- region_one_seg[, pull_cols_vec]
      segments$chrom <- gsub("chr", "", segments$chrom)
      print(segments)
      segments <- segments[complete.cases(segments), ]

      colnames(segments) <- rename_cols_vec
    }

    if (any(segments$start > segments$end)) {
      warning("Error: Start position in segmentation must be <= end position")
      warning("Input file: ", samples[i, "segmentation"])
      print(segments[segments$start > segments$end, ])
      quit(save = "no")
    }

    # Make sure we have the columns that we need
    if (!all(required_columns %in% colnames(segments))) {
      message("Missing column in segmentation file: ", samples[i, "segmentation"])

      message("Wanted:")
      print(required_columns)
      message("Found in file:")
      print(colnames(segments))
      stopifnot(FALSE)
    }

    segs_list[[sample_id]] <- GenomicRanges::makeGRangesFromDataFrame(segments,
      keep.extra.columns = TRUE,
      ignore.strand = TRUE,
      seqnames.field = "chrom",
      start.field = "start",
      end.field = "end",
      starts.in.df.are.0based = FALSE
    )

    # Only keep the metadata columns that we need
    mcols(segs_list[[sample_id]]) <- mcols(segs_list[[sample_id]])[, metadata_columns]
  }

  GenomicRanges::GRangesList(segs_list)
}
