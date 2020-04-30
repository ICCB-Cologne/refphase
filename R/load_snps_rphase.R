# -------------------------------------------------------------------------
# Rphase input format
#
# Read BAF and logR values from a simple tab-delimited format that contains
# only the following columns (in this order):
#
# * chrom
# * pos
# * baf
# * logr
# * germline_zygosity
#
load_snps_rphase <- function(samples, het_only = FALSE) {
  required_columns <- c("chrom", "pos", "baf", "logr", "germline_zygosity")
  col_types <- "ciddc"

  all_snps <- list()

  input_files <- samples$snps
  names(input_files) <- samples$sample_id

  for (samp in names(input_files)) {
    input_file <- input_files[[samp]]

    snp_data <- readr::read_tsv(input_file,
      col_types = col_types,
      progress = FALSE,
      col_names = required_columns,
      skip = 1
    )

    # Only keep heterozygous positions
    if (isTRUE(het_only)) {
      germline_het <- snp_data$zygosity_normal == "het"
      snp_data <- snp_data[germline_het, ]
    }

    # FIXME: Stop modifying chomosome names
    chrom <- chrom2integer(seqz_data$chrom)

    # Mask non-hz SNPs with NA
    seqz_data$baf[seqz_data$germline_zygosity != "het"] <- NA

    all_snps[[samp]] <- GenomicRanges::makeGRangesFromDataFrame(
      seqz_data,
      seqnames.field = "chrom",
      start.field = "pos",
      end.field = "pos",
      keep.extra.columns = TRUE,
      starts.in.df.are.0based = FALSE
    )
  }

  GenomicRanges::GRangesList(all_snps)
}
