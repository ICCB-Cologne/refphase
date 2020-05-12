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
      snp_data <- snp_data[snp_data$zygosity_normal == "het", ]
    }

    gpos <- GPos(seqnames = Rle(chrom),
                 pos = snp_data$pos,
                 baf = snp_data$baf,
                 logr = snp_data$logr,
                 germline_zygosity = snp_data$germline_zygosity)

    # Mask non-hz SNPs with NA
    mcols(gpos)$baf[mcols(gpos)$germline_zygosity != "het"] <- NA

    all_snps[[samp]] <- gpos
  }

  GenomicRanges::GRangesList(all_snps)
}
