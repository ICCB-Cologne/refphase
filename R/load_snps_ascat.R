# -------------------------------------------------------------------------
# ASCAT input format
#
# Read BAF and logR values from an ASCAT R object containing an ascat.bc
# object
#
load_snps_ascat <- function(samples, het_only = FALSE) {
  all_snps <- list()

  input_files <- samples$snps
  names(input_files) <- samples$sample_id

  for (samp in names(input_files)) {
    input_file <- input_files[[samp]]

    load(input_file)
    ascat_data <- ascat.bc
    rm(ascat.bc)

    # TODO: make the GRanges object directly to save time/memory
    snp_data <- data.frame(chrom = ascat_data$SNPpos$chrom,
                           pos = ascat_data$SNPpos$pos,
                           baf = ascat_data$Tumor_BAF$BAF,
                           logr = ascat_data$Tumor_LogR[[1]],
                           germline_zygosity = ifelse(is.na(ascat_data$Germline_BAF$BAF) | abs(0.5 - ascat_data$Germline_BAF$BAF) >= 0.45, "hom", "het"))

    # Only keep heterozygous positions
    if (isTRUE(het_only)) {
      germline_het <- snp_data$zygosity_normal == "het"
      snp_data <- snp_data[germline_het, ]
    }

    # Mask non-hz SNPs with NA
    snp_data$baf[snp_data$germline_zygosity != "het"] <- NA

    all_snps[[samp]] <- GenomicRanges::makeGRangesFromDataFrame(
      snp_data,
      seqnames.field = "chrom",
      start.field = "pos",
      end.field = "pos",
      keep.extra.columns = TRUE,
      starts.in.df.are.0based = FALSE
    )
  }

  GenomicRanges::GRangesList(all_snps)
}
