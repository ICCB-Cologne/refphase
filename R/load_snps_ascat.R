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

    gpos <- GPos(seqnames = Rle(ascat_data$SNPpos$chrom),
                 pos = ascat_data$SNPpos$pos,
                 baf = ascat_data$Tumor_BAF$BAF,
                 logr = ascat_data$Tumor_LogR[[1]],
                 germline_zygosity = ifelse(is.na(ascat_data$Germline_BAF$BAF) | abs(0.5 - ascat_data$Germline_BAF$BAF) >= 0.45, "hom", "het"))

    # Mask non-hz SNPs with NA
    mcols(gpos)$baf[mcols(gpos)$germline_zygosity != "het"] <- NA

    # Only keep heterozygous positions
    if (isTRUE(het_only)) {
      gpos <- gpos[mcols(gpos)$germline_zygosity == "het"]
    }

    all_snps[[samp]] <- gpos
  }

  all_snps
}
