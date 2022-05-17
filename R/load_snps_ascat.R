# -------------------------------------------------------------------------
# ASCAT input format
#
# Read BAF and logR values from an ASCAT R object containing an ascat.bc
# object
#
load_snps_ascat <- function(samples, het_only = FALSE, homozygous_cutoff = 0.7) {
  all_snps <- list()
  input_files <- samples$snps
  names(input_files) <- samples$sample_id

  for (samp in names(input_files)) {
    input_file <- input_files[[samp]]

    if (grepl(".rds", input_file, ignore.case = FALSE, fixed = TRUE)){

      ascat_data <- readRDS(input_file)
      gpos <- GPos(
      seqnames = Rle(ascat_data$SNPpos$chrom),
      pos = ascat_data$SNPpos$pos,
      baf = ascat_data$Tumor_BAF$baf,
      logr = ascat_data$Tumor_LogR[[1]],
      germline_zygosity = ifelse(is.na(ascat_data$Germline_BAF$baf) | abs(0.5 - ascat_data$Germline_BAF$baf) >= (homozygous_cutoff / 2), "hom", "het")
      )

    } else {
      e <- new.env()
      load(input_file, envir = e)
      ascat_data <- e$ascat.bc
      str(ascat_data, max=1)
      print(length(Rle(ascat_data$SNPpos$chrom)))
      print(length(ascat_data$SNPpos$pos))
      print(length(ascat_data$Tumor_BAF$BAF))
      print(length(ascat_data$Tumor_LogR[[1]]))
      print(length(ascat_data$Germline_BAF$BAF))
      gpos <- GPos(
        seqnames = Rle(ascat_data$SNPpos$chrom),
        pos = ascat_data$SNPpos$pos,
        baf = ascat_data$Tumor_BAF[[1]],
        logr = ascat_data$Tumor_LogR[[1]],
        germline_zygosity = ifelse(is.na(ascat_data$Germline_BAF[[1]]) | abs(0.5 - ascat_data$Germline_BAF[[1]]) >= (homozygous_cutoff / 2), "hom", "het")
      )

    }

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
