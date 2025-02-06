#' Loads RefphaseData class for all samples (contains segmentations, SNPs, purity and ploidy)
#'
#' There are three ways to load in data for refphase: ascat segments, sequenza segments and TSV files
#' See README for more information
#'
#' @param data_format File format of the segmentation data (options: "ascat", "ascat2", "ascat3", "tsv", "sequenza")
#' @param samples List of sample labels
#' @param ascat_input Ascat input object (default = NULL)
#' @param ascat_output Ascat output object (default = NULL)
#' @param sequenza_input_folder Folder containing all sequenza input files (default = NULL)
#' @param sequenza_input_postfix Postfix of all sequenza input files (default = NULL)
#' @param sequenza_output_folder Folder containing all sequenza outputs (default = NULL)
#' @param tsv_prefix Prefix of tsv-files (default = NULL)
#' @param het_only If TRUE, only load heterozygous SNPs (default = FALSE)
#' @param homozygous_cutoff Threshold above which to consider SNPs to be heterozygous. Does not work
#' for sequenza input as sequenza uses its own routine for heterzygosity detection (default = 0.7)
#' @return RefphaseInput object
#' @export
#' @importFrom logging loginfo
refphase_load <- function(data_format, samples, ascat_input = NULL, ascat_output = NULL,
                          tsv_prefix = NULL, het_only = FALSE, homozygous_cutoff = 0.7) {

  if (data_format == "tsv") {
    logging::loginfo("Loading data from TSVs.")
    if (is.null(tsv_prefix)) {
      stop(paste0("data_format == tsv but tsv_prefix is NULL"))
    }
    data <- refphase_load_tsv(samples, tsv_prefix, homozygous_cutoff = homozygous_cutoff)

  } else if (data_format == "ascat" || data_format == "ascat2") {
    logging::loginfo("Loading data from ascat (version 2) object.")
    logging::loginfo("Note that you have selected data_format == 'ascat' which requires output from ascat version 2 and does not work on ascat version 3")
    if (is.null(ascat_input) || is.null(ascat_output)) {
      stop(paste0("data_format == ascat or data_format == ascat2 but ascat_input or ascat_output is NULL"))
    }
    data <- refphase_load_ascat_v2(samples, ascat_input, ascat_output, homozygous_cutoff = homozygous_cutoff)
  
  } else if (data_format == "ascat3") {
    logging::loginfo("Loading data from ascat (version 3) object.")
    if (is.null(ascat_input) || is.null(ascat_output)) {
      stop(paste0("data_format == ascat3 but ascat_input or ascat_output is NULL"))
    }
    data <- refphase_load_ascat_v3(samples, ascat_input, ascat_output, homozygous_cutoff = homozygous_cutoff)
  
  } else if (data_format == "sequenza") {
    loginfo("Loading data from sequenza object.")
    data <- refphase_load_sequenza()
  
  } else {
    stop(paste0("data_format not recognized. Has to be in ['tsv', 'ascat', 'ascat2', 'ascat3']"))
  }

  data$segs <- format_segs(data$segs, samples)
  data$snps <- format_snps(data$snps, samples, het_only = het_only)

  data$sample_data <- sample_data_from_ploidy_purity(samples, data$ploidy, data$purity)
  class(data) <- "RefphaseInput"

  data
}


#' SNPs formatting common to all loading methods
#'
#' @param snps List of SNPs per sample
#' @param samples List of samples
#' @return het_only Boolean whether to only keep heterozygous SNPs
#' @importFrom GenomicRanges mcols
format_snps <- function(snps, samples, het_only = FALSE) {
  for (sample in samples) {
    # Mask non-hz SNPs with NA
    GenomicRanges::mcols(snps[[sample]])$baf[GenomicRanges::mcols(snps[[sample]])$germline_zygosity != "het"] <- NA
    # Only keep heterozygous positions
    if (isTRUE(het_only)) {
      snps[[sample]] <- snps[[sample]][GenomicRanges::mcols(snps[[sample]])$germline_zygosity == "het"]
    }
  }

  snps <- GenomicRanges::GRangesList(snps, compress = FALSE)
  snps <- intersect_all_snps(snps)

  names(snps) <- samples

  snps
}


#' Discards SNPs that are not present in every single sample
#'
#' @param snps GRangesList with snps
#' @export
#' @return Updated snps list
#' @importFrom IRanges subsetByOverlaps
intersect_all_snps <- function(snps) {

  intersected_snps <- IRanges::subsetByOverlaps(snps[[1]], snps[[2]])
  if (length(snps) >= 3) {
    for (sample in names(snps)[3:length(snps)]) {
      intersected_snps <- IRanges::subsetByOverlaps(intersected_snps, snps[[sample]])
    }
  }
  for (sample in names(snps)) {
    snps[[sample]] <- IRanges::subsetByOverlaps(snps[[sample]], intersected_snps)
  }

  snps
}


#' Segments formatting common to all loading methods
#'
#' @param segs List of segments per sample
#' @param samples List of samples
#' @importFrom GenomicRanges GRangesList
format_segs <- function(segs, samples) {
  if (any(segs$start > segs$end)) {
    stop("Error: Start position in segmentation must be <= end position")
  }

  segs <- GenomicRanges::GRangesList(segs, compress = FALSE)
  names(segs) <- samples

  segs
}


#' Create Refphase input object from ASCAT version 3 output
#'
#' @param samples List of samples
#' @param ascat_input Ascat input object (output from ASCAT::ascat.loadData)
#' @param ascat_output Ascat output object (output from ASCAT::ascat.runAscat)
#' @param homozygous_cutoff Cutoff for homozygous SNPs. Defaults to 0.7
#' @importFrom GenomicRanges makeGRangesFromDataFrame
refphase_load_ascat_v3 <- function(samples, ascat_input, ascat_output, homozygous_cutoff = 0.7) {

  validate_ascat_data(samples, ascat_input, ascat_output)
  data <- list("segs" = list(), "snps" = list(), "purity" = list(), "ploidy" = list())

  for (sample in samples) {
    cur_ascat_input <- ascat_input[[sample]]
    cur_ascat_output <- ascat_output[[sample]]

    # 1) SNPs
    cur_chroms <- format_chromosomes(cur_ascat_input$SNPpos$Chromosome)
    cur_snps <- GPos(
      seqnames = Rle(cur_chroms),
      pos = cur_ascat_input$SNPpos$Position,
      baf = cur_ascat_input$Tumor_BAF[[1]],
      logr = cur_ascat_input$Tumor_LogR[[1]],
      germline_zygosity = ifelse(is.na(cur_ascat_input$Germline_BAF[[1]]) |
        abs(0.5 - cur_ascat_input$Germline_BAF[[1]]) >= (homozygous_cutoff / 2), "hom", "het")
    )

    data$snps[[sample]] <- cur_snps

    # 2) Segments
    cur_segs <- cur_ascat_output$segments
    names(cur_segs) <- c("sample_id", "chrom", "start", "end", "cn_major", "cn_minor")
    cur_segs$chrom <- format_chromosomes(cur_segs$chrom)
    cur_segs$sample_id <- sample

    cur_segs <- GenomicRanges::makeGRangesFromDataFrame(cur_segs,
      keep.extra.columns = TRUE,
      ignore.strand = TRUE,
      seqnames.field = "chrom",
      start.field = "start",
      end.field = "end",
      starts.in.df.are.0based = FALSE
    )

    data$segs[[sample]] <- cur_segs

    # 3) Purity and Ploidy
    data$purity[[sample]] <- cur_ascat_output$aberrantcellfraction[[1]]
    data$ploidy[[sample]] <- cur_ascat_output$ploidy[[1]]
  }

  data
}


#' Create Refphase input object from ASCAT version 2 output
#'
#' @param samples List of samples
#' @param ascat_input Ascat input object (output from ASCAT::ascat.loadData)
#' @param ascat_output Ascat output object (output from ASCAT::ascat.runAscat)
#' @param homozygous_cutoff Cutoff for homozygous SNPs. Defaults to 0.7
#' @importFrom GenomicRanges makeGRangesFromDataFrame
refphase_load_ascat_v2 <- function(samples, ascat_input, ascat_output, homozygous_cutoff = 0.7) {

  validate_ascat_data(samples, ascat_input, ascat_output)
  data <- list("segs" = list(), "snps" = list(), "purity" = list(), "ploidy" = list())

  for (sample in samples) {
    cur_ascat_input <- ascat_input[[sample]]
    cur_ascat_output <- ascat_output[[sample]]

    # 1) SNPs
    cur_chroms <- format_chromosomes(cur_ascat_input$SNPpos$chrom)
    cur_snps <- GPos(
      seqnames = Rle(cur_chroms),
      pos = cur_ascat_input$SNPpos$pos,
      baf = cur_ascat_input$Tumor_BAF$BAF,
      logr = cur_ascat_input$Tumor_LogR[[1]],
      germline_zygosity = ifelse(is.na(cur_ascat_input$Germline_BAF$BAF) |
        abs(0.5 - cur_ascat_input$Germline_BAF$BAF) >= (homozygous_cutoff / 2), "hom", "het")
    )

    data$snps[[sample]] <- cur_snps

    # 2) Segments
    cur_segs <- cur_ascat_output$segments
    names(cur_segs) <- c("sample_id", "chrom", "start", "end", "cn_major", "cn_minor")
    cur_segs$chrom <- format_chromosomes(cur_segs$chrom)
    cur_segs$sample_id <- sample

    cur_segs <- GenomicRanges::makeGRangesFromDataFrame(cur_segs,
      keep.extra.columns = TRUE,
      ignore.strand = TRUE,
      seqnames.field = "chrom",
      start.field = "start",
      end.field = "end",
      starts.in.df.are.0based = FALSE
    )

    data$segs[[sample]] <- cur_segs

    # 3) Purity and Ploidy
    data$purity[[sample]] <- cur_ascat_output$aberrantcellfraction[[1]]
    data$ploidy[[sample]] <- cur_ascat_output$ploidy[[1]]
  }

  data
}


# TODO Write function...
refphase_load_sequenza <- function(samples, homozygous_cutoff = 0.7) {
  stop("refphase_load_sequenza is not implemented yet")
}

sample_data_from_ploidy_purity <- function(samples, ploidy, purity) {
  sample_data <- data.frame("sample_id" = samples,
                            "ploidy" = unname(unlist(ploidy[samples])),
                            "purity" = unname(unlist(purity[samples])))
  sample_data$segmentation <- ""
  sample_data$snps <- ""

  sample_data
}


#' Create Refphase input object from TSV files
#'
#' Requires 3 tsv files that are named <tsv_prefix>segments.tsv, <tsv_prefix>snps.tsv and <purity_ploidy>snps.tsv
#' Required columns are
#'  * segments.tsv: sample_id, chrom, start, end, cn_major, cn_minor
#'  * snps.tsv: sample_id, chrom, pos, baf, logR
#'  * purity_ploidy.tsv: sample, purity, ploidy
#' @param samples List of samples
#' @param tsv_prefix Prefix for required tsv files
#' @param homozygous_cutoff Cutoff for homozygous SNPs. Defaults to 0.7
#' @importFrom GenomicRanges makeGRangesFromDataFrame
refphase_load_tsv <- function(samples, tsv_prefix, homozygous_cutoff = 0.7) {
  segs <- utils::read.table(paste0(tsv_prefix, "segments.tsv"), sep = "\t", row.names = NULL, header = TRUE)
  snps <- utils::read.table(paste0(tsv_prefix, "snps.tsv"), sep = "\t", row.names = NULL, header = TRUE)
  purity_ploidy <- utils::read.table(paste0(tsv_prefix, "purity_ploidy.tsv"), sep = "\t", header = TRUE)
  row.names(purity_ploidy) <- purity_ploidy$sample

  validate_tsv_data(samples, segs, snps, purity_ploidy)

  data <- list("segs" = list(), "snps" = list(), "purity" = list(), "ploidy" = list())
  for (sample in samples) {
    cur_segs <- segs[segs$sample_id == sample, ]
    cur_snps <- snps[snps$sample_id == sample, ]

    # 1) SNPs
    cur_snps$chrom <- format_chromosomes(cur_snps$chrom)

    if (is.null(cur_snps$germline_zygosity)) {
      cur_snps$germline_zygosity <- ifelse(abs(0.5 - cur_snps$germline_baf) >= (homozygous_cutoff / 2), "hom", "het")
      }

    cur_snps <- GPos(
      seqnames = Rle(cur_snps$chrom),
      pos = cur_snps$pos,
      baf = cur_snps$baf,
      logr = cur_snps$logR,
      germline_zygosity = cur_snps$germline_zygosity 
    )

    data$snps[[sample]] <- cur_snps

    # 2) Segments
    cur_segs$chrom <- format_chromosomes(cur_segs$chrom)

    cur_segs <- GenomicRanges::makeGRangesFromDataFrame(cur_segs,
      keep.extra.columns = TRUE,
      ignore.strand = TRUE,
      seqnames.field = "chrom",
      start.field = "start",
      end.field = "end",
      starts.in.df.are.0based = FALSE
    )

    data$segs[[sample]] <- cur_segs

    # 3) Purity and Ploidy
    data$purity[[sample]] <- purity_ploidy[sample, "purity"]
    data$ploidy[[sample]] <- purity_ploidy[sample, "ploidy"]
  }

  data
}


#' Create segments object from TSV
#'
#' Requires one tsv file required columns: sample_id, chrom, start, end, cn_major, cn_minor
#' @param samples List of samples
#' @param tsv_file Name of tsv file
#' @param homozygous_cutoff Cutoff for homozygous SNPs. Defaults to 0.7
#' @return GenomicRanges::GRangesList object with segments
#' @export
#' @importFrom GenomicRanges makeGRangesFromDataFrame
refphase_load_segments_tsv <- function(tsv_file, homozygous_cutoff = 0.7) {
  segs <- utils::read.table(tsv_file, sep = "\t", row.names = NULL, header = TRUE)
  samples <- unique(segs$sample_id)
  final_segs <- list()

  for (sample in samples) {
    cur_segs <- segs[segs$sample_id == sample, ]
    cur_segs$chrom <- format_chromosomes(cur_segs$chrom)

    cur_segs <- GenomicRanges::makeGRangesFromDataFrame(cur_segs,
      keep.extra.columns = TRUE,
      ignore.strand = TRUE,
      seqnames.field = "chrom",
      start.field = "start",
      end.field = "end",
      starts.in.df.are.0based = FALSE
    )

    final_segs[[sample]] <- cur_segs
  }
  final_segs <- format_segs(final_segs, samples)
  final_segs
}


#' Validates loaded TSV data.frames
validate_tsv_data <- function(samples, segs, snps, purity_ploidy) {
  if(length(samples) < 2) {
    stop("refphase requires more than one sample to run")
  }
  if (any(names(purity_ploidy) != c("sample", "purity", "ploidy")) | any(row.names(purity_ploidy) != samples)) {
    stop("purity_ploidy has to have two columns names 'purity' and 'ploidy' and rownames equal to samples")
  }

  required_columns_snps <- c("sample_id", "chrom", "pos", "baf", "logR")
  required_germline_columns_snps <- c("germline_zygosity", "germline_baf")
  stopifnot(all(required_columns_snps %in% colnames(snps)))
  stopifnot(any(required_germline_columns_snps %in% colnames(snps)))

  if ("germline_zygosity" %in% colnames(snps)) {
    stopifnot(all(snps$germline_zygosity %in% c("hom", "het")))
  }

  required_columns_segs <- c("sample_id", "chrom", "start", "end", "cn_major", "cn_minor")
  stopifnot(all(required_columns_segs %in% colnames(segs)))
}


#' Validates loaded ASCAT input and output
validate_ascat_data <- function(samples, ascat_input, ascat_output) {
  if (any(length(samples) != length(ascat_input) | length(samples) != length(ascat_output))) {
    stop("samples does not have same length as ascat_input or ascat_output")
  }
  if (any(samples != names(ascat_input) | samples != names(ascat_output))) {
    stop("samples differs from names(ascat_input) or names(ascat_output)")
  }
  if(any(c(length(samples) == 1, length(ascat_input) == 1, length(ascat_output) == 1))) {
    stop("refphase requires more than one sample to run")
  }
}


#' Format chromosomes to fit numerical
#'
#' Formatting such that chromosom 1 is "1". Chromosome X and Y are labelled as "X" and "Y", respectively
format_chromosomes <- function(chromosomes) {
  chromosomes <- gsub("(23)|x", "X", chromosomes)
  chromosomes <- gsub("(24)|y", "Y", chromosomes)
  chromosomes <- gsub("(c|C)hr(om)?([0-9XYxy]{1,2})", "\\3", chromosomes)

  stopifnot(gsub("[0-9]{1,2}|[XYxy]", "", chromosomes) == "")

  chromosomes
}


#########################
# LEGACY CODE
#########################

#' Load data for all samples (segmentations, logR and BAF)
#'
#' Note: See other "experiment"-objects in R for a good way to do this.
#' GenomicRanges::SummarizedExperiment for example
#'
#' @param samples a data frame with the following columns:
#' - sample_id
#' - segmentation (path to segmentation in tab-delimited format)
#' - snps (path to snp data)
#' - purity
#' - ploidy
#' @param segs_format File format of the segmentation data (options: "sequenza", "refphase")
#' @param snps_format File format of the SNP data (options: "seqz", "ascat", "refphase")
#' @param verbosity No function only left for legacy reasons
#' @export
#' @return RefphaseInput object
refphase_load_legacy <- function(samples, segs_format, snps_format, verbosity = NULL) {

  validate_sample_data(samples)

  rownames(samples) <- samples$sample_id

  data <- list()
  data$segs <- load_segmentations_legacy(samples, input_format = segs_format)
  data$segs <- GenomicRanges::GRangesList(data$segs, compress = FALSE)
  data$snps <- load_snps_legacy(samples, snps_format)
  data$snps <- GenomicRanges::GRangesList(data$snps, compress = FALSE)
  data$snps <- intersect_all_snps(data$snps)
  data$sample_data <- samples
  class(data) <- "RefphaseInput"

  data
}


load_segmentations_legacy <- function(samples, input_format) {
  if (missing(input_format)) {
    input_format <- guess_segs_format(samples[1, "segmentation"])
  }
  print(paste("Input format for segmentations:", input_format))

  segs <- list()

  if (input_format == "sequenza") {
    segs <- load_segs_sequenza(samples)
  } else if (input_format == "refphase") {
    segs <- load_segs_refphase_legacy(samples)
  } else if (input_format == "fst") {
    segs <- load_segs_refphase_legacy(samples, "fst")
  } else {
    stop(paste("Segmentations: Format not recognized:", input_format))
  }

  segs
}


load_snps_legacy <- function(samples, input_format) {
  if (missing(input_format)) {
    input_format <- guess_snps_format(samples[1, "snps"])
  }
  print(paste("Input format for SNPs:", input_format))

  snps <- list()

  if (input_format == "seqz") {
    snps <- load_snps_seqz(samples)
  } else if (input_format == "ascat") {
    snps <- load_snps_ascat(samples)
  } else if (input_format == "refphase") {
    snps <- load_snps_refphase(samples)
  } else {
    stop(paste0("SNPs: Format not recognized: ", input_format))
  }

  snps
}


#' Load segmentations into a GRangesList object
#' @param samples Sample information containing sample_id and segmentation path
#' @return GRangesList object containing input segmentations with copy numbers
#' as metadata (columns = cn_major, cn_minor)
load_segs_refphase_legacy <- function(samples, input_format = "tab_delimited") {
  required_columns <- c("chrom", "start", "end", "cn_major", "cn_minor")
  metadata_columns <- c("cn_major", "cn_minor")
  segs_list <- list()

  for (i in seq_len(nrow(samples))) {
    sample_id <- samples$sample_id[[i]]

    if (input_format == "tab_delimited") {
      segments <- utils::read.delim(samples[i, "segmentation"], stringsAsFactors = FALSE)
    } else if (input_format == "fst") {
      region_one_seg <- read_fst(samples[i, "segmentation"])
      pull_cols_vec <- c("chrom", "start", "stop", "nMajor", "nMinor")
      rename_cols_vec <- c("chrom", "start", "end", "cn_major", "cn_minor")
      segments <- region_one_seg[, pull_cols_vec]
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
      loginfo("Missing column in segmentation file: ", samples[i, "segmentation"])

      loginfo("Wanted:")
      print(required_columns)
      loginfo("Found in file:")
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

  segs_list
}
