# refphase

A simple R package for reference phasing multi-region copy number segmentations.

## Installation

You can install the development version of this package using the `devtools` package:

``` r
library(devtools)
devtools::install_github("refphase/refphase")
```

## Quick Start

This is a basic example which shows you how to use refphase on a set of samples
that have been segmented.

``` r
library(refphase)

# Prepare a sample data table
patient <- "CB1001"
sample_csv <- "
sample_id,segmentation,snps
CB1001-17-D01-X1,./input/segs/CB1001-17-D01-X1/CB1001-17-D01-X1_segments.txt,./input/snps/CB1001-17-D01-X1.seqz.gz
CB1001-11-D01-X1,./input/segs/CB1001-11-D01-X1/CB1001-11-D01-X1_segments.txt,./input/snps/CB1001-11-D01-X1.seqz.gz
CB1001-16-D01-X1,./input/segs/CB1001-16-D01-X1/CB1001-16-D01-X1_segments.txt,./input/snps/CB1001-16-D01-X1.seqz.gz
"
sample_data <- read.csv(text = sample_csv, stringsAsFactors = FALSE)

# You can also read this from a file
# sample_data <- read.csv("samples.csv", header = TRUE)

# Start using refphase here:

# Pre-load all experimental data and sample metadata
exp <- refphase_load(sample_data)

# Run refphase on the experimental data
results <- refphase(exp)

write_segs(results$phased_segs, file = paste0("segmentation-", patient, ".tsv"))

# Plot the results
pdf("genome.pdf")
plot_genome(results$phased_snps, results$phased_segs)
dev.off()

pdf("chromosomes.pdf")
plot_all_chromosomes(results$phased_snps, list(refphase = results$phased_segs, orig = exp$segs))
dev.off()

```

## Example Workflow

This is an example of a more complete, though very simple, workflow starting
with mapped reads and ending with copy numbers segmentations that have been
phased using refphase.

Before starting, there are a few programs you'll need to have installed. One
easy way to install the required applications is using
[conda](https://docs.conda.io/en/latest/):

``` bash
conda create -n refphase-demo samtools tabix bcftools
conda activate refphase-demo
```

Now that we have everything installed, the first step of the analysis is to use
our normal sample to identify germline variants in the patient.

``` bash
$ samtools faidx reference.fa
$ samtools index normal.bam
$ samtools index sample1.bam
$ samtools index sample2.bam
$ samtools index sample3.bam
$ bcftools mpileup -Ou -f reference.fa normal.bam | bcftools call -mv -Ob -o germline-variants.bcf
```

Now that we have germline variants, we want to pile up reads from all of our
tumor samples at these positions.

``` bash
$ bcftools query --format '%CHROM\t%POS\n' germline-variants.bcf | bgzip -c > germline-variants.pos.gz
$ bgzip --reindex germline-variants.pos.gz
$ export SAMPLES=( normal sample1 sample2 sample3 )
$ for sample in ${SAMPLES[@]}; do
     bcftools mpileup --regions-file germline-variants.pos.gz --fasta-ref reference.fa --annotate FORMAT/AD ${sample}.bam > ${sample}.mpileup.bcf
     bcftools query --format "%CHROM\t%POS\t[%AD{0}]\t[%AD{1}]\n" ${sample}.mpileup.bcf | gzip -c > ${sample}.mpileup.gz
done
```

The next step is to do copy number segmentation. For this example we will use
[ASCAT](https://github.com/Crick-CancerGenomics/ascat). ASCAT requires the
input to be preprocessed, converting the read depths per germline SNP position
to B-allele frequencies (BAF) and log depth ratio between the tumor and normal
(logR). So first we do that preprocessing in R:

``` r

library(readr)
library(gtools)

chrom2integer <- function(x) {
  print(unique(x))
  as.integer(gsub("M", "25", gsub("X", "23", gsub("Y", "24", gsub("chr", "", x)))))
}

column_names <- c("chrom", "pos", "ref", "alt")
normal <- as.data.frame(read_tsv("normal.mpileup.gz", col_names = column_names, progress = FALSE))

tumor_samples <- c("sample1", "sample2", "sample3")
for (tumor_sample in tumor_samples) {
  tumor <- as.data.frame(read_tsv(paste0(tumor_sample, ".mpileup.gz"), col_names = column_names, progress = FALSE))

  # Merge tumor and normal samples to only keep the positions that are shared
  # between both samples
  merged <- merge(normal, tumor, by = c("chrom", "pos"), suffixes = c("_normal", "_tumor"))

  merged$pos <- as.integer(merged$pos)
  merged <- merged[order(chrom2integer(merged$chrom), merged$pos), ]

  total_reads_tumor <- sum(merged$alt_tumor, na.rm = TRUE) + sum(merged$ref_tumor, na.rm = TRUE)
  total_reads_normal <- sum(merged$alt_normal, na.rm = TRUE) + sum(merged$ref_normal, na.rm = TRUE)

  merged$baf_tumor <- merged$alt_tumor / (merged$alt_tumor + merged$ref_tumor)
  merged$logr_tumor <- log2(((merged$alt_tumor + merged$ref_tumor) / total_reads_tumor) / ((merged$alt_normal + merged$ref_normal) / total_reads_normal))

  merged$baf_normal <- merged$alt_normal / (merged$alt_normal + merged$ref_normal)

  # logR of normal should always be 0
  merged$logr_normal <- merged$logr_tumor
  merged$logr_normal[] <- 0

  ## Remove NAs and +/-Inf
  keep_numeric <- apply(merged[, c("logr_tumor", "logr_normal", "baf_normal", "baf_tumor")], 1, function(x) all(unlist(Map(is.finite, x))))
  merged <- merged[keep_numeric, ]

  # Write the specific tsv format that we can later use with refphase
  # Set positions with germline BAF < 0.1 or BAF > 0.9 as germline homozygous,
  # and the rest as heterozygous
  write.table(data.frame(chrom = merged$chrom, pos = merged$pos, baf = merged$baf_tumor, logr = merged$logr_tumor, germline_zygosity = ifelse(abs(merged$baf_normal - 0.5) > 0.4, "hom", "het")), file = paste0(tumor_sample, "_refphase_snps.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  # ASCAT only takes integer chromosome names
  merged$chrom <- gsub("Y", "24",
                  gsub("X", "23",
                  gsub("chr", "", merged$chrom)))

  # Write the strange input format files that ASCAT expects
  rownames(merged) <- paste0("SNP", seq_len(nrow(merged)))
  write.table(data.frame(chrs = merged$chrom, pos = merged$pos, sample = merged$baf_tumor, row.names = rownames(merged)), file = paste0(tumor_sample, "_baf_tumor.tsv"), sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

  # Tumor
  dat <- data.frame(chrs = merged$chrom, pos = merged$pos, sample = merged$baf_tumor, row.names = rownames(merged))
  colnames(dat)[[3]] <- tumor_sample

  write.table(dat, file = paste0(tumor_sample, "_baf_tumor.tsv"), sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

  dat[[tumor_sample]] <- merged$logr_tumor
  write.table(dat, file = paste0(tumor_sample, "_logr_tumor.tsv"), sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

  # Normal
  dat[[tumor_sample]] <- merged$baf_normal
  write.table(dat, file = paste0(tumor_sample, "_baf_normal.tsv"), sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

  dat[[tumor_sample]] <- merged$logr_normal
  write.table(dat, file = paste0(tumor_sample, "_logr_normal.tsv"), sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

}
```

And then process each sample with ASCAT:

``` r
library(ASCAT)

tumor_samples <- c("sample1", "sample2", "sample3")

# Do some extra work to create a table that will be needed when we run refphase in the next step. This is not needed by ASCAT itself.
refphase_sample_data <- data.frame(sample_id = tumor_samples, segmentation = paste0(tumor_samples, "_refphase_segs.tsv"), snps = paste0(tumor_samples, "_refphase_snps.tsv"), purity = NA, ploidy = NA, row.names = tumor_samples)

for (tumor_sample in tumor_samples) {
  ascat_bc <- ascat.loadData(Tumor_LogR_file = paste0(tumor_sample, "_logr_tumor.tsv"),
                             Tumor_BAF_file = paste0(tumor_sample, "_baf_tumor.tsv"),
                             Germline_LogR_file = paste0(tumor_sample, "_logr_normal.tsv"),
                             Germline_BAF_file = paste0(tumor_sample, "_baf_normal.tsv"))
  ascat.plotRawData(ascat_bc)
  ascat_bc <- ascat.aspcf(ascat_bc)
  ascat.plotSegmentedData(ascat_bc)
  ascat_output <- ascat.runAscat(ascat_bc, gamma = 1.0)
  segs <- ascat_output$segments

  # Save the segmentation in the default ASCAT format
  write.table(segs, file = paste0(tumor_sample, "_segments.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

  refphase_sample_data[tumor_sample, "purity"] <- ascat_output$aberrantcellfraction[[1]]
  refphase_sample_data[tumor_sample, "ploidy"] <- ascat_output$ploidy[[1]]
}

write.table(refphase_sample_data, file = "refphase-sample-data.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
```

Now we have an initial copy number segmentation for each tumor sample, and we're ready to run refphase, plot the results, and save the phased segmentation.

``` r
library(refphase)

# Prepare a sample data table
patient <- "examplepatient"
sample_data <- read.delim("refphase-sample-data.tsv", stringsAsFactors = FALSE)

# Pre-load all experimental data and sample metadata
exper <- refphase_load(sample_data, segs_format = "refphase", snps_format = "refphase")

# (Optional) If your data shows reference bias, which presents itself as BAFs
# in regions with a balanced copy number that are systematically shifted away
# from 0.5 (usually something like 0.47), this can try to correct for that.
exper <- center_baf(exper)

# (Optional) Fit SNP logr data to improve copy number re-estimation in refphase,
# when using the default ASCAT formula-based method fo re-estimating copy
# numbers
exper <- fit_logr_to_ascat(exper)

# Run refphase on the experimental data
results <- refphase(exper)

write_segs(results$phased_segs, file = paste0(patient, "-refphase-segmentation.tsv"))

# Ploidy might have changed, if we have updated any copy numbers
write.table(results$sample_data, file = paste0(patient, "-refphase-sample-data-updated.tsv"), sep = "\t", row.names = FALSE)

# Plot the results
pdf(paste0(patient, "-refphase-genome.pdf"), width = 10, height = 4 * nrow(sample_data))
plot_genome(exper$sample_data, results$phased_snps, results$phased_segs)
dev.off()

pdf(paste0(patient, "-refphase-chromosomes.pdf"), width = 10, height = 2 + 4 * nrow(sample_data))
plot_all_chromosomes(exper$sample_data, results$phased_snps, list(refphase = results$phased_segs, orig = exper$segs))
dev.off()

```

