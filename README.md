# refphase

An R package for reference phasing multi-region copy number segmentations.

**Note: For the unmaintained old version as used in Watkins et al. 2020, Nature, please see [here](http://bitbucket.org/schwarzlab/refphase-legacy).**

## Installation

You can install the development version of this package using the `devtools`
package. While the package is in the initial development and testing stages,
the code is private. In this situation you can either clone the code into a
local directory and install from there. This method is useful if you want to
also edit the code and push changes back to the repository:

``` sh
$ git clone https://bitbucket.org/schwarzlab/refphase.git
```

``` r
library(devtools)
devtools::install_local("refphase")
```

Or directly install the code from bitbucket, providing your user name and
password:

``` r
library(devtools)
devtools::install_bitbucket("schwarzlab/refphase", auth_user = "your bitbucket user name", password = "your password")
```

When the package is made public, it will be directly installable using the following:

``` r
library(devtools)
devtools::install_bitbucket("schwarzlab/refphase")
```

## Quick Start

This is a basic example which shows you how to use refphase on a set of samples
that have been segmented.

``` r
library(refphase)

# Prepare a sample data table
patient <- "patient1"
sample_csv <- "
sample_id,segmentation,snps,purity,ploidy
sample1,./input/segs/patient1/sample1_segs.tsv,./input/snps/patient1/sample1_snps.tsv.gz,0.8,2.1
sample2,./input/segs/patient1/sample2_segs.tsv,./input/snps/patient1/sample2_snps.tsv.gz,0.9,4.3
sample3,./input/segs/patient1/sample3_segs.tsv,./input/snps/patient1/sample3_snps.tsv.gz,0.54,2.6
"
sample_data <- read.csv(text = sample_csv, stringsAsFactors = FALSE)

# You can also read this from a file
# sample_data <- read.csv("samples.csv", header = TRUE)

# Start using refphase here:

# Pre-load all experimental data and sample metadata
exper <- refphase_load(sample_data, segs_format = "refphase", snps_format = "refphase")

# Run refphase on the experimental data
results <- refphase(exper)

write_segs(results$phased_segs, file = paste0("segmentation-", patient, ".tsv"))

# Plot the results
pdf("genome.pdf")
plot_genome(results$sample_data, results$phased_snps, results$phased_segs)
dev.off()

pdf("chromosomes.pdf")
plot_all_chromosomes(results$sample_data, results$phased_snps, list(refphase = results$phased_segs, orig = exper$segs))
dev.off()

```

## File formats

### Input data

There are two main types of data that are needed by refphase for each sample: a
copy number segmentation (e.g. from ASCAT or Sequenza), and BAF and logR values
for SNPs, as well as an indication of which positions are heterozygous.
Additionally a sample data table must be produced to tell refphase which
samples are to be analyzed, the location of SNP and segmentation data for each
sample, as well as the ploidy and purity of each.

Segmentation formats:
- refphase
- sequenza

SNP data formats:
- refphase
- sequenza
- ascat

Note that the chromosome names must match between these files and across
patients, meaning you shouldn't use UCSC-style chromosome names in one (e.g.
chr2) and NCBI-style chromosome names in another (e.g. 2). Chromosome names are
kept as-is, without filtering out any of them and without modifying the names.

### Sample data table

This is a simple data.frame that has one row per sample, and includes the following columns:

- sample\_id
- segmentation
- snps
- purity
- ploidy

where "segmentation" and "snps" are the full paths to segmentation data and snp
data respectively.

Example:

```
sample_id	segmentation	snps	purity	ploidy
sample1	./input/segs/patient1/sample1_segs.tsv	./input/snps/patient1/sample1_snps.tsv	0.8	2.1
sample2	./input/segs/patient1/sample2_segs.tsv	./input/snps/patient1/sample2_snps.tsv	0.9	4.3
sample3	./input/segs/patient1/sample3_segs.tsv	./input/snps/patient1/sample3_snps.tsv	0.54	2.6
```

### refphase segmentation format

This needs to be a tab delimited file, including a header,  with the following
columns:

- chrom
- start
- end
- cn\_major
- cn\_minor

Example:

```
chrom	start	end	cn_major	cn_minor
chr1	129285	826372	2	1
chr1	826431	16486761	1	0
chr1	16490694	16996954	1	1
chr1	17004392	58630666	1	0
chr1	58630796	58634962	1	1
chr1	58660011	68161863	1	0
chr1	68161877	68162373	3	0
chr1	68162674	116373742	1	0
chr1	116389941	125119921	2	1
```

### sequenza segmentation format

This is the output from sequenza. The file is usually called `<samplename>_segments.txt`.

Example:

```
chromosome	start.pos	end.pos	Bf	N.BAF	sd.BAF	depth.ratio	N.ratio	sd.ratio	CNt	A	B	LPP
chr1	69428	16490694	0.0841846801425084	286	0.103775540599156	0.636847194003657	6937	0.243546328089087	1	1	0-7.89928473808901
chr1	16536007	16924560	0.299607517828638	28	0.120183914399654	0.706248127291556	231	0.259588786209733	1	10	-8.19005641908264
chr1	17237472	115768346	0.088985339103264	934	0.0946521097025763	0.590808298013719	21094	0.239757328276689	1	10	-7.02336867642786
chr1	116389941	120449395	0.499284746758341	49	0.0692800009917362	1.04125726362545	1187	0.406650058621383	2	11	-6.73347549842622
```

### refphase SNP data format

A tab-delimited file with one line per SNP, and the following columns:

- chrom
- pos
- baf
- logr
- germline\_zygosity

Example:

```
chrom	pos	baf	logr	germline_zygosity
chr1	129285	0.166666666666667	-0.342589019663682	het
chr1	139213	0.152380952380952	0.346121405895303	het
chr1	139233	0.15625	0.19797936169902	het
chr1	182903	0.8	0.921623577367393	hom
chr1	183020	0.0909090909090909	0.638795302168971	het
chr1	185194	0.5	0.628264634676801	het
chr1	185428	0.545454545454545	0.638795302168971	het
chr1	185451	0.545454545454545	0.630283802313453	het
chr1	185795	0.333333333333333	1.46476590239392	het
```

### seqz SNP data format

SNP data can also be prepared using sequenza's
[seqz-utils](https://sequenza-utils.readthedocs.io/en/latest/commands.html).
The output format is `seqz`, which is essentially a compressed tab delimited
file with one line per SNP. When using this format, refphase will compensate for
different library sizes of each sample by dividing read counts by the total
number of reads across all positions in that sample.

Thresholds for which positions are called germline heterozygous and germline
homozygous need to be set when preparing the files, with the current defaults
of > 0.9 for calling homozygous positions and 0.25 for calling heterozygous
positions. See [sequenza-utils bam2seqz](https://sequenza-utils.readthedocs.io/en/latest/commands.html#bam-mpileup-to-seqz)
documentation for details.

Example:

``` sh
$ zcat sample1.seqz.gz | head
chromosome	position	base.ref	depth.normal	depth.tumor	depth.ratio	Af	Bf	zygosity.normal	GC.percent	good.reads	AB.normal	AB.tumor	tumor.strand
chr1	13110	G	21	33	1.571	1.0	0	hom	58	33	G	.	0
chr1	13116	T	20	30	1.5	1.0	0	hom	58	26	T	.	0
chr1	13118	A	21	33	1.571	1.0	0	hom	58	31	A	.	0
chr1	13273	G	93	131	1.409	1.0	0	hom	62	129	G	.	0
chr1	13284	G	80	119	1.488	1.0	0	hom	62	114	G	.	0
chr1	13380	C	141	191	1.355	1.0	0	hom	50	188	C	.	0
chr1	65974	A	43	64	1.488	1.0	0	hom	38	62	A	.	0
chr1	69428	T	43	47	1.093	0.804	0.196	het	42	46	TG	.	0
chr1	69590	T	39	46	1.179	1.0	0	hom	48	45	T	.	0
```

### ascat SNP data format

An R object from the ASCAT copy number segmentation program that contains SNP data.

Example:

``` r
> library(ASCAT)
> ascat.bc = ascat.loadData("Tumor_LogR.txt","Tumor_BAF.txt","Germline_LogR.txt","Germline_BAF.txt")
> ascat.bc = ascat.aspcf(ascat.bc)
> str(ascat.bc, max = 1)
List of 14
 $ Tumor_LogR          :'data.frame':	883238 obs. of  1 variable:
 $ Tumor_BAF           :'data.frame':	883238 obs. of  1 variable:
 $ Tumor_LogR_segmented: num [1:883238, 1] -0.00448 -0.00448 -0.00448 -0.00448 -0.00448 ...
  ..- attr(*, "dimnames")=List of 2
 $ Tumor_BAF_segmented :List of 1
 $ Germline_LogR       :'data.frame':	883238 obs. of  1 variable:
 $ Germline_BAF        :'data.frame':	883238 obs. of  1 variable:
 $ SNPpos              :'data.frame':	883238 obs. of  2 variables:
 $ ch                  :List of 24
 $ chr                 :List of 29
 $ chrs                : chr [1:23] "chr1" "chr2" "chr3" "chr4" ...
 $ samples             : chr "sample1"
 $ gender              : chr "XX"
 $ sexchromosomes      : chr [1:2] "chrX" "chrY"
 $ failedarrays        : NULL
save(ascat.bc, file = "patient1-sample1.rdata")
```

## Example Workflow

This is an example of a more complete, though very simple, workflow starting
with mapped reads and ending with copy numbers segmentations that have been
phased using refphase.

For a real analysis you should carefully consider each step of this workflow
and tailor tools/arguments to your individual dataset. This is not a
recommended workflow, but rather a minimal one to show, in the most simple way
possible, how to get refphase running when starting with a .bam file.

Before starting, there are a few programs you'll need to have installed. One
easy way to install the required applications is using
[conda](https://docs.conda.io/en/latest/):

``` bash
$ conda create -n refphase-demo samtools tabix bcftools r-devtools
$ conda activate refphase-demo
```

Next you can install refphase itself into your new conda environment:

``` bash
$ R
> devtools::install_bitbucket("schwarzlab/refphase")
```

This will the refphase R packages as well as all dependencies into the
`refphase-demo` environment.

After everything is installed, the first step of the analysis is to use our
normal sample to identify germline variants in the patient.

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

# (optional) output the SNPs, including phasing information
write_snps(results$phased_snps, file = paste0(patient, "-refphase-phased-snps.tsv.gz"))

# Ploidy might have changed, if we have updated any copy numbers
write.table(results$sample_data, file = paste0(patient, "-refphase-sample-data-updated.tsv"), sep = "\t", row.names = FALSE)

# Plot the results as PDFs (these files can be huge, over 100 MB in some cases)
pdf(paste0(patient, "-refphase-genome.pdf"), width = 10, height = 4 * nrow(sample_data))
plot_genome(results$sample_data, results$phased_snps, results$phased_segs)
dev.off()

pdf(paste0(patient, "-refphase-chromosomes.pdf"), width = 10, height = 2 + 4 * nrow(sample_data))
plot_all_chromosomes(results$sample_data, results$phased_snps, list(refphase = results$phased_segs, orig = exper$segs))
dev.off()

# Plot the results as individual PNG files
png(paste0(patient, "-refphase-genome.png"), width = 600, height = 200 + 300 * nrow(sample_data))
plot_genome(results$sample_data, results$phased_snps, results$phased_segs)
dev.off()

png(paste0(patient, "-refphase-chromosomes-%02d.png"), width = 700, height = 300 * nrow(sample_data))
plot_all_chromosomes(results$sample_data, results$phased_snps, list(refphase = results$phased_segs, orig = exper$segs))
dev.off()

```

