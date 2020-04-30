# rphase

<!-- badges: start -->
<!-- badges: end -->

A simple R package for reference phasing multi-region copy number segmentations.

## Installation

You can install the development version of this package using the `devtools` package:

``` r
library(devtools)
devtools::install_bitbucket("schwarzlab/rfphase")
```

## Example

This is a basic example which shows you how to use rphase on a set of samples
that have been segmented.

``` r
library(rphase)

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

# Start using rphase here:

# Pre-load all experimental data and sample metadata
exp <- rphase_load(sample_data)

# Run rphase on the experimental data
results <- rphase(exp)

write_segs(results$phased_segs, file = paste0("segmentation-", patient, ".tsv"))

# Plot the results
pdf("genome.pdf")
plot_genome(results$phased_snps, results$phased_segs)
dev.off()

pdf("chromosomes.pdf")
plot_all_chromosomes(results$phased_snps, list(rphase = results$phased_segs, orig = exp$segs))
dev.off()

```

