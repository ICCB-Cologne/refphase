
# rphase

<!-- badges: start -->
<!-- badges: end -->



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

samples <- read.table("samples.txt", header = TRUE)
samples
rd <- rphase_load(samples)

# Do the actual reference phasing
phased <- rphase(rd)

# Save the results as a .bed-format file
write_bed(phased)

# Plot the results
pdf("genome.pdf")
genome_plot(phased)
dev.off()
pdf("chromosomes.pdf")
chromosome_plot(phased)
dev.off()

```

