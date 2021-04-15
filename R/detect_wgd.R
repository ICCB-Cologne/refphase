

detect_wgd <- function( seg ){
  # which segments are in autosomes
  autosomal_index <- seg$chr %in% 1:22
  # determine width of each segment
  segment_widths <- seg$endpos - seg$startpos
  # determine the % of genome (where CN is called) which each segment contains
  segment_genome_fraction <- segment_widths / sum( segment_widths )
  # determine fraction of genme at alleicbalenece (ie nMaj = nMin)
  genome_frac_balance <- sum( segment_genome_fraction[ seg$nMajor == seg$nMinor ] ) 
  # determine mean differnce in alleles accross the genome
  mean_allelic_difference <- sum( (seg$nMajor - seg$nMinor) * segment_genome_fraction ) 
  # determine fraction of autosomal genome with Major allele => 2, if > 50% >= 1 GD has occurred
  genome_frac_nMaj2 <- sum( segment_genome_fraction[ autosomal_index & seg$nMajor >= 2 ] ) 
  first_gd <- genome_frac_nMaj2 > 0.5
  # determine fraction of autosomal genome with Major allele => 3, if > 40% >= 2 GDa have occurred
  genome_frac_nMaj3 <- sum( segment_genome_fraction[ autosomal_index & seg$nMajor >= 3 ] ) 
  second_gd <- genome_frac_nMaj3 > 0.4
  # determine fraction of autosomal genome with Major allele => 4
  genome_frac_nMaj4 <- sum( segment_genome_fraction[ autosomal_index & seg$nMajor >= 4 ] ) 
  # as.char required to allowing mixingof numeric and logical data types
  out <- data.frame( first_gd, genome_frac_nMaj2, second_gd, genome_frac_nMaj3, genome_frac_nMaj4, genome_frac_balance, mean_allelic_difference )
  return( out )

}#end detect_wgd <- function