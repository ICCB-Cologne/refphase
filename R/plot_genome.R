# #' Whole genome plot of reference phased results
# #'
# #' @param phased Phased copy number segmentation. Output of `rphase`.
# #' @export
# plot_genome <- function(phased) {
#
#   # ------------------------------------------------------------------------
#   # Convert chromosomal positions to absolute positions for plotting the whole genome
#   segs <- main_seg
#   chrom_ends <- cumsum(as.numeric(by(segs$endpos, segs$chr, max)))
#   chrom_starts <- c(0, chrom_ends[-length(chrom_ends)])
#   names(chrom_starts) <- names(chrom_ends)
#   chrom_center <- chrom_starts + (chrom_ends - chrom_starts) / 2
#   segs$chrom_startpos <- chrom_starts[segs$chr]
#
#   # Chromosome start and end positions in genome-wide absolute positions
#   chrom_info <- data.frame(
#     start = chrom_starts,
#     end = chrom_ends,
#     center = chrom_center,
#     label = as.character(unique(segs$chr))
#   )
#
#   # Whole genome plot
#   output_plot <- file.path(conf$output_dir, "whole_genome.pdf")
#   pdf(output_plot, width = 10, height = 4 * length(snps))
#   par(cex = 0.8)
#   split.screen(c(length(snps), 1))
#   num_subfigures <- 3
#
#   for (sample_idx in seq_along(sample_names)) {
#     sample_name <- sample_names[[sample_idx]]
#     data_sample <- snps[[sample_name]]
#     segs_sample <- segs[segs$sample == sample_name, ]
#
#     # Split the plotting area vertically (sample name + info on left, plots on right)
#     screen(sample_idx)
#     split_coords <- matrix(c(0, 0.1, 0, 1, 0.1, 1, 0, 1), ncol = 4, byrow = TRUE)
#     screen_idxs <- split.screen(split_coords)
#
#     screen(screen_idxs[[1]])
#     plot_sample_info(sample_name, sample_info[sample_name, "ploidy"], sample_info[sample_name, "purity"])
#
#     screen(screen_idxs[[2]])
#     split_coords <- matrix(c(
#       0, 1, 0.7, 1,
#       0, 1, 0.4, 0.7,
#       0, 1, 0.0, 0.4
#     ), ncol = 4, byrow = TRUE)
#     subfigure_idx <- split.screen(split_coords)
#
#     # Remove the many NA regions
#     segs_sample <- segs_sample[!is.na(segs_sample$cpn_total), ]
#
#     # Adjust all positions to genome-wide absolute positions
#     data_sample$pos <- data_sample$pos + chrom_starts[data_sample$chrom]
#     segs_sample$startpos <- segs_sample$startpos + segs_sample$chrom_startpos
#     segs_sample$endpos <- segs_sample$endpos + segs_sample$chrom_startpos
#     segs_sample$seg_center <- segs_sample$seg_center + segs_sample$chrom_startpos
#
#     # logR track
#     screen(subfigure_idx[[1]])
#     plot_track_logr_whole_genome(data_sample, segs_sample, chrom_info)
#
#     # BAF track
#     screen(subfigure_idx[[2]])
#     plot_track_baf_whole_genome(data_sample, segs_sample, chrom_info)
#
#     # Copy number track
#     screen(subfigure_idx[[3]])
#     plot_track_cn_whole_genome(segs_sample, chrom_info, xlim = c(min(data_sample$pos), max(data_sample$pos)))
#   }
#   close.screen(all = TRUE)
#   dev.off()
# }
