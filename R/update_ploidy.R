update_ploidy <- function(sample_data, segs) {

  for (sample_id in sample_data$sample_id) {

    sample_segs <- segs[[sample_id]]
    sample_data[sample_id, "ploidy"] <- round(sum((sample_segs$cn_a + sample_segs$cn_b) * width(sample_segs)) / sum(as.numeric(width(sample_segs))), 1)

  }#end for (sample_id in sample_data$sample_id) 
  sample_data
}#end update_ploidy <- function
