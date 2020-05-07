#' Update the copy number in a region
#'
#' @importFrom e1071 naiveBayes
update_cn <- function(seg_to_correct, has_ai, samp_segs, samp_snps, samples) {

  # Generate a distribution of BAFs and logrs that have the same AI status as
  # the phasing data indicates
  samp_segs_ai <- mcols(samp_segs)$cn_a != mcols(samp_segs)$cn_b

  ## NA means that allelic imbalance could not confidently be determined
  if (is.na(has_ai)) {
    segs_to_fit <- samp_segs
  } else {
    segs_to_fit <- samp_segs[samp_segs_ai == has_ai]
  }
  segs_to_fit_cn <- paste0(mcols(segs_to_fit)$cn_a, "_", mcols(segs_to_fit)$cn_b)

  # If there is only one possible copy number, we return it immediately
  if (length(unique(segs_to_fit_cn)) == 1) {
    return(mcols(segs_to_fit)[1, c("cn_a", "cn_b")])
  }

  data <- NULL
  ov <- findOverlaps(segs_to_fit, samp_snps)
  training_data <- data.frame(cn_class = segs_to_fit_cn[queryHits(ov)],
    baf = abs(0.5 - mcols(samp_snps[subjectHits(ov)])$baf),
    logr = mcols(samp_snps[subjectHits(ov)])$logr)

  fit <- e1071::naiveBayes(cn_class ~ ., data = training_data)

  # Eliminate the prior since it is completely overpowering
  fit$apriori[] <- 1
  #fit <- glm(cn_class ~ ., data = training_data)
  #fit <- MASS::lda(cn_class ~ ., data = training_data)

  ov2 <- findOverlaps(seg_to_correct, samp_snps)

  test_data <- data.frame(
    baf = abs(0.5 - mcols(samp_snps[subjectHits(ov2)])$baf),
    logr = mcols(samp_snps[subjectHits(ov2)])$logr)

  # FIXME: temporary ASCAT test
  #mean_baf <- mean(test_data[, "baf"], na.rm = TRUE)
  baf_a <- mean(mcols(samp_snps[subjectHits(ov2)])$baf[mcols(samp_snps[subjectHits(ov2)])$phasing == "a"], na.rm = TRUE)
  baf_b <- mean(mcols(samp_snps[subjectHits(ov2)])$baf[mcols(samp_snps[subjectHits(ov2)])$phasing == "b"], na.rm = TRUE)
  mean_logr <- mean(mcols(samp_snps[subjectHits(ov2)])$logr, na.rm = TRUE)
  #estimate_cn_ascat(mean_baf, mean_logr, purity, ploidy)
  #estimate_cn_ascat(mean_baf, mean_logr, samples[, "purity"], samples[,"ploidy"])
  estimate_cn_ascat(baf_a, baf_b, mean_logr, samples[, "purity"], samples[,"ploidy"])
  print(as.data.frame(seg_to_correct))
  message("mean BAF_a=", round(baf_a, 3), " BAF_b=", round(baf_b, 3), " mean logR=", round(mean_logr, 3))
  # End ASCAT test

  #cn_classes <- stats::predict(fit, na.omit(test_data))$class
  cn_classes <- stats::predict(fit, na.omit(test_data))

  #message("Updating copy number:")
  #print(seg_to_correct)
  #print(fit)
  #message("classes:")
  #print(table(cn_classes))
  #print(cn_classes)

  predicted_cn_class <- names(which.max(table(cn_classes)))

  as.integer(strsplit(predicted_cn_class, "_")[[1]])
}
