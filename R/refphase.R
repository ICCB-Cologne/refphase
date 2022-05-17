#' Reference phase the segmentations
#'
#' @param exp Input data for refphase, generated with the function `refphase_load`
#' @param name ID of the run, typically the patient ID. Used to identify the run together with an
#' internal input hash. Also used for plotting.
#' @param cn_method Method to use for re-estimating copy numbers when required
#' (possible values = "ascat", "nbayes") (default = "nbayes")
#' @param cn_subtype Variant of the copy number estimation to use. (possible values = "raw", "")
#' (default = "raw")
#' @param phase_all_segs Force phase all segments, regardless of whether there is allelic imbalance
#' in the input segmentation (default = FALSE, meaning we only segment regions that have allelic
#' imbalance in the input segmentation)
#' @param merging_threshold Merge together all segment boundaries that are smaller than this many bp
#' (default = 1e5)
#' @param verbosity Verbosity of logging output (possible values: DEBUG, INFO) (default = INFO)
#' @param use_checkpoint save intermediate checkpoints; if TRUE, stores intermediate results in
#' checkpoint_folder (default = FALSE)
#' @param checkpoint_folder this gives the folder in which to store intermediate results that will
#' be re-used in any subsequent run; if NULL uses system tmp folder; ignored if
#' `use_checkpoint = FALSE` (default = NULL)
#' @return a list with the following elements:
#' - joint_segs: the unphased joint segmentation
#' - phased_segs: phased segmentation
#' - phased_snps: list of GPos objects for each sample with "phasing" column (= a, b, or none)
#' - sample_data: data.frame with purity, and ploidy information for each sample
#' @export
#' @import S4Vectors IRanges GenomicRanges methods
#' @importFrom logging setLevel logdebug loginfo
refphase <- function(exp, name = "<unnamed>", cn_method = "ascat",
                     cn_subtype = "raw", phase_all_segs = FALSE,
                     merging_threshold = 1e5, verbosity = "INFO",
                     use_checkpoints = FALSE, checkpoint_folder = NULL) {

  logging::setLevel(verbosity)

  # Optional: validate input. This should be done when loading the input but
  # might also want something here
  if (is.null(name)) name <- "<unnamed>"
  logging::loginfo("Validating input.")
  hash <- validate_input(exp, do_hash = TRUE)

  ## initialise output object, every output object needs a unique hash (id)
  result <- create_refphase_output_object(hash, name)

  if (use_checkpoints) {
    if (!dir.exists(checkpoint_folder)) {
      dir.create(checkpoint_folder, showWarnings = FALSE, recursive = TRUE)
    }
    result <- get_checkpoint(result, checkpoint_folder)
  }

  # Step 1: Create a joint segmentation (~= union of break points) and merge small segs and fill gaps
  if (is.null(result$joint_segs)) {
    logging::loginfo("Creating a joint segmentation.")
    joint_segs <- joint_segmentation(exp$segs, merging_threshold)
    # logging::loginfo("Merging small segments and filling gaps.")
    # joint_segs <- merge_small_segments(joint_segs, exp$segs, merge_min_width, max_merge_width)
    # joint_segs <- merge_gaps(joint_segs, gap_fill_width)
    result$input_segs <- exp$segs ## copy input segmentation, needed for plotting later [if that is too memory expensive we can drop it again...]
    result$joint_segs <- joint_segs
    if (use_checkpoints) put_checkpoint(result, checkpoint_folder)
  } else {
    logging::loginfo("Checkpoint found: joint segmentation, continuing.")
    joint_segs <- result$joint_segs
  }

  # Step 2: Reference phase and re-estimate copy numbers
  # Step 2a-b: Identify the reference sample for each segment and phase SNPs
  if (is.null(result$phased_snps)) {
    logging::loginfo("Identifying reference sample and phasing SNPs.")
    seg_with_reference <- identify_reference(joint_segs, exp$snps, needs_input_ai = !phase_all_segs)
    logging::loginfo("Phasing SNPs.")
    phased_snps <- phase_snps(seg_with_reference, exp$snps)
    result$phased_snps <- phased_snps
    result$seg_with_reference <- seg_with_reference
    if (use_checkpoints) put_checkpoint(result, checkpoint_folder)
  } else {
    logging::loginfo("Checkpoint found: SNP phasing, continuing.")
    phased_snps <- result$phased_snps
    seg_with_reference <- result$seg_with_reference
  }

  # Step 2c: Use phased snps to phase copy numbers and identify regions that need to
  # have their copy numbers altered
  if (is.null(result$phased_segs)) {
    logging::loginfo("Phasing segments.")
    phased_segs <- phase_cn(seg_with_reference, joint_segs, phased_snps, exp$sample_data, cn_method, cn_subtype)
    result$phased_segs <- phased_segs
    if (use_checkpoints) put_checkpoint(result, checkpoint_folder)
  } else {
    logging::loginfo("Checkpoint found: Segment phasing, continuing.")
    phased_segs <- result$phased_segs
  }

  # Step 3: Since we've possibly changed some copy numbers, we update the ploidy of each sample
  if (is.null(result$sample_data)) {
    logging::loginfo("Updating sample ploidies.")
    sample_data <- update_ploidy(exp$sample_data, phased_segs)
    result$sample_data <- sample_data
    if (use_checkpoints) put_checkpoint(result, checkpoint_folder)
  } else {
    logging::loginfo("Checkpoint found: Sample data and updated sample ploidies, continuing.")
    sample_data <- result$sample_data
  }

  # Step 4: Rounding and horizontal phasing
  if (!("cn_a_integer" %in% colnames(mcols(result$phased_segs[[1]]))) ||
      is.null(result$horizontal_phasing) ||
      is.null(result$sort_haplotypes)) {

    logging::loginfo("Rounding copy-numbers.")
    phased_segs <- round_copy_numbers(phased_segs)

    logging::loginfo("Horizontal phasing.")
    horizontal_phasing_results <- horizontal_phasing(phased_segs, phased_snps, metric = "hamming")
    phased_segs <- horizontal_phasing_results$segs
    phased_snps <- horizontal_phasing_results$snps
    result$horizontal_phasing <- TRUE

    logging::loginfo("Sorting haplotypes.")
    sorted_haplotypes <- sort_haplotypes(phased_segs, phased_snps)
    phased_segs <- sorted_haplotypes$segs
    phased_snps <- sorted_haplotypes$snps
    result$sort_haplotypes <- TRUE

    # round again to apply horizontal phasing and haplotype sorting to integer copy-numbers
    phased_segs <- round_copy_numbers(phased_segs)

    result$phased_segs <- phased_segs
    result$phased_snps <- phased_snps
    if (use_checkpoints) put_checkpoint(result, checkpoint_folder)
  } else {
    logging::loginfo("Checkpoint found: Rounded copy-numbers and horizontally phased segments, continuing.")
    phased_segs <- result$phased_segs
  }

  # Step 5: Call copy number events (gains, losses, etc.)
  if (is.null(result$cn_event_calls)) {
    logging::loginfo("Calling copy number events.")
    phased_segs_with_cn_event_calls <- call_cn_events(phased_segs, phased_snps, sample_data)
    result$cn_event_calls <- phased_segs_with_cn_event_calls
    if (use_checkpoints) put_checkpoint(result, checkpoint_folder)
  } else {
    logging::loginfo("Checkpoint found: CN event calls, continuing.")
    phased_segs_with_cn_event_calls <- result$cn_event_calls
  }

  # Step 6: Summarise the patient
  if (is.null(result$patient_summary)) {
    logging::loginfo("Deriving a patient-level summary.")
    patient_summary <- make_patient_summary_list(phased_segs_cn_event_calls = phased_segs_with_cn_event_calls)
    result$patient_summary <- patient_summary
    if (use_checkpoints) put_checkpoint(result, checkpoint_folder)
  } else {
    logging::loginfo("Checkpoint found: patient summary, continuing.")
    patient_summary <- result$patient_summary
  }

  # Return results
  logging::loginfo("Done.")

  return(result)
}
