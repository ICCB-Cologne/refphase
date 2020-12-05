#' Reference phase the segmentations
#'
#' @param exp A list containing, for each sample: a copy number segmentation,
#' per-SNP baf + logR, and some data about each sample such as purity and
#' ploidy
#' @param cn_method Method to use for re-estimating copy numbers when required (possible values = ascat, nbayes) (default = "nbayes")
#' @param cn_subtype Variant of the copy number estimation to use. (default = "")
#' @param phase_all_segs Force phase all segments, regardless of whether there is allelic imbalance in the input segmentation (default = FALSE, meaning we only segment regions that have allelic imbalance in the input segmentation)
#' @param merge_min_width Merge together all segments that are smaller than this many bp
#' @param max_merge_width When merging a small segment into an adacent segment, do not merge across gaps larger than this
#' @param gap_fill_width Fill gaps that are smaller than this by merging the smallest adjacent segment into the gap
#' @param verbosity Verbosity of logging output (possible values: DEBUG, INFO, WARN, ERROR) default = INFO
#' @return a list with the following elements:
#' - joint_segs: the unphased joint segmentation
#' - phased_segs: phased segmentation
#' - phased_snps: list of GPos objects for each sample with "phasing" column (= a, b, or none)
#' - sample_data: data.frame with sample information: snp and segmentation file locations, purity, and ploidy
#' @export
#' @import S4Vectors IRanges GenomicRanges methods
#' @importFrom logging setLevel logdebug loginfo logwarn logerror
refphase <- function(exp, name=NULL, cn_method = "ascat", cn_subtype = "raw", phase_all_segs = FALSE, merge_min_width = 1e6, max_merge_width = 1e6, gap_fill_width = 2e6, verbosity = "INFO") { #EC making raw the default here

  setLevel(verbosity)
  
  if (is.null(name)) {
    text = paste(exp$sample_data$sample_id, collapse='/')
    name = sprintf("id%s", digest::digest(text, "crc32", serialize=FALSE))
    message(sprintf('No name given, using hash %s', name))
  }

  # Optional: validate input. This should be done when loading the input but
  # might also want something here
  message("Validating input.")
  validate_input(exp)

  # Create a joint segmentation (~= union of break points)
  message("Creating a joint segmentation.")
  joint_segs <- joint_segmentation(exp$segs)

  # Merge small segs and fill gaps
  message("Merging small segments and filling gaps.")
  joint_segs <- merge_small_segments(joint_segs, exp$segs, merge_min_width, max_merge_width)
  joint_segs <- merge_gaps(joint_segs, gap_fill_width)

  # Reference phase and re-estimate copy numbers
  message("Reference phasing and re-estimating copy numbers.")
  phased <- reference_phase(exp$sample_data, joint_segs, exp$snps, cn_method, cn_subtype, phase_all_segs)

  # Since we've possibly changed some copy numbers, we update the ploidy of each sample
  message("Updating sample ploidies.")
  sample_data <- update_ploidy(exp$sample_data, phased$segs)
  
  message("Calling copy number events.")
  phased_segs_with_cn_event_calls <- call_cn_events(phased$segs, phased$snps, sample_data)
  
  message("Deriving a patient-level summary.")
  patient_summary <- make_patient_summary_list(phased_segs_cn_event_calls = phased_segs_with_cn_event_calls)

  # Return results
  message("Returning results.")
  
  result = list(joint_segs = joint_segs, phased_segs = phased$segs, cn_event_calls = phased_segs_with_cn_event_calls, phased_snps = phased$snps, sample_data = sample_data, patient_summary = patient_summary) 
  result$name = name
  class(result) = 'RefphaseOutput'
  
  return(result)
  
}

