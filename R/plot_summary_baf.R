# --------------------------------------------------------------------------
#' Plot summary BAF tracks for each of a patient's samples coloured by allele of higher copy number
#'
#' @param chrom_info chromosome information
#' @param patient_summary Patient summary list object containing consensus event information
#' @param cn_event_type Optional argument: Defaults to "relative". Alternative is "absolute".
#' @param cn_event_test Optional argument: Defaults to "mean". Alternative is "ttest".
#' @return a GRanges object containing segments in the query that have changed
#'   relative to the target object
plot_summary_baf <- function(chrom_info, patient_summary, 
                                          cn_event_type = "relative", cn_event_test = "mean") {
}