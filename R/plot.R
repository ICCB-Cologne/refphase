#' plot refphase object
#'
#' @param refobj refphase output object
#' @param what String or iterable of strings indicating the type of plot. Possible options are: "genome" for genome overview,
#' "chromosome" for detailed chromosome view and "summary" for patient summary
#' @param toPDF filename of the PDF to write to or NULL to plot to screen
#' @method plot RefphaseOutput
#' @export

plot.RefphaseOutput <- function(refobj, what = c("summary", "genome", "chromosome"), toPDF = NULL, 
                                cn_event_type = "relative", cn_event_test = "mean",
                                max_cn=10, include_summary_panel=TRUE,
                                include_events=TRUE, lw=1.5,
                                width = NULL, height = NULL) {
  if (!is.null(toPDF)) {
    pdf(toPDF,
      width = ifelse(is.null(width), 20, width),
      height = ifelse(is.null(height), 4 + 4 * nrow(refobj$sample_data), height),
      family = "sans"
    )
  }
  if ("summary" %in% what) {
    plot_patient_summary(refobj$sample_data, refobj$phased_snps,
      refobj$cn_event_calls, refobj$patient_summary,
      cn_event_type = cn_event_type, cn_event_test = cn_event_test, 
      patient_id = refobj$name
    )
  }
  if ("genome" %in% what) {
    plot_genome(refobj$sample_data, refobj$phased_snps, refobj$phased_segs,
      refobj$cn_event_calls, refobj$patient_summary,
      cn_event_type = cn_event_type,
      cn_event_test = cn_event_test,
      max_cn=max_cn,
      lw=lw,
      include_events=include_events,
      include_summary_panel=include_summary_panel
    )
  }
  if ("chromosome" %in% what) {
    plot_all_chromosomes(refobj$sample_data, refobj$phased_snps,
      list(refphase = refobj$phased_segs, orig = refobj$input_segs),
      cn_event_calls = refobj$cn_event_calls
    )
  }
  if ("copy_numbers" %in% what) {
    plot_single_track("copy_numbers",
      refobj$sample_data,
      NULL,
      refobj$phased_segs,
      lw = 6,
      max_cn=max_cn
    )
  }
  if ("copy_numbers_integer" %in% what) {
    plot_single_track("copy_numbers_integer",
      refobj$sample_data,
      NULL,
      refobj$phased_segs,
      lw = 6,
      max_cn=max_cn
    )
  }
  if ("BAF" %in% what) {
      plot_single_track("BAF",
      refobj$sample_data, refobj$phased_snps,
      refobj$phased_segs
    )
  }
  if (!is.null(toPDF)) {
    dev.off()
  }
}
