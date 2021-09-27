#' print refphase object
#'
#' @param x refphase output object
#' @method print RefphaseOutput
#' @export
print.RefphaseOutput <- function(x, ...) cat(format(x, ...), "\n")

print.RefphaseInput <- function(x, ...) cat(format(x, ...), "\n")
