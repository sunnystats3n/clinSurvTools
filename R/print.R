#' Print an rmst object
#'
#' @param x An object of class \code{rmst}.
#' @param digits Number of decimal places.
#' @param ... Ignored.
#'
#' @return \code{x}, invisibly.
#' @export
#' @method print rmst
print.rmst <- function(x, digits = 3, ...) {
  cat("Restricted mean survival time (RMST)\n")
  cat("  tau:", x$tau, "\n")
  cat("  n:", x$n, " events:", x$n_event, "\n")
  cat(
    "  estimate:", round(x$estimate, digits),
    " (95% CI:", round(x$ci_lower, digits), "-", round(x$ci_upper, digits), ")\n"
  )
  invisible(x)
}

#' Print an rmst_diff object
#'
#' @param x An object of class \code{rmst_diff}.
#' @param digits Number of decimal places.
#' @param ... Ignored.
#'
#' @return \code{x}, invisibly.
#' @export
#' @method print rmst_diff
print.rmst_diff <- function(x, digits = 3, ...) {
  cat("RMST comparison (tau =", x$tau, ")\n\n")
  cat(sprintf(
    "  %-10s RMST = %s (n = %d, events = %d)\n",
    x$comp, round(x$rmst_comp$estimate, digits), x$rmst_comp$n, x$rmst_comp$n_event
  ))
  cat(sprintf(
    "  %-10s RMST = %s (n = %d, events = %d)\n\n",
    x$ref, round(x$rmst_ref$estimate, digits), x$rmst_ref$n, x$rmst_ref$n_event
  ))
  cat(sprintf(
    "  Difference (%s - %s): %s (95%% CI %s to %s), p = %s\n",
    x$comp, x$ref,
    round(x$difference$estimate, digits),
    round(x$difference$ci_lower, digits),
    round(x$difference$ci_upper, digits),
    format.pval(x$difference$p_value, digits = digits)
  ))
  cat(sprintf(
    "  Ratio      (%s / %s): %s (95%% CI %s to %s), p = %s\n",
    x$comp, x$ref,
    round(x$ratio$estimate, digits),
    round(x$ratio$ci_lower, digits),
    round(x$ratio$ci_upper, digits),
    format.pval(x$ratio$p_value, digits = digits)
  ))
  invisible(x)
}
