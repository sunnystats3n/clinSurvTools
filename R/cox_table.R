#' Tidy hazard-ratio table from one or more Cox models
#'
#' Extracts hazard ratios, confidence intervals, and p-values from a fitted
#' \code{\link[survival]{coxph}} model (or several, for a side-by-side
#' model-comparison table) into one data frame formatted for a clinical
#' report, instead of re-parsing \code{summary.coxph()} output by hand each
#' time.
#'
#' @param fit A fitted \code{coxph} model, or a named list of them.
#' @param conf_level Confidence level for the interval.
#'
#' @return A data frame of class \code{cox_table} with columns
#'   \code{model}, \code{term}, \code{hr}, \code{ci_lower}, \code{ci_upper},
#'   \code{p_value}.
#'
#' @examples
#' library(survival)
#' colon_d <- colon[colon$etype == 2, ]  # death-outcome rows only
#' fit <- coxph(Surv(time, status) ~ rx + age + sex, data = colon_d)
#' cox_table(fit)
#'
#' @export
cox_table <- function(fit, conf_level = 0.95) {
  if (inherits(fit, "coxph")) {
    fit <- list(Model = fit)
  }
  stopifnot(
    is.list(fit), length(fit) > 0,
    all(vapply(fit, inherits, logical(1), what = "coxph"))
  )
  if (is.null(names(fit)) || any(names(fit) == "")) {
    names(fit) <- paste0("Model ", seq_along(fit))
  }

  rows <- lapply(names(fit), function(nm) {
    s <- summary(fit[[nm]], conf.int = conf_level)
    coefs <- s$coefficients
    ci <- s$conf.int
    p_col <- ncol(coefs)

    data.frame(
      model = nm,
      term = rownames(coefs),
      hr = unname(ci[, "exp(coef)"]),
      ci_lower = unname(ci[, 3]),
      ci_upper = unname(ci[, 4]),
      p_value = unname(coefs[, p_col]),
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  class(out) <- c("cox_table", class(out))
  out
}

#' Print a cox_table
#'
#' @param x An object of class \code{cox_table}.
#' @param digits Number of decimal places for the hazard ratio and CI.
#' @param ... Ignored.
#'
#' @return \code{x}, invisibly.
#' @export
#' @method print cox_table
print.cox_table <- function(x, digits = 2, ...) {
  display <- data.frame(
    model = x$model,
    term = x$term,
    `HR (95% CI)` = sprintf(
      "%s (%s-%s)",
      formatC(x$hr, digits = digits, format = "f"),
      formatC(x$ci_lower, digits = digits, format = "f"),
      formatC(x$ci_upper, digits = digits, format = "f")
    ),
    p = format.pval(x$p_value, digits = 3),
    check.names = FALSE
  )
  print.data.frame(display, row.names = FALSE)
  invisible(x)
}
