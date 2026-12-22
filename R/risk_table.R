#' Number-at-risk table at chosen landmark times
#'
#' For each group, counts how many subjects are still under observation
#' (neither had the event nor were censored before) at each requested time
#' -- i.e. \code{sum(time >= t)}. This is the standard "number at risk" row
#' printed beneath a Kaplan-Meier plot in clinical study reports.
#'
#' @param time Numeric vector of observed follow-up times.
#' @param arm Optional grouping variable, same length as \code{time}. If
#'   omitted, all subjects are treated as one group ("All").
#' @param times Numeric vector of landmark times to report.
#'
#' @return An integer matrix, one row per group (named by group) and one
#'   column per element of \code{times}.
#'
#' @examples
#' library(survival)
#' colon_d <- colon[colon$etype == 2, ]  # death-outcome rows only
#' risk_table(colon_d$time, colon_d$rx, times = seq(0, 2500, by = 500))
#'
#' @export
risk_table <- function(time, arm = NULL, times) {
  stopifnot(is.numeric(time), is.numeric(times))

  if (is.null(arm)) {
    arm <- factor(rep("All", length(time)))
  } else {
    stopifnot(length(arm) == length(time))
    arm <- factor(arm)
  }

  groups <- levels(arm)
  out <- matrix(
    NA_integer_,
    nrow = length(groups), ncol = length(times),
    dimnames = list(groups, format(times))
  )
  for (g in groups) {
    t_g <- time[arm == g]
    out[g, ] <- vapply(times, function(tt) sum(t_g >= tt), integer(1))
  }
  out
}

#' Kaplan-Meier plot with a number-at-risk table
#'
#' Draws Kaplan-Meier curve(s) in the upper panel and a number-at-risk table
#' (see \code{\link{risk_table}}) in a lower panel sharing the same time
#' axis -- the standard figure format for reporting survival outcomes in a
#' clinical study.
#'
#' @param time Numeric vector of observed follow-up times.
#' @param status Event indicator (1/TRUE = event, 0/FALSE = censored).
#' @param arm Optional grouping variable.
#' @param times Landmark times for the risk table. Defaults to
#'   \code{pretty()}-spaced breaks over the observed follow-up.
#' @param xlab x-axis label.
#' @param col Colors, one per group. Defaults to a colorblind-safe palette.
#' @param ... Additional arguments passed to \code{plot.survfit()} for the
#'   Kaplan-Meier panel.
#'
#' @return Invisibly, a list with \code{fit} (the \code{survfit} object) and
#'   \code{risk_table}.
#'
#' @examples
#' library(survival)
#' colon_d <- colon[colon$etype == 2, ]  # death-outcome rows only
#' plot_km_risktable(colon_d$time, colon_d$status, colon_d$rx)
#'
#' @export
plot_km_risktable <- function(time, status, arm = NULL, times = NULL,
                               xlab = "Time", col = NULL, ...) {
  if (is.null(arm)) {
    arm_f <- factor(rep("All", length(time)))
    fit <- survival::survfit(survival::Surv(time, status) ~ 1)
  } else {
    arm_f <- factor(arm)
    fit <- survival::survfit(survival::Surv(time, status) ~ arm_f)
  }
  groups <- levels(arm_f)

  if (is.null(times)) {
    times <- pretty(c(0, max(time)), n = 6)
    times <- times[times >= 0 & times <= max(time)]
  }
  if (is.null(col)) {
    col <- grDevices::palette.colors(max(length(groups), 2))[seq_along(groups)]
  }

  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op))

  graphics::layout(matrix(1:2, nrow = 2), heights = c(3, 1 + 0.4 * length(groups)))

  graphics::par(mar = c(0, 7, 3, 2))
  graphics::plot(
    fit, col = col, lwd = 2, xaxt = "n",
    xlim = range(times), ylim = c(0, 1),
    ylab = "Survival probability", ...
  )
  if (length(groups) > 1) {
    graphics::legend("bottomleft", legend = groups, col = col, lwd = 2, bty = "n")
  }

  tbl <- risk_table(time, arm = if (is.null(arm)) NULL else arm_f, times = times)

  graphics::par(mar = c(4, 7, 0, 2))
  graphics::plot(
    0, 0, type = "n",
    xlim = range(times), ylim = c(0.5, nrow(tbl) + 0.5),
    xlab = xlab, ylab = "", yaxt = "n", xaxt = "n", bty = "n"
  )
  graphics::axis(1, at = times)
  for (i in seq_len(nrow(tbl))) {
    y <- nrow(tbl) - i + 1
    graphics::text(times, y, labels = tbl[i, ], cex = 0.8)
    graphics::mtext(rownames(tbl)[i], side = 2, at = y, las = 1, line = 1, cex = 0.8)
  }
  graphics::mtext("No. at risk", side = 2, line = 5, cex = 0.8, at = nrow(tbl) + 0.8, font = 2)

  invisible(list(fit = fit, risk_table = tbl))
}
