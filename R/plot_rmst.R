#' Plot an rmst_diff comparison
#'
#' Draws the two groups' Kaplan-Meier curves and shades the area under each
#' up to \code{tau} -- a direct visualization of the restricted mean
#' survival time being compared (unlike a hazard ratio, RMST has this
#' concrete "area under the curve" interpretation, in the same time units
#' as the data).
#'
#' @param x An object of class \code{rmst_diff}.
#' @param col Two colors, for \code{comp} and \code{ref} respectively.
#' @param ... Additional arguments passed to the initial \code{plot()} call.
#'
#' @return \code{x}, invisibly.
#'
#' @examples
#' library(survival)
#' colon_d <- colon[colon$etype == 2, ]  # death-outcome rows only
#' colon2 <- colon_d[colon_d$rx %in% c("Obs", "Lev+5FU"), ]
#' colon2$rx <- droplevels(factor(colon2$rx))
#' rd <- rmst_diff(colon2$time, colon2$status, colon2$rx, tau = 2500, ref = "Obs")
#' plot(rd)
#'
#' @importFrom graphics plot
#' @export
#' @method plot rmst_diff
plot.rmst_diff <- function(x, col = c("#D55E00", "#0072B2"), ...) {
  tau <- x$tau

  graphics::plot(
    0, 0, type = "n",
    xlim = c(0, tau), ylim = c(0, 1),
    xlab = "Time", ylab = "Survival probability",
    main = sprintf("RMST to tau = %s: %s vs. %s", tau, x$comp, x$ref),
    ...
  )

  .shade_and_draw_km(x$rmst_ref$fit, tau, col[2])
  .shade_and_draw_km(x$rmst_comp$fit, tau, col[1])

  graphics::legend(
    "bottomleft",
    legend = c(x$comp, x$ref),
    col = col, lwd = 2, bty = "n"
  )

  invisible(x)
}

#' @keywords internal
#' @noRd
.shade_and_draw_km <- function(fit, tau, col) {
  t_grid <- c(0, fit$time[fit$time <= tau])
  s_grid <- c(1, fit$surv[fit$time <= tau])
  if (max(t_grid) < tau) {
    t_grid <- c(t_grid, tau)
    s_grid <- c(s_grid, s_grid[length(s_grid)])
  }

  # Staircase path: start at (0, 1); for each subsequent grid point, a
  # horizontal segment at the previous height followed by a vertical drop
  # to the new height.
  n <- length(t_grid)
  step_x <- t_grid[1]
  step_y <- s_grid[1]
  for (i in 2:n) {
    step_x <- c(step_x, t_grid[i], t_grid[i])
    step_y <- c(step_y, s_grid[i - 1], s_grid[i])
  }

  graphics::polygon(
    c(step_x, tau, step_x[1]), c(step_y, 0, 0),
    col = grDevices::adjustcolor(col, alpha.f = 0.2), border = NA
  )
  graphics::lines(step_x, step_y, col = col, lwd = 2)
}
