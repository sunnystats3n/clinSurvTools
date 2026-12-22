#' Restricted mean survival time for a single group
#'
#' Estimates the restricted mean survival time (RMST) up to a truncation
#' time \code{tau} as the area under the Kaplan-Meier curve,
#' \eqn{\mu(\tau) = \int_0^\tau S(t)\,dt}, with the Greenwood-type variance
#' estimator of Uno et al. (2014, \emph{J Clin Oncol}), who proposed RMST as
#' a treatment-effect summary that remains interpretable when proportional
#' hazards fails (e.g. crossing survival curves in immuno-oncology trials) --
#' a common issue in practice that the hazard ratio alone does not handle
#' well.
#'
#' @param time Numeric vector of observed follow-up times.
#' @param status Numeric/logical vector of event indicators (1/TRUE = event,
#'   0/FALSE = censored), same length as \code{time}.
#' @param tau Truncation time. Defaults to the largest observed time (event
#'   or censoring) in the sample. Must not exceed that value.
#'
#' @return An object of class \code{rmst} (a list) with elements
#'   \code{estimate}, \code{se}, \code{ci_lower}, \code{ci_upper},
#'   \code{tau}, \code{n}, \code{n_event}, and \code{fit} (the underlying
#'   \code{survfit} object).
#'
#' @references
#' Uno H, Claggett B, Tian L, et al. (2014). Moving beyond the hazard ratio
#' in quantifying the treatment effect on time-to-event outcomes.
#' \emph{Journal of Clinical Oncology}, 32(22), 2380-2385.
#'
#' @examples
#' library(survival)
#' colon_d <- colon[colon$etype == 2, ]  # death-outcome rows only
#' rmst_single(colon_d$time, colon_d$status, tau = 2500)
#'
#' @importFrom stats qnorm
#' @export
rmst_single <- function(time, status, tau = NULL) {
  stopifnot(
    is.numeric(time), length(time) > 0,
    length(status) == length(time),
    all(status %in% c(0, 1, TRUE, FALSE))
  )
  status <- as.numeric(status)

  if (is.null(tau)) {
    tau <- max(time)
  }
  stopifnot(is.numeric(tau), length(tau) == 1, tau > 0)
  if (tau > max(time)) {
    stop("tau (", tau, ") exceeds the largest observed time (", max(time), ")")
  }

  fit <- survival::survfit(survival::Surv(time, status) ~ 1)
  rmst_from_survfit(fit, tau, n = length(time), n_event = sum(status))
}

#' @keywords internal
#' @noRd
rmst_from_survfit <- function(fit, tau, n, n_event) {
  ft_time   <- fit$time
  ft_surv   <- fit$surv
  ft_nrisk  <- fit$n.risk
  ft_nevent <- fit$n.event

  keep <- ft_time <= tau
  t_grid <- c(0, ft_time[keep])
  s_grid <- c(1, ft_surv[keep])

  if (max(t_grid) < tau) {
    t_grid <- c(t_grid, tau)
    s_grid <- c(s_grid, s_grid[length(s_grid)])
  }

  m <- length(t_grid)
  widths <- diff(t_grid)
  area_increments <- s_grid[-m] * widths
  estimate <- sum(area_increments)

  # Tail area from each kept event/censoring time to tau; index j in
  # t_grid[-1][1:sum(keep)] corresponds to area_increments[(j+1):(m - 1)].
  n_kept <- sum(keep)
  tail_area <- numeric(n_kept)
  if (n_kept > 0) {
    cum_from_end <- rev(cumsum(rev(area_increments)))
    # area_increments index for t_grid position (1 + j) is (1 + j); the
    # remaining area from that position onward is cum_from_end[1 + j] when
    # that index is in range, else 0 (t_grid position m has no area left).
    for (j in seq_len(n_kept)) {
      pos <- 1 + j
      tail_area[j] <- if (pos <= length(cum_from_end)) cum_from_end[pos] else 0
    }
  }

  d_i <- ft_nevent[keep]
  y_i <- ft_nrisk[keep]
  contrib <- ifelse(
    d_i > 0 & y_i > d_i,
    tail_area^2 * d_i / (y_i * (y_i - d_i)),
    0
  )
  variance <- sum(contrib)
  se <- sqrt(variance)

  z <- stats::qnorm(0.975)
  structure(
    list(
      estimate = estimate,
      se = se,
      ci_lower = estimate - z * se,
      ci_upper = estimate + z * se,
      tau = tau,
      n = n,
      n_event = n_event,
      fit = fit
    ),
    class = "rmst"
  )
}

#' Difference (and ratio) in restricted mean survival time between two groups
#'
#' Computes the RMST in each of two groups with \code{\link{rmst_single}},
#' then the between-group difference and ratio, each with a Wald confidence
#' interval and p-value (assuming the two groups are independent samples, so
#' variances add).
#'
#' @param time Numeric vector of observed follow-up times, both groups
#'   combined.
#' @param status Event indicator (1/TRUE = event, 0/FALSE = censored), same
#'   length as \code{time}.
#' @param arm Grouping variable (2 levels), same length as \code{time}.
#' @param tau Truncation time. Defaults to the largest time that both arms
#'   actually reach (the minimum of the two arms' maximum observed times) --
#'   the standard, conservative choice, since RMST is undefined beyond a
#'   group's longest follow-up.
#' @param ref Which level of \code{arm} is the reference (denominator /
#'   subtracted term). Defaults to the first level of \code{factor(arm)}.
#'
#' @return An object of class \code{rmst_diff}, a list with the per-arm
#'   \code{rmst} objects (\code{rmst_ref}, \code{rmst_comp}), the
#'   \code{difference} and \code{ratio} (each a list with \code{estimate},
#'   \code{se} where applicable, \code{ci_lower}, \code{ci_upper},
#'   \code{p_value}), and \code{tau}.
#'
#' @examples
#' library(survival)
#' colon_d <- colon[colon$etype == 2, ]  # death-outcome rows only
#' colon2 <- colon_d[colon_d$rx %in% c("Obs", "Lev+5FU"), ]
#' colon2$rx <- droplevels(factor(colon2$rx))
#' rmst_diff(colon2$time, colon2$status, colon2$rx, tau = 2500, ref = "Obs")
#'
#' @export
rmst_diff <- function(time, status, arm, tau = NULL, ref = NULL) {
  stopifnot(length(time) == length(status), length(time) == length(arm))

  arm <- factor(arm)
  levels_arm <- levels(arm)
  if (nlevels(arm) != 2) {
    stop("arm must have exactly 2 levels, got ", nlevels(arm))
  }
  if (is.null(ref)) {
    ref <- levels_arm[1]
  }
  if (!ref %in% levels_arm) {
    stop("ref = '", ref, "' is not a level of arm (", paste(levels_arm, collapse = ", "), ")")
  }
  comp <- setdiff(levels_arm, ref)

  max_by_arm <- tapply(time, arm, max)
  if (is.null(tau)) {
    tau <- min(max_by_arm)
  } else if (tau > min(max_by_arm)) {
    stop(
      "tau (", tau, ") exceeds the largest observed time reached by both ",
      "arms (", min(max_by_arm), "); RMST is not identifiable past that point ",
      "for at least one arm"
    )
  }

  is_ref <- arm == ref
  is_comp <- arm == comp
  rmst_ref <- rmst_single(time[is_ref], status[is_ref], tau = tau)
  rmst_comp <- rmst_single(time[is_comp], status[is_comp], tau = tau)

  diff_est <- rmst_comp$estimate - rmst_ref$estimate
  diff_se <- sqrt(rmst_comp$se^2 + rmst_ref$se^2)
  z_diff <- diff_est / diff_se
  z <- stats::qnorm(0.975)

  log_ratio <- log(rmst_comp$estimate) - log(rmst_ref$estimate)
  log_ratio_se <- sqrt(
    (rmst_comp$se / rmst_comp$estimate)^2 + (rmst_ref$se / rmst_ref$estimate)^2
  )
  z_ratio <- log_ratio / log_ratio_se

  structure(
    list(
      rmst_ref = rmst_ref,
      rmst_comp = rmst_comp,
      ref = ref,
      comp = comp,
      tau = tau,
      difference = list(
        estimate = diff_est,
        se = diff_se,
        ci_lower = diff_est - z * diff_se,
        ci_upper = diff_est + z * diff_se,
        p_value = 2 * stats::pnorm(-abs(z_diff))
      ),
      ratio = list(
        estimate = exp(log_ratio),
        ci_lower = exp(log_ratio - z * log_ratio_se),
        ci_upper = exp(log_ratio + z * log_ratio_se),
        p_value = 2 * stats::pnorm(-abs(z_ratio))
      )
    ),
    class = "rmst_diff"
  )
}
