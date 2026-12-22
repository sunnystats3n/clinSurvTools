#' Landmark survival analysis
#'
#' Restricts a time-to-event sample to subjects who were still event-free
#' and under follow-up at a fixed landmark time, re-origins time at that
#' landmark (\code{time - landmark}), and fits a Kaplan-Meier curve
#' (overall, or by group). This is the standard way to avoid immortal-time
#' bias when a grouping variable is only knowable after some initial period
#' has elapsed (e.g. "responded to induction therapy by day 90"), rather
#' than comparing groups defined by post-baseline information as if it were
#' known at time zero.
#'
#' @param time Numeric vector of observed follow-up times from baseline.
#' @param status Event indicator (1/TRUE = event, 0/FALSE = censored).
#' @param arm Optional grouping variable, same length as \code{time}.
#' @param landmark Landmark time (subjects with \code{time < landmark} are
#'   excluded, since they were no longer under observation by then).
#' @param data Optional data frame of additional covariates to retain for
#'   the landmark subset, same number of rows as \code{time}.
#'
#' @return A list with \code{data} (the landmark subset: \code{time} and
#'   \code{status} re-expressed relative to the landmark, plus \code{arm}
#'   and any columns from \code{data}), \code{fit} (a \code{survfit}
#'   object on that subset), \code{landmark}, and \code{n_excluded} (the
#'   number of subjects excluded for not reaching the landmark).
#'
#' @examples
#' library(survival)
#' colon_d <- colon[colon$etype == 2, ]  # death-outcome rows only
#' lm <- landmark_survfit(colon_d$time, colon_d$status, colon_d$rx, landmark = 365)
#' lm$n_excluded
#' lm$fit
#'
#' @export
landmark_survfit <- function(time, status, arm = NULL, landmark, data = NULL) {
  stopifnot(
    is.numeric(time), length(time) == length(status),
    is.numeric(landmark), length(landmark) == 1, landmark >= 0
  )
  if (!is.null(data)) {
    stopifnot(nrow(data) == length(time))
  }

  eligible <- time >= landmark
  time_lm <- time[eligible] - landmark
  status_lm <- status[eligible]

  out_data <- data.frame(time = time_lm, status = status_lm)

  if (!is.null(arm)) {
    stopifnot(length(arm) == length(time))
    arm_lm <- droplevels(factor(arm[eligible]))
    out_data$arm <- arm_lm
    fit <- survival::survfit(survival::Surv(time_lm, status_lm) ~ arm_lm)
  } else {
    fit <- survival::survfit(survival::Surv(time_lm, status_lm) ~ 1)
  }

  if (!is.null(data)) {
    out_data <- cbind(out_data, data[eligible, , drop = FALSE])
  }

  list(
    data = out_data,
    fit = fit,
    landmark = landmark,
    n_excluded = sum(!eligible)
  )
}
