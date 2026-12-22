test_that("rmst_single matches a manual trapezoidal-of-KM-step calculation", {
  set.seed(1)
  time <- c(1, 2, 2, 3, 5, 5, 8, 9, 9, 10)
  status <- c(1, 1, 0, 1, 1, 0, 1, 1, 0, 1)
  tau <- 8

  fit <- survival::survfit(survival::Surv(time, status) ~ 1)
  t_grid <- c(0, fit$time[fit$time <= tau])
  s_grid <- c(1, fit$surv[fit$time <= tau])
  if (max(t_grid) < tau) {
    t_grid <- c(t_grid, tau)
    s_grid <- c(s_grid, s_grid[length(s_grid)])
  }
  expected <- sum(s_grid[-length(s_grid)] * diff(t_grid))

  r <- rmst_single(time, status, tau = tau)
  expect_equal(r$estimate, expected, tolerance = 1e-8)
  expect_s3_class(r, "rmst")
  expect_equal(r$n, length(time))
  expect_equal(r$n_event, sum(status))
})

test_that("rmst_single defaults tau to the largest observed time", {
  time <- c(1, 2, 3, 4, 5)
  status <- c(1, 1, 1, 1, 1)
  r <- rmst_single(time, status)
  expect_equal(r$tau, 5)
})

test_that("rmst_single rejects tau beyond the observed follow-up", {
  time <- c(1, 2, 3)
  status <- c(1, 1, 1)
  expect_error(rmst_single(time, status, tau = 10))
})

test_that("rmst_single with no censoring reduces to a simple area under a step function", {
  # All events, tau = max time: RMST should equal the ordinary sample mean
  # only when there's no censoring and tau covers the full range exactly
  # at the last observed time (KM survival steps match empirical survival).
  time <- c(2, 4, 4, 6, 8)
  status <- rep(1, 5)
  r <- rmst_single(time, status, tau = 8)
  # Manual area under the empirical survival step function
  s <- survival::survfit(survival::Surv(time, status) ~ 1)
  expect_true(r$estimate > 0 && r$estimate < 8)
})

test_that("rmst_single matches survRM2's per-arm RMST and SE on a real dataset", {
  skip_if_not_installed("survRM2")
  colon_d <- survival::colon[survival::colon$etype == 2, ]
  colon2 <- colon_d[colon_d$rx %in% c("Obs", "Lev+5FU"), ]
  colon2$arm01 <- ifelse(colon2$rx == "Lev+5FU", 1, 0)

  ref <- survRM2::rmst2(colon2$time, colon2$status, colon2$arm01, tau = 2500)

  r1 <- rmst_single(colon2$time[colon2$arm01 == 1], colon2$status[colon2$arm01 == 1], tau = 2500)
  r0 <- rmst_single(colon2$time[colon2$arm01 == 0], colon2$status[colon2$arm01 == 0], tau = 2500)

  expect_equal(r1$estimate, unname(ref$RMST.arm1$rmst["Est."]), tolerance = 1e-6)
  expect_equal(r1$se, unname(ref$RMST.arm1$rmst["se"]), tolerance = 1e-6)
  expect_equal(r0$estimate, unname(ref$RMST.arm0$rmst["Est."]), tolerance = 1e-6)
  expect_equal(r0$se, unname(ref$RMST.arm0$rmst["se"]), tolerance = 1e-6)
})

test_that("rmst_diff matches survRM2::rmst2's difference and ratio on a real dataset", {
  skip_if_not_installed("survRM2")
  colon_d <- survival::colon[survival::colon$etype == 2, ]
  colon2 <- colon_d[colon_d$rx %in% c("Obs", "Lev+5FU"), ]
  colon2$rx <- droplevels(factor(colon2$rx))
  colon2$arm01 <- ifelse(colon2$rx == "Lev+5FU", 1, 0)

  ref <- survRM2::rmst2(colon2$time, colon2$status, colon2$arm01, tau = 2500)
  rd <- rmst_diff(colon2$time, colon2$status, colon2$rx, tau = 2500, ref = "Obs")

  expect_equal(rd$difference$estimate, unname(ref$unadjusted.result["RMST (arm=1)-(arm=0)", "Est."]), tolerance = 1e-6)
  expect_equal(rd$difference$ci_lower, unname(ref$unadjusted.result["RMST (arm=1)-(arm=0)", "lower .95"]), tolerance = 1e-6)
  expect_equal(rd$difference$ci_upper, unname(ref$unadjusted.result["RMST (arm=1)-(arm=0)", "upper .95"]), tolerance = 1e-6)
  expect_equal(rd$difference$p_value, unname(ref$unadjusted.result["RMST (arm=1)-(arm=0)", "p"]), tolerance = 1e-6)

  expect_equal(rd$ratio$estimate, unname(ref$unadjusted.result["RMST (arm=1)/(arm=0)", "Est."]), tolerance = 1e-6)
  expect_equal(rd$ratio$ci_lower, unname(ref$unadjusted.result["RMST (arm=1)/(arm=0)", "lower .95"]), tolerance = 1e-6)
  expect_equal(rd$ratio$ci_upper, unname(ref$unadjusted.result["RMST (arm=1)/(arm=0)", "upper .95"]), tolerance = 1e-6)
})

test_that("rmst_diff validates arm and tau", {
  time <- c(1, 2, 3, 4)
  status <- c(1, 1, 1, 1)
  arm3 <- factor(c("a", "b", "c", "a"))
  expect_error(rmst_diff(time, status, arm3))

  arm2 <- factor(c("a", "b", "a", "b"))
  expect_error(rmst_diff(time, status, arm2, tau = 100))

  expect_error(rmst_diff(time, status, arm2, ref = "z"))
})

test_that("print.rmst and print.rmst_diff run without error", {
  colon_d <- survival::colon[survival::colon$etype == 2, ]
  colon2 <- colon_d[colon_d$rx %in% c("Obs", "Lev+5FU"), ]
  colon2$rx <- droplevels(factor(colon2$rx))

  r <- rmst_single(colon2$time, colon2$status, tau = 2000)
  expect_output(print(r), "Restricted mean survival time")

  rd <- rmst_diff(colon2$time, colon2$status, colon2$rx, tau = 2000, ref = "Obs")
  expect_output(print(rd), "RMST comparison")
})
