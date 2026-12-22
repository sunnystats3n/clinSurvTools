test_that("risk_table counts subjects still under follow-up at each landmark", {
  time <- c(1, 3, 5, 7, 9)
  arm <- factor(c("a", "a", "a", "b", "b"))
  tbl <- risk_table(time, arm, times = c(0, 4, 8))

  expect_equal(unname(tbl["a", ]), c(3L, 1L, 0L))
  expect_equal(unname(tbl["b", ]), c(2L, 2L, 1L))
})

test_that("risk_table with no arm treats everyone as one group", {
  time <- c(1, 2, 3, 4, 5)
  tbl <- risk_table(time, times = c(0, 3, 6))
  expect_equal(rownames(tbl), "All")
  expect_equal(unname(tbl["All", ]), c(5L, 3L, 0L))
})

test_that("risk_table at time 0 equals the group sample size", {
  colon_d <- survival::colon[survival::colon$etype == 2, ]
  tbl <- risk_table(colon_d$time, colon_d$rx, times = 0)
  expect_equal(unname(tbl[, 1]), as.integer(table(colon_d$rx)))
})

test_that("plot_km_risktable runs without error and returns fit + table", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  colon_d <- survival::colon[survival::colon$etype == 2, ]
  out <- plot_km_risktable(colon_d$time, colon_d$status, colon_d$rx)

  expect_s3_class(out$fit, "survfit")
  expect_true(is.matrix(out$risk_table))
})

test_that("plot_km_risktable works for a single group (no arm)", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  colon_d <- survival::colon[survival::colon$etype == 2, ]
  out <- plot_km_risktable(colon_d$time, colon_d$status)
  expect_equal(rownames(out$risk_table), "All")
})
