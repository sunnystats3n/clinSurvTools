test_that("landmark_survfit excludes subjects who didn't reach the landmark", {
  time <- c(1, 2, 5, 8, 10)
  status <- c(1, 0, 1, 0, 1)
  lm <- landmark_survfit(time, status, landmark = 4)

  expect_equal(lm$n_excluded, 2L)
  expect_equal(nrow(lm$data), 3L)
  expect_equal(lm$data$time, c(5, 8, 10) - 4)
  expect_equal(lm$data$status, c(1, 0, 1))
})

test_that("landmark_survfit re-origins time correctly and keeps the boundary case", {
  time <- c(4, 5, 6)
  status <- c(1, 0, 1)
  lm <- landmark_survfit(time, status, landmark = 4)
  # time == landmark exactly: still under observation at the landmark, so kept
  expect_equal(lm$n_excluded, 0L)
  expect_equal(lm$data$time, c(0, 1, 2))
})

test_that("landmark_survfit carries the grouping variable and extra covariates", {
  time <- c(1, 5, 6, 8)
  status <- c(1, 1, 0, 1)
  arm <- factor(c("a", "a", "b", "b"))
  extra <- data.frame(age = c(50, 60, 70, 80))

  lm <- landmark_survfit(time, status, arm, landmark = 3, data = extra)
  expect_equal(as.character(lm$data$arm), c("a", "b", "b"))
  expect_equal(lm$data$age, c(60, 70, 80))
  expect_s3_class(lm$fit, "survfit")
})

test_that("landmark_survfit fits a single-group survfit when arm is omitted", {
  colon_d <- survival::colon[survival::colon$etype == 2, ]
  lm <- landmark_survfit(colon_d$time, colon_d$status, landmark = 365)
  expect_equal(lm$n_excluded, sum(colon_d$time < 365))
  expect_s3_class(lm$fit, "survfit")
  expect_null(lm$data$arm)
})
