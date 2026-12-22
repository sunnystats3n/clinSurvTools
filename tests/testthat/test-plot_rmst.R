test_that("plot.rmst_diff runs without error", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  colon_d <- survival::colon[survival::colon$etype == 2, ]
  colon2 <- colon_d[colon_d$rx %in% c("Obs", "Lev+5FU"), ]
  colon2$rx <- droplevels(factor(colon2$rx))

  rd <- rmst_diff(colon2$time, colon2$status, colon2$rx, tau = 2000, ref = "Obs")
  result <- plot(rd)
  expect_s3_class(result, "rmst_diff")
})
