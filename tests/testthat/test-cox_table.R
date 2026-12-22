test_that("cox_table matches a manual extraction from summary.coxph", {
  colon_d <- survival::colon[survival::colon$etype == 2, ]
  fit <- survival::coxph(survival::Surv(time, status) ~ rx + age + sex, data = colon_d)

  tbl <- cox_table(fit)
  s <- summary(fit)

  expect_equal(tbl$hr, unname(s$conf.int[, "exp(coef)"]))
  expect_equal(tbl$ci_lower, unname(s$conf.int[, 3]))
  expect_equal(tbl$ci_upper, unname(s$conf.int[, 4]))
  expect_equal(tbl$p_value, unname(s$coefficients[, ncol(s$coefficients)]))
  expect_equal(tbl$term, rownames(s$coefficients))
  expect_true(all(tbl$model == "Model"))
})

test_that("cox_table stacks multiple named models", {
  colon_d <- survival::colon[survival::colon$etype == 2, ]
  fit1 <- survival::coxph(survival::Surv(time, status) ~ rx, data = colon_d)
  fit2 <- survival::coxph(survival::Surv(time, status) ~ rx + age, data = colon_d)

  tbl <- cox_table(list(Unadjusted = fit1, Adjusted = fit2))
  expect_setequal(unique(tbl$model), c("Unadjusted", "Adjusted"))
  expect_equal(nrow(tbl), nrow(summary(fit1)$coefficients) + nrow(summary(fit2)$coefficients))
})

test_that("cox_table rejects non-coxph input", {
  expect_error(cox_table(lm(mpg ~ wt, data = mtcars)))
  expect_error(cox_table("not a model"))
})

test_that("print.cox_table runs without error", {
  colon_d <- survival::colon[survival::colon$etype == 2, ]
  fit <- survival::coxph(survival::Surv(time, status) ~ rx, data = colon_d)
  expect_output(print(cox_table(fit)), "HR")
})
