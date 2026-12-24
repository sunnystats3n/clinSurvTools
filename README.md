# clinSurvTools

[![R-CMD-check](https://github.com/sunnystats3n/clinSurvTools/actions/workflows/R-CMD-check.yaml/badge.svg)] (https://github.com/sunnystats3n/clinSurvTools/actions/workflows/R-CMD-check.yaml)

Reporting-oriented tools for time-to-event analysis in **clinical and health-outcomes studies**, built on top of the [`survival`](https://CRAN.R-project.org/package=survival) package.

## What it provides

- **`rmst_single()` / `rmst_diff()`** — restricted mean survival time (RMST): the area under the Kaplan-Meier curve up to a chosen horizon `tau`, and the between-group difference/ratio with Wald confidence intervals and p-values. RMST stays interpretable when the proportional-hazards assumption doesn't hold (crossing survival curves, delayed treatment effects —both common in modern oncology trials), unlike a single hazard ratio. Uses the Greenwood-type variance estimator of Uno et al. (2014, *J Clin Oncol*) and is cross-validated in the test suite against the independently implemented reference package [`survRM2`](https://CRAN.R-project.org/package=survRM2) (Uno 2022) — see [Validation](#validation) below.
- **`plot_km_risktable()` / `risk_table()`** — Kaplan-Meier plot with a number-at-risk table beneath the x-axis, the standard figure format in clinical study reports.
- **`cox_table()`** — tidy hazard-ratio table (HR, 95% CI, p-value) from one or more `coxph` fits, stacked for an unadjusted-vs-adjusted comparison.
- **`landmark_survfit()`** — landmark analysis: restrict to subjects still under observation at a fixed landmark time, re-origin time there, and refit — the standard way to avoid immortal-time bias when a grouping variable (e.g. treatment response) is only knowable after some follow-up has elapsed.
- **` plot.rmst_diff()`** — visualizes an RMST comparison as two Kaplan-Meier curves with the compared area shaded.

## Installation

```r
# install.packages("devtools")
devtools::install_github("sunnystats3n/clinSurvTools")
```

## Usage

```r
library(clinSurvTools)
library(survival)

colon_d <- colon[colon$etype == 2, ]  # death-outcome rows only

# Kaplan-Meier plot with a risk table
plot_km_risktable(colon_d$time, colon_d$status, colon_d$rx)

# RMST comparison between two arms
colon2 <- colon_d[colon_d$rx %in% c("Obs", "Lev+5FU"), ]
colon2$rx <- droplevels(factor(colon2$rx))
rd <- rmst_diff(colon2$time, colon2$status, colon2$rx, tau = 2500, ref = "Obs")
rd
plot(rd)

# Tidy hazard-ratio table, unadjusted vs. adjusted
fit1 <- coxph(Surv(time, status) ~ rx, data = colon_d)
fit2 <- coxph(Surv(time, status) ~ rx + age + sex + nodes, data = colon_d)
cox_table(list(Unadjusted = fit1, Adjusted = fit2))

# Landmark analysis at day 365
landmark_survfit(colon_d$time, colon_d$status, colon_d$rx, landmark = 365)
```

See `vignette("clinSurvTools")` for a full worked example.

## Validation

`rmst_single()` and `rmst_diff()` are not just "trust the formula" — the test suite (`tests/testthat/test-rmst.R`) checks the RMST point estimate, standard error, confidence interval, and between-group difference/ratio against `survRM2::rmst2()` on `survival::colon`, matching to 6 decimal places. `cox_table()` is checked against a manual extraction from `summary.coxph()`, and `risk_table()`/`landmark_survfit()` against hand-computed counts on small constructed examples. The full suite (55 tests) runs under continuous integration on Windows (R release) and Ubuntu (R devel, release, and oldrel-1); macOS is intentionally excluded from the CI matrix due to recurring GitHub Actions runner-availability issues, not a known compatibility problem — see `.github/workflows/R-CMD-check.yaml` for the documented reasoning.

## Citation

If you use clinSurvTools in your research, please cite the software version used:

```r
citation("clinSurvTools")
```

```
Ezichi ON (2026). clinSurvTools: Reporting Tools for Survival and Clinical
Outcomes Analysis. R package version 0.1.0,
https://doi.org/10.5281/zenodo.25582560
```

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25582560.svg)](https://doi.org/10.5281/zenodo.25582560)

A machine-readable [`CITATION.cff`](CITATION.cff) is also provided, which GitHub surfaces under **Cite this repository** in the sidebar.

## Feedback and research collaboration

Independent evaluations, reproducible examples, methodological feedback, and research collaborations are welcome. Please report issues via the [GitHub issue tracker](https://github.com/sunnystats3n/clinSurvTools/issues).

## License

MIT — see `LICENSE`.

## Author

Ogbonnaya Nzie Ezichi
