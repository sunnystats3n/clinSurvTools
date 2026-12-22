## Submission

This is a new release (first submission to CRAN).

## Test environments

* GitHub Actions (r-lib/actions, R-CMD-check workflow), all `R CMD check --as-cran`, status OK on every platform:
  * ubuntu-latest, R release
  * ubuntu-latest, R devel
  * ubuntu-latest, R oldrel-1
  * windows-latest, R release

## R CMD check results

0 errors | 0 warnings | 0 notes (aside from the expected "New submission" note on first upload).

## Downstream dependencies

There are currently no downstream dependencies for this package, as it has not previously been released.

## Validation

`rmst_single()`/`rmst_diff()` (restricted mean survival time) are cross-checked in the test suite
against the independently implemented reference package `survRM2` (Uno 2022) on a public clinical
trial dataset (`survival::colon`), matching point estimates, standard errors, confidence intervals,
and p-values to 6 decimal places. `survRM2` is in Suggests and all tests that use it are guarded
with `testthat::skip_if_not_installed("survRM2")`.
