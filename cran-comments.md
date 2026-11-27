## Release summary

drimmR 1.1.0 is a bug-fix and maintenance release (see NEWS.md):

* bug fixes in `fitdmm()` (custom initial law, order of the states),
  `loglik()`/`aic()`/`bic()`, `distributions()`/`getDistribution()` for
  orders >= 2, and in the reliability measures (`reliability()` and
  `maintainability()` were shifted by one position);
* `simulate()` is now a method of `stats::simulate()`, so that loading the
  package no longer masks `stats::simulate`;
* new function `dmm()` to specify a model;
* unit tests added (`tests/testthat`);
* the computations are vectorized and the dependencies on `parallel`,
  `parallelly`, `doParallel` and `foreach` are removed;
* the vignette is updated; its figure, which was broken in 1.0.4, is
  replaced by a table.

## Test environments

* local Ubuntu 22.04.5 LTS, R 4.6.2
* GitLab CI (rocker/verse 4.6.2 and rocker/r-ver devel)
* win-builder (R-devel)

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are currently no reverse dependencies on CRAN.
