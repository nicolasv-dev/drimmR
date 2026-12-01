## Release summary

drimmR 1.2.0 comes soon after 1.1.0 (2026-11-27). We apologize for the short
interval: the new standard S3 methods are required for the submission of an
article describing the package to the Journal of Statistical Software, whose
software requirements ask for print(), summary() and plot() methods for the
classes of the package, and whose reviewers use the CRAN version.

Changes (see NEWS.md):

* new S3 methods `print()`, `summary()` and `plot()` for the class `dmm`;
* `simulate()` simulates by default a complete sequence X_0, ..., X_n;
* `dmm()`: unnamed rows and initial law follow the order of `states`;
* `getStationaryLaw(all.pos = TRUE)` covers the positions 0 to n and works
  for models of order 0;
* the packages `dplyr` and `reshape2` are no longer used; R (>= 3.5.0) is
  required; `inst/CITATION` added;
* more unit tests (coverage from 74% to 88%).

## Test environments

* local Ubuntu 22.04.5 LTS, R 4.6.2
* GitLab CI (rocker/verse 4.6.2 and rocker/r-ver devel)
* win-builder (R-devel)

## R CMD check results

0 errors | 0 warnings | 1 note

* "Days since last update": see the release summary above.

## Reverse dependencies

There are currently no reverse dependencies on CRAN.
