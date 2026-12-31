## Release summary

drimmR 1.2.1 follows 1.2.0 (2026-12-01). Changes (see NEWS.md):

* logLik(), AIC() and BIC() methods for the class `dmm`;
* consistent snake_case names of functions and arguments; the former names still
  work (aliases);
* exact probabilities of words, and new arguments of `fit_dmm()` for sequences of
  different lengths;
* arguments checked in all the functions, with clear error messages;
* bug fix in `word_probability()` with several words;
* bug fix in `fit_dmm()`: wrong estimates, depending on the locale, when the states mix
  upper and lower case letters; states of several characters are supported;
* bug fix in `failure_rate()` for large times;
* help pages proofread;
* the reliability functions are generic functions, whose methods are also declared to
  the generic functions of smmR with the same names (delayed S3 registration), hence
  smmR in Suggests: both packages can be attached together, in any order, with smmR
  1.1.0 or later (not yet on CRAN).

This version is described in an article to be submitted to The R Journal, which asks
for the version described to be on CRAN.

## Test environments

* local Ubuntu 22.04.5 LTS, R 4.6.2
* GitLab CI (rocker/verse 4.6.2 and rocker/r-ver devel)
* win-builder (R-devel)

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are currently no reverse dependencies on CRAN.
