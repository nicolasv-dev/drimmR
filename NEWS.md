# drimmR 1.2.1

## Changes

- Wrong estimates corrected in `fit_dmm()` (and wrong names in `dmm()`): when the states mix upper and lower case letters or accented letters (for example `a`, `A`, `b`), the rows of the transition matrices could be exchanged, depending on the language of the system. States all in lower case, or all in upper case, were not concerned.
- The states may have several characters (`"up"`, `"down"`): previously, such states gave wrong row names, a missing log-likelihood or an error.
- `failure_rate()` is computed step by step, and is now correct for large times: it was wrong, then equal to 1, once the reliability was close to the smallest number of the machine.
- `fit_dmm(init_estim = "freq")`: for an order greater than 1 and several sequences, the words are counted in each sequence (words across the end of a sequence and the beginning of the next one were also counted). A custom initial law with names that are not those of the words is an error (it gave missing values).
- `plot()`: the graphical parameters `main`, `ylim`, `xlab`, `ylab`, `col`, `lty` and `type` can be given (they gave an error). `summary()` works when the stationary law is not unique at some position, and `stationary_law()` gives a clear error in this case. `simulate(seed = )` restores the state of the random number generator. `plot` and `k` (`AIC()`) are checked.
- Consistent names (snake_case): `fit_dmm()`, `transition_matrix()`, `stationary_law()`, `state_distribution()`, `length_word_probabilities()` and `failure_rate()`. The former names `fitdmm()`, `getTransitionMatrix()`, `getStationaryLaw()`, `getDistribution()`, `lengthWord_probabilities()` and `failureRate()` remain available as aliases, without warning.
- Consistent names of the arguments: `init_estim` and `fit_method` in `fit_dmm()`, `all_pos` in `stationary_law()` and `state_distribution()`, `type` in `failure_rate()`. The former names `init.estim`, `fit.method`, `all.pos` and `failure.rate` are still accepted. The argument `ncpu`, which had no effect, is removed: it is ignored, with a warning. An unknown argument is an error.
- The functions that can return a graphic (`reliability()`, `availability()`, `maintainability()`, `failure_rate()`, `distributions()`, `stationary_distributions()`, `word_probabilities()`, `words_probabilities()`, `length_word_probabilities()`) return a list with the names `values` and `plot` (the list had no names; `[[1]]` and `[[2]]` still work).
- `state_distribution(x, pos)` gives the law of the state for every order, as with `all_pos = TRUE` (for the orders greater than 1, it gave the law of the word of length `k` ending at `pos`). The new argument `words = TRUE` gives the law of the words; it is also available in `stationary_law()`, where it replaces the argument `internal`.
- `fit_dmm()`: new arguments `positions` and `model_length`, independent of `fit_method`, to choose the position `t / n_h` of the transitions of each sample path `h` (settings (b1) to (b4) of the help page): `positions = "absolute"` (default for `"sum"`: the sample paths are aligned on their first state and normalized by the length of the longest one), `positions = "relative"` (default for `"mean"`: each sample path normalized by its own length), or `model_length` = one length `n` common to all the sample paths (beginnings of chains of length `n`, which may be larger than the longest sample path) or one length `n_h` per sample path (beginnings of chains of known lengths, setting (b4)). All of them work with `"sum"` and `"mean"`. `fit_method = "sum", positions = "relative"` estimates the model of `"mean"` from all the sample paths at once, which also works for short sample paths. The fitted object has new components `positions` (`"absolute"`, `"relative"` or `"given"`) and `model_lengths`; the log-likelihood (`logLik()`, `AIC()`, `BIC()`) of a sample path uses its length `n_h` (for `"mean"`, it used the length of the model, which only differs for sample paths of different lengths).
- `word_probability()`, `word_probabilities()`, `words_probabilities()` and `length_word_probabilities()` give exact probabilities: the law of the `k` states preceding the word is propagated from the initial law `x$init` with the transition matrices, as in `state_distribution()` (previously, the `k` first states of a word at position `p` were drawn from the stationary law of `Pi_{p/n}`, an approximation accurate only when the drift is slow). The sum of the probabilities of a word over the positions is now its expected number of occurrences.
- `fit_dmm()`: the default initial law is now `init_estim = "stationary"`, the stationary law of `Pi_{(k-1)/n}` on the words of length `k` (previously `"mle"`, which is a Dirac mass on the first word for a single sequence). The log-likelihood (`loglik()`, `aic()`, `bic()`) contains the log probability of the first word under the initial law, so that its values change slightly for models fitted with the default; use `init_estim = "mle"` to recover the previous behaviour. The parameters of the initial law are not counted in the number of parameters (with `"stationary"`, there are none).
- Log-likelihood and information criteria through the generic functions of `stats`, as in `smmR`: `logLik(x, sequences)` (summed over the sequences, one value per sequence in the attribute `by.sequence`), `AIC(x, sequences)`, `BIC(x, sequences)`. The functions `loglik()`, `aic()` and `bic()` are deprecated (they still work, with a warning); their names are too common, and other packages with the same names would mask them.
- `simulate()`: the argument giving the length of the simulated sequences is renamed `sequence_size` (number of simulated states: `sequence_size = m + 1` gives `X_0, ..., X_m`, at most `n + 1` for a model of length `n`). Its former name `model_size` suggested the length `n` of the model; it still works, with the same meaning, but gives a deprecation warning. Giving both is an error, as well as giving an unknown argument (previously ignored).
- The error message of `simulate()` for a too long sequence gives the maximum `n + 1`.
- Checks of the arguments: positions (`pos`, `start`, `end`, `k1`, `k2`), frames `c(start, end)`, words, `upstates` and logical flags are checked by all the functions, with error messages that name the argument and give the allowed values (for example, `transition_matrix(x, pos = Inf)` gave an internal error and `pos = -1` the message "Position must not have decimal parts"). `stationary_distributions()` now checks that `end` does not exceed the length of the model.
- `fit_dmm()` and `dmm()` check `states` (at least two unique states), `order` (at most 10^6 contexts; a huge order caused an infinite recursion) and `degree` (smaller than the length of the sequences); `fit_dmm()` stops with a clear message when the sequences are too short or when the least squares system of a context is singular (the context is too rare), instead of an error of `solve()`. `print()` checks `digits`, `plot()` checks `contexts`, `simulate()` checks `seed`, and `failure_rate()` checks `type`.
- `reliability()`, `availability()`, `maintainability()`, `failure_rate()` and `failureRate()` are generic functions with a method for the class `dmm`, declared also to the generic functions of `smmR` which have the same names: `drimmR` and `smmR` can be attached together, in any order. The calls are unchanged. `distributions()`, `stationary_distributions()`, `word_probability()`, `word_probabilities()`, `words_probabilities()` and `length_word_probabilities()` are also generic functions, with a method for the class `dmm`. `transition_matrix()` accepts further arguments for the methods of other packages. `R (>= 3.6.0)` is required.
- New methods `coef()` (points of support in a named vector) and `nobs()` (number of states of the sequences used to fit the model, component `nobs` of the fitted object).
- `simulate()`: an argument `nsim` given by name is no longer taken for the former positional argument `output_file` (`simulate(x, nsim = "a")` wrote a file `a`).

## Bug Fixes

- `word_probability()` with several words returned `NA` for all the words but the first.

## Documentation

- The help pages were proofread and rewritten: titles in title case, complete descriptions of the arguments and of the returned values, formulas readable in the text help.
- The generic functions and their `dmm` methods (`transition_matrix()`, `stationary_law()`, `state_distribution()`) share a single help page; the deprecated functions `loglik()`, `aic()` and `bic()` are documented together in `?"drimmR-deprecated"`.
- `?lambda` states that the sequence differs from GenBank J02459.1 at 4 positions, and the script `data-raw/lambda.R` of the source repository rebuilds the data from GenBank.
- The pkgdown site is given in the field URL of DESCRIPTION.
- The references of the help pages are corrected (Barbu and Vergne, 2019, volume 21, pages 1407--1429; Roy and Gupta, 1992).

---

# drimmR 1.2.0

## New Features

- Standard S3 methods for the class `dmm`: `print()` shows the characteristics of the model (order, degree, length, states, number of parameters, initial law and points of support) instead of the whole list; `summary()` adds the stationary laws of the states at the beginning, in the middle and at the end of the sequence and, for given sequences, their length, log-likelihood, AIC and BIC; `plot()` draws the transition probabilities (one panel per context) or the stationary laws along the sequence.

## Changes

- `simulate()` now simulates by default a complete sequence `X_0, ..., X_n` of the model, that is `model_size = n + 1` states (previously `n`).
- `dmm()`: without names, the rows of the transition matrices and the initial law follow the order of `states` given by the user, as the columns already did (previously, the rows and the initial law were read in the alphabetical order of the states while the columns followed `states`, so that a model given with `states = c("u", "d")` was silently misread). The same rule applies to an unnamed initial law given to `fitdmm()`.
- The column names of `words_probabilities()` no longer contain a trailing space (`"probability word 'cgt'"` instead of `"probability word 'cgt '"`).
- The warning given by `fitdmm()` when negative estimated probabilities are set to 0 is clearer (number of such probabilities and their minimum, instead of "Error in model"), and is no longer given for values that are negative only by rounding errors.
- The argument `internal` of `getStationaryLaw()`, `getDistribution()` and `word_probability()` is documented as being for internal use only.
- `getStationaryLaw(all.pos = TRUE)` gives the stationary laws at the positions 0 to n (previously 1 to n, the position 0 being omitted), and works for models of order 0 (it failed).

## Bug Fixes

- `plot()` failed for models of order 0.
- The graphics of `lengthWord_probabilities()` no longer contain a spurious label (`fill = "Package :"`).

## Other Changes

- `R (>= 3.5.0)` is required (the code uses `isFALSE()`; `R (>= 2.10)` was declared).
- The packages `dplyr` and `reshape2` are no longer used: the graphics of `words_probabilities()` and `lengthWord_probabilities()` are built with base R.
- `citation("drimmR")` gives the package and the two articles describing the methods (`inst/CITATION`).
- The documentation of the data `lambda` gives its format, its source (GenBank J02459) and a reference.
- Vignette: the link to the former WebDRIMM server, which no longer exists, is replaced by the source code repository of WebDRIMM (<https://github.com/nicolasv-dev/webdrimm>).
- The reference index of the pkgdown site groups the functions by task.
- More unit tests (coverage from 74% to 88%): the estimators `"mle"`, `"prod"`, `"stationary"` and `"unif"` of the initial law, models of order 0, output files and graphics, `fit.method = "mean"` with sequences of different lengths, the checks of `dmm()`, the default length of `simulate()`, the names of the outputs and the citation.

---

# drimmR 1.1.0

## New Features

- Added `dmm()` to create a `dmm` object from parameters given by the user (points of support transition matrices, initial law, order, degree and length), like `smmparametric()` and `smmnonparametric()` in `smmR`.

## Breaking Changes

- The initial law of a `dmm` object is now stored in `x$init` (instead of `x$init.estim`). It is always a named numeric vector, in the same order as the rows of the transition matrices. The argument `init.estim` of `fitdmm()` is unchanged.
- `simulate()` and `simulate.dmm()` no longer have an `ncpu` argument, since the simulation is sequential.
- `simulate()` is now a method of `stats::simulate()` (`simulate(object, nsim = 1, seed = NULL, output_file = NULL, model_size = NULL, ...)`), so loading `drimmR` no longer masks `stats::simulate`. Several sequences can be simulated (`nsim`) and the seed can be given. The former call `simulate(x, output_file, model_size)` with positional arguments still works but is deprecated. `simulate()` no longer prints a message.

## Other Changes

- `DESCRIPTION`: Geoffray Brelurut and Georges Sadaka are added as authors to `Authors@R`; the description is rewritten.
- Vignette: the sections on the simulation and on the reliability measures use the names of the functions and arguments of the package (`simulate()`, `availability()`, `reliability()`, `maintainability()`, `failureRate()`, `upstates`, `failure.rate`), the arguments `fit.method` and `init.estim` of `fitdmm()` are described, and the formulas of the BMP and RG failure rates are displayed correctly.

- Faster computations: the transition matrices of a range of positions are computed at once (vectorized), and the distributions, stationary laws, reliability measures, word probabilities and simulations use them. On the phage lambda (48 501 positions, order 1), `distributions()` over the whole sequence takes 0.3 s, `getStationaryLaw(all.pos = TRUE)` about 3 s instead of about 30 s, `words_probabilities()` and `word_probabilities()` are about 25 times faster and `simulate()` about 4 times faster.
- The packages `parallel`, `parallelly`, `doParallel` and `foreach` are no longer used: the parallel computations cost more than they saved. The argument `ncpu` is kept for compatibility and has no effect.
- `getStationaryLaw()` no longer warns about the computation time for orders > 1.
- `fitdmm(fit.method = "mean")` uses the length of each sequence for its own estimator without changing the length of the model (the last sequence could set it).

## Bug Fixes

- `getTransitionMatrix()` now always returns a stochastic matrix: negative probabilities, which can occur when `degree > 1` (negative Lagrange coefficients), are set to 0 and each row is normalized. `simulate.dmm()` uses the same normalization.
- `simulate.dmm()` now draws each state conditionally on the `order` previous states of the simulated sequence. It previously used the first `order` states for every position, so the simulated sequences were not drifting Markov chains.
- `simulate.dmm()` now draws the `order` first states according to the initial law `x$init` (they were previously drawn independently from the stationary law).
- `fitdmm()` and `failureRate()` can be called without `init.estim` and `failure.rate`: the defaults (`"mle"` and `"BMP"`) failed with "the condition has length > 1".
- `fitdmm()` now normalizes the position of `X_t` as `t / n`, as `getTransitionMatrix()` and `simulate.dmm()` do. It previously used `(t + 1) / (n - 1)`, so that the normalized positions exceeded 1 at the end of the sequence (differences of order `1/n` on the estimates).
- `fitdmm()`: a custom initial law (numeric vector `init.estim`) failed with "'length = 4' in coercion to 'logical(1)'"; its sum is now compared to 1 with a tolerance.
- `fitdmm()` and `dmm()`: the states are sorted in alphabetical order in the returned object. With states given in another order, `fitdmm()` labelled the columns of the transition matrices with the wrong states (and `word_probability()` used the wrong rows).
- `fitdmm()` now rejects a non-integer `order` or `degree` (`order = 1.5` led to an infinite recursion), sequences given as a matrix (with the intended message), states absent from `states` and an unknown `fit.method`. The documented `fit.method = "mean"` is now described.
- `loglik()` (and therefore `aic()` and `bic()`) now computes the log-likelihood of the model: initial law `x$init` for the `order` first states (instead of stationary laws), transition matrix at position `t` for `X_t` (instead of `t - 1`) and all the transitions for orders >= 3.
- `getDistribution(all.pos = TRUE)` and `distributions()` work for orders >= 2; `distributions()` uses the initial law `x$init` (instead of the stationary law at `start + order - 1`).
- `distributions()` and `stationary_distributions()` can be called without `step` (default 1; `step = NULL` failed).
- `reliability()` and `maintainability()` were shifted by one position: they returned 1 (resp. 0) at position 0 and the value of position `k - 1` at position `k`. Now `R(k) = P(X_0, ..., X_k in U)` and `M(k) = 1 - P(X_0, ..., X_k in D)` (for order k > 1, the `k` first states are those of the initial word). `failureRate()` is computed from the corrected reliability, with `R(-1) = 1`.
- `availability()`, `reliability()`, `maintainability()` and `failureRate()` check `k2` (the end of the frame was not checked) and compute the products of matrices recursively.
- `lengthWord_probabilities()` returns numeric `position` and `probability` columns (all the columns were character strings), and the word beginning at `sequence[i]` is studied at position `i - 1` of the model (`sequence[i]` is `X_{i-1}`).
- `word_probability()`: words shorter than the order are handled (sum over the words of length `order` beginning with the word).
- Unit tests (`tests/testthat`): exact laws, log-likelihood and reliability measures computed by enumeration of all the sequences of small models.
- The vignette no longer contains the flowchart `fig.jpg`: it described another program rather than this package, and in 1.0.4 the file was a Git LFS pointer displayed as a broken image. It is replaced by a table of the functions by task. Duplicated section anchors of the vignette are fixed.

---

# drimmR 1.0.4 (2026-10-09)

## Bug Fixes

- Restored the `vignettes/` directory and `VignetteBuilder: knitr` in `DESCRIPTION`, so `vignette("drimmR")` is available again.
- `utils` is no longer listed in `Suggests` while being imported in `NAMESPACE`.
- `parallelly` is imported with `@importFrom parallelly availableCores` instead of a full `@import`.
- Vignette examples write their `output_file` to `tempfile()` instead of `file.txt`.

---

# drimmR 1.0.3 (2026-02-12)

## Changes
- add mean method to fitdmm
- minor correction
- fix some NOTEs

---

# drimmR 1.0.0 (2021-03-19)

## New Features
- Set default `ncpu` to 2.
- Added `ncpu` parameter to parallel functions.

## Other Changes
- Changed `donttest` to `testthat` for tests running under 5 seconds.
- Added license file to the repository.
- Added README.
- Added CI/CD pipeline.

---

# drimmR 0.3.0 (2021-03-02)

## Changes
- Updated authors format.
- Replaced `dontrun` examples with `donttest` (WARNING: This caused errors in package compilation because examples use more than 2 nodes).

---

# drimmR 0.2.1 (2021-03-01)

## Documentation
- Updated package description in `DESCRIPTION` file after first review.

---

# drimmR 0.2.0 (2021-02-28)

## Changes
- Removed `foreach` and `doSNOW` packages from code and dependencies (`DESCRIPTION` file) following CRAN pre-test notes.
- Removed `VignetteBuilder` (WARNING: `VignetteBuilder` was later added back to `DESCRIPTION` after adding the "vignette" directory; see `devtools_history.R` file).

## Bug Fixes
- Fixed `k1` parameter in reliability measures (`+k1` is now `NULL` by default).

## Tests
- Added parameter input tests to several functions.

---

# drimmR 0.1.9 (2021-02-25)

## Changes
- Same updates as 2021-02-24.
- Removed plot arguments.
- Added plots in function examples (help pages).
- Deleted vignette directory (see "vignette" directory sent by email).

---

# drimmR 0.1.8 (2021-02-24)

## Documentation
- Updated reference manual (added `drimmR-package` help page).
- Updated following Nicolas Vergne's remarks (email dated 2021-02-24).

---

# drimmR 0.1.7 (2021-02-23)

## Changes
- Changed the `length` attribute of the model from `length(sequence) - 1` to `X_0` to `X_n` in `dmmsum` function, following meeting remarks (2021-02-18).
- Corrected reference manual.

---

# drimmR 0.1.6 (2021-02-22)

## Documentation
- Updated reference manual following Vlad Barbu's corrections (2021-02-20).
- Added `\dontrun` to example code to pass CRAN tests.
- Added `globals.R` for global variables to pass CRAN tests.

---

# drimmR 0.1.5 (2021-02-19)

## Documentation
- Updated reference manual (description page, added optional `output_file` argument to several functions, added references, and corrections following tests).

---

# drimmR 0.1.4 (2021-02-18)

## Documentation
- Updated reference manual (description page, added details to `getStationaryLaw` and `getDistribution` functions).
- Corrected `words_probas` plot scaling issue.

---

# drimmR 0.1.3 (2021-02-17)

## New Features
- Added reference manual.
- Added vignette (latex errors due to bibtex file).
- Removed `word_expect` function (not yet implemented).

---

# drimmR 0.1.2 (2021-02-16)

## Bug Fixes
- Corrected `words_probas` roxygen imports (filter function was not recognized).
- Updated `simulate` function to return simulated sequences.
- Updated help pages for all functions.

---

# drimmR 0.1.1 (2021-02-15)

## Changes
- Updated package version from 0.2.0 to 1.0.0 in `DESCRIPTION` file.
- Added help descriptions and details for `dmmsum`, `errorRATE`, `availability`, `maintainability`, and `reliability` functions.
- Corrected custom initial law conditions for customizable vectors.
- Fixed word applications and failure rates (replaced toy object `mod` with `x`).
- Added `allgenerics.R` file to gather all S3 generic functions. Deleted former S3 generic function files (e.g., `simulate.R`).

---

# drimmR 0.1.0 (2021-02-12)

## Changes
- Deleted `plot.R` file.
- Added `words_probas` function.

---

# drimmR 0.0.9 (2021-02-10 and 2021-02-11)

## Changes
- Deleted 2 plot functions and integrated them into word applications.
- Updated 3 word applications: `word_proba`, `word_probas`, and `length_probas`.
