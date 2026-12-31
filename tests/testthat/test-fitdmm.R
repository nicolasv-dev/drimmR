data(lambda, package = "drimmR")
dna <- c("a", "c", "g", "t")
seq1 <- lambda[1:2000]

test_that("fit_dmm accepts a custom initial law", {
  for (init in list(c(0.1, 0.2, 0.3, 0.4), c(0.7, 0.1, 0.1, 0.1), c(0.6, 0.2, 0.1, 0.1))) {
    fit <- fit_dmm(seq1, 1, 1, dna, init_estim = init)
    expect_equal(unname(fit$init), init)
    expect_equal(names(fit$init), dna)
  }
  expect_error(fit_dmm(seq1, 1, 1, dna, init_estim = c(0.5, 0.2, 0.2, 0.2)), "sum")
  expect_error(fit_dmm(seq1, 1, 1, dna, init_estim = c(0.5, 0.5)), "Length")
})

test_that("fit_dmm checks its arguments", {
  expect_error(fit_dmm(matrix(seq1, ncol = 2), 1, 1, dna), "matrix")
  expect_error(fit_dmm(seq1, 1.5, 1, dna), "integer")
  expect_error(fit_dmm(seq1, 1, 1, c("a", "c")), "not in 'states'")
  expect_error(fit_dmm(seq1, 1, 1, dna, fit_method = "other"))
})

test_that("the order of the states does not change the model", {
  sorted <- fit_dmm(seq1, 1, 1, dna, init_estim = "freq")
  reversed <- fit_dmm(seq1, 1, 1, rev(dna), init_estim = "freq")
  expect_equal(reversed$states, dna)
  expect_equal(reversed$matrices, sorted$matrices)
  expect_equal(reversed$init, sorted$init)
  expect_equal(word_probability("ac", 10, reversed), word_probability("ac", 10, sorted))
})

test_that("dmm keeps the user's order of unnamed rows and columns", {
  M <- matrix(c(0.9, 0.1, 0.4, 0.6), 2, byrow = TRUE)  # rows and columns b, a
  x <- dmm(c("b", "a"), init = c(0.5, 0.5), matrices = list(M, M), order = 1, length = 10)
  expect_equal(x$states, ab)
  expect_equal(unname(x$matrices$Pi0["a", ]), c(0.6, 0.4))
})

test_that("fit_dmm estimates the transition matrices of a simulated model", {
  set.seed(1)
  x <- model_ab1(length = 20000)
  s <- simulate(x, sequence_size = 20001)
  fit <- fit_dmm(s, 1, 1, ab, init_estim = "freq")
  expect_equal(fit$matrices$Pi0, x$matrices$Pi0, tolerance = 0.05)
  expect_equal(fit$matrices$Pi1, x$matrices$Pi1, tolerance = 0.05)
})

test_that("positions = 'relative' with fit_method = 'sum'", {
  data(lambda, package = "drimmR")
  dna <- c("a", "c", "g", "t")
  s1 <- lambda[1:1501]; s2 <- lambda[3001:3801]
  a <- fit_dmm(list(s1, s2), 1, 2, dna, init_estim = "freq")
  expect_equal(a$positions, "absolute")
  r <- fit_dmm(list(s1, s2), 1, 2, dna, init_estim = "freq", positions = "relative")
  expect_equal(r$positions, "relative")
  expect_false(isTRUE(all.equal(a$matrices, r$matrices)))
  # sequences of the same length: relative = absolute
  expect_equal(fit_dmm(list(s2, s2), 1, 2, dna, positions = "relative")$matrices,
               fit_dmm(list(s2, s2), 1, 2, dna)$matrices)
  # with relative positions, the log-likelihood of each sequence uses its own length
  ll <- attr(logLik(r, list(s1, s2)), "by.sequence")
  r1 <- r; r1$positions <- NULL; r1$length <- 1500L
  r2 <- r; r2$positions <- NULL; r2$length <- 800L
  expect_equal(unname(ll), c(as.numeric(logLik(r1, list(s1))), as.numeric(logLik(r2, list(s2)))))
  # "mean" has relative positions by default
  expect_equal(fit_dmm(list(s1, s2), 1, 1, dna, fit_method = "mean")$positions, "relative")
  expect_error(fit_dmm(list(s1, s2), 1, 1, dna, positions = "x"))
})

test_that("model_length: common length or one length per sample path, sum and mean", {
  data(lambda, package = "drimmR")
  dna <- c("a", "c", "g", "t")
  s1 <- lambda[1:1501]; s2 <- lambda[3001:3801]          # m_1 = 1500, m_2 = 800
  # degree 2 on short sequences: negative estimates are expected (and corrected)
  fs <- function(...) suppressWarnings(fit_dmm(list(s1, s2), 1, 2, dna, init_estim = "freq", ...))
  # NULL: positions decide; model_length = max length - 1 is "absolute"
  expect_equal(fs()$model_lengths, c(1500L, 1500L))
  expect_equal(fs(model_length = 1500)$matrices, fs()$matrices)
  # one length per sample path equal to the numbers of states - 1 is "relative"
  expect_equal(fs(model_length = c(1500, 800))$matrices, fs(positions = "relative")$matrices)
  expect_equal(fs(fit_method = "mean", model_length = c(1500, 800))$matrices,
               fs(fit_method = "mean")$matrices)
  # larger common length: the model has this length
  m <- fs(model_length = 3000)
  expect_equal(m$length, 3000L)
  expect_equal(m$positions, "absolute")
  expect_false(isTRUE(all.equal(m$matrices, fs()$matrices)))
  # "mean" with a common length (absolute positions) is allowed: mean of the
  # fits of the sample paths with this length (here without negative values to correct, since the
  # raw solutions are averaged before the correction)
  t1 <- lambda[1:5001]; t2 <- lambda[10001:14001]
  mm <- fit_dmm(list(t1, t2), 1, 1, dna, init_estim = "freq", fit_method = "mean", model_length = 6000)
  f1 <- fit_dmm(list(t1), 1, 1, dna, init_estim = "freq", model_length = 6000)
  f2 <- fit_dmm(list(t2), 1, 1, dna, init_estim = "freq", model_length = 6000)
  expect_equal(mm$matrices, Map(function(a, b) (a + b) / 2, f1$matrices, f2$matrices))
  expect_no_error(fs(fit_method = "mean", positions = "absolute"))
  # (b4) one length per sample path
  b4 <- fs(model_length = c(2000, 1000))
  expect_equal(b4$model_lengths, c(2000L, 1000L))
  expect_equal(b4$positions, "given")
  expect_equal(b4$length, 2000L)
  ll <- attr(logLik(b4, list(s1, s2)), "by.sequence")
  y1 <- b4; y1$positions <- NULL; y1$length <- 2000L
  y2 <- b4; y2$positions <- NULL; y2$length <- 1000L
  expect_equal(unname(ll), c(as.numeric(logLik(y1, list(s1))), as.numeric(logLik(y2, list(s2)))))
  expect_error(logLik(b4, list(s2)), "same order")
  # errors
  expect_error(fs(model_length = 1000), "at least")
  expect_error(fs(model_length = c(1500, 700)), "at least")
  expect_error(fs(model_length = c(1500, 800, 900)), "one integer")
  expect_error(fs(model_length = 1500, positions = "relative"), "either")
})
