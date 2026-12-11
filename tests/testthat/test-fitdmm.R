data(lambda, package = "drimmR")
dna <- c("a", "c", "g", "t")
seq1 <- lambda[1:2000]

test_that("fitdmm accepts a custom initial law", {
  for (init in list(c(0.1, 0.2, 0.3, 0.4), c(0.7, 0.1, 0.1, 0.1), c(0.6, 0.2, 0.1, 0.1))) {
    fit <- fitdmm(seq1, 1, 1, dna, init.estim = init)
    expect_equal(unname(fit$init), init)
    expect_equal(names(fit$init), dna)
  }
  expect_error(fitdmm(seq1, 1, 1, dna, init.estim = c(0.5, 0.2, 0.2, 0.2)), "sum")
  expect_error(fitdmm(seq1, 1, 1, dna, init.estim = c(0.5, 0.5)), "Length")
})

test_that("fitdmm checks its arguments", {
  expect_error(fitdmm(matrix(seq1, ncol = 2), 1, 1, dna), "matrix")
  expect_error(fitdmm(seq1, 1.5, 1, dna), "integer")
  expect_error(fitdmm(seq1, 1, 1, c("a", "c")), "not in 'states'")
  expect_error(fitdmm(seq1, 1, 1, dna, fit.method = "other"))
})

test_that("the order of the states does not change the model", {
  sorted <- fitdmm(seq1, 1, 1, dna, init.estim = "freq")
  reversed <- fitdmm(seq1, 1, 1, rev(dna), init.estim = "freq")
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

test_that("fitdmm estimates the transition matrices of a simulated model", {
  set.seed(1)
  x <- model_ab1(length = 20000)
  s <- simulate(x, sequence_size = 20001)
  fit <- fitdmm(s, 1, 1, ab, init.estim = "freq")
  expect_equal(fit$matrices$Pi0, x$matrices$Pi0, tolerance = 0.05)
  expect_equal(fit$matrices$Pi1, x$matrices$Pi1, tolerance = 0.05)
})

test_that("positions = 'relative' with fit.method = 'sum'", {
  data(lambda, package = "drimmR")
  dna <- c("a", "c", "g", "t")
  s1 <- lambda[1:1501]; s2 <- lambda[3001:3801]
  a <- fitdmm(list(s1, s2), 1, 2, dna, init.estim = "freq")
  expect_equal(a$positions, "absolute")
  r <- fitdmm(list(s1, s2), 1, 2, dna, init.estim = "freq", positions = "relative")
  expect_equal(r$positions, "relative")
  expect_false(isTRUE(all.equal(a$matrices, r$matrices)))
  # sequences of the same length: relative = absolute
  expect_equal(fitdmm(list(s2, s2), 1, 2, dna, positions = "relative")$matrices,
               fitdmm(list(s2, s2), 1, 2, dna)$matrices)
  # with relative positions, the log-likelihood of each sequence uses its own length
  ll <- attr(logLik(r, list(s1, s2)), "by.sequence")
  r1 <- r; r1$positions <- NULL; r1$length <- 1500L
  r2 <- r; r2$positions <- NULL; r2$length <- 800L
  expect_equal(unname(ll), c(as.numeric(logLik(r1, list(s1))), as.numeric(logLik(r2, list(s2)))))
  # "mean" has relative positions; "mean" with absolute positions is an error
  expect_equal(fitdmm(list(s1, s2), 1, 1, dna, fit.method = "mean")$positions, "relative")
  expect_error(fitdmm(list(s1, s2), 1, 1, dna, fit.method = "mean", positions = "absolute"),
               "relative")
  expect_error(fitdmm(list(s1, s2), 1, 1, dna, positions = "x"))
})
