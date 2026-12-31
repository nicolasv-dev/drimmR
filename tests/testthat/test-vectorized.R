# The vectorized computations give the same values as the position by
# position definitions

test_that("stationary laws at all positions", {
  for (x in list(model_ab1(), model_ab2())) {
    all <- stationary_law(x, all_pos = TRUE)
    expect_equal(rownames(all), paste0("pos ", 0:x$length))
    for (p in c(0, 1, 4, x$length))
      expect_equal(unname(all[p + 1, ]), unname(as.vector(stationary_law(x, p))))
    sd <- stationary_distributions(x, start = 0, end = x$length)$values
    expect_equal(unname(sd[, ab]), unname(all))
  }
})

test_that("word probabilities of order 2 models", {
  x <- model_ab2(length = 10)
  # exact law of (X_3, X_4): law of the words of length 2 propagated from x$init
  v <- as.vector(x$init)
  for (t in 2:4) v <- as.vector(v %*% drimmR:::.word_transition_matrix(x, t))
  names(v) <- rownames(x$matrices$Pi0)
  expect_equal(unname(word_probability("aba", 3, x)),
               unname(v[["ab"]] * transition_matrix(x, 5)["ab", "a"]))
  # word shorter than the order: words of length 2 (X_3, X_4) ending with the word
  expect_equal(unname(word_probability("b", 4, x)), unname(v[["ab"]] + v[["bb"]]))
  wp <- words_probabilities(c("aba", "b", "ab"), c(2, 6), x)$values
  for (j in 1:3) for (p in 2:6)
    expect_equal(wp[p - 1, j + 1], unname(word_probability(c("aba", "b", "ab")[j], p, x)))
  expect_equal(word_probabilities("aba", c(2, 6), x)$values$probability, wp[, 2])
})

test_that("simulation of an order 2 model", {
  set.seed(2)
  x <- model_ab2(length = 40000)
  s <- simulate(x, sequence_size = 40001)
  fit <- fit_dmm(s, 2, 1, ab, init_estim = "freq")
  expect_equal(fit$matrices$Pi0, x$matrices$Pi0, tolerance = 0.06)
  expect_equal(fit$matrices$Pi1, x$matrices$Pi1, tolerance = 0.06)
})

test_that("word probabilities agree with exact values (enumeration of the sequences)", {
  # order 2 model, alphabet {a, b}, n = 4, first two states drawn from the stationary
  # law of Pi_{1/n}; reference values computed by enumerating the 32 sequences
  M0 <- matrix(c(0.9, 0.1, 0.4, 0.6, 0.7, 0.3, 0.2, 0.8), 4, byrow = TRUE)
  M1 <- matrix(c(0.3, 0.7, 0.8, 0.2, 0.5, 0.5, 0.1, 0.9), 4, byrow = TRUE)
  x0 <- dmm(ab, init = rep(0.25, 4), matrices = list(M0, M1), order = 2, length = 4)
  x <- dmm(ab, init = as.vector(stationary_law(x0, 1, words = TRUE)),
           matrices = list(M0, M1), order = 2, length = 4)
  expect_equal(words_probabilities("aba", c(0, 2), x)$values[, 2], c(0.0804598, 0.135172, 0.177103),
               tolerance = 1e-5)
  expect_equal(words_probabilities("ab", c(0, 3), x)$values[, 2], c(0.1341, 0.193103, 0.221379, 0.235638),
               tolerance = 1e-5)
  res <- length_word_probabilities(3, c("a", "b", "a", "b", "a"), c(1, 3), x)$values
  expect_equal(res$probability[2], 0.062069, tolerance = 1e-5)
})
