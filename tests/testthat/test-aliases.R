# The former names of the functions remain available as aliases

test_that("the former names are aliases of the new ones", {
  expect_identical(fitdmm, fit_dmm)
  expect_identical(getTransitionMatrix, transition_matrix)
  expect_identical(getStationaryLaw, stationary_law)
  expect_identical(getDistribution, state_distribution)
  expect_identical(lengthWord_probabilities, length_word_probabilities)
  expect_identical(failureRate, failure_rate)
})

test_that("the former names give the same results, without warning", {
  x <- model_ab1(8)
  expect_identical(expect_silent(getTransitionMatrix(x, 3)), transition_matrix(x, 3))
  expect_identical(getStationaryLaw(x, 3), stationary_law(x, 3))
  expect_identical(getDistribution(x, 3), state_distribution(x, 3))
  expect_identical(failureRate(x, 0, 4, "a"), failure_rate(x, 0, 4, "a"))
  s <- simulate(x, seed = 1)
  expect_identical(suppressWarnings(fitdmm(s, 1, 1, c("a", "b"))),
                   suppressWarnings(fit_dmm(s, 1, 1, c("a", "b"))))
})

test_that("the former names of the arguments are accepted", {
  s <- rep(c("a", "b", "b", "a", "b"), 20)
  st <- c("a", "b")
  expect_identical(fit_dmm(s, 1, 1, st, init.estim = "freq", fit.method = "sum"),
                   fit_dmm(s, 1, 1, st, init_estim = "freq", fit_method = "sum"))
  x <- model_ab2(8)
  expect_identical(stationary_law(x, all.pos = TRUE), stationary_law(x, all_pos = TRUE))
  expect_identical(stationary_law(x, 3, internal = TRUE), stationary_law(x, 3, words = TRUE))
  expect_identical(state_distribution(x, all.pos = TRUE), state_distribution(x, all_pos = TRUE))
  expect_identical(failure_rate(x, 0, 4, "a", failure.rate = "RG"), failure_rate(x, 0, 4, "a", type = "RG"))
  expect_warning(r <- reliability(x, 0, 4, "a", ncpu = 4), "ignored")
  expect_identical(r, reliability(x, 0, 4, "a"))
  expect_error(fit_dmm(s, 1, 1, st, init.estim = "freq", init_estim = "mle"), "former name")
  expect_error(fit_dmm(s, 1, 1, st, wrong = 1), "unused argument: wrong")
})

test_that("the results with a graphic are named lists", {
  x <- model_ab1(8)
  r <- list(reliability(x, 0, 4, "a"), availability(x, 0, 4, "a"), maintainability(x, 0, 4, "a"),
            failure_rate(x, 0, 4, "a"), distributions(x), stationary_distributions(x),
            word_probabilities("ab", c(0, 3), x), words_probabilities(c("ab", "b"), c(0, 3), x),
            length_word_probabilities(2, c("a", "b", "b", "a"), c(1, 3), x))
  for (l in r) {
    expect_named(l, c("values", "plot"))
    expect_null(l$plot)
    expect_identical(l[[1]], l$values)
  }
  expect_s3_class(reliability(x, 0, 4, "a", plot = TRUE)$plot, "ggplot")
})
