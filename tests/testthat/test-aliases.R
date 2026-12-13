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
