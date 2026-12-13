# Checks of the arguments: clear error messages naming the argument and the
# allowed values, instead of internal errors

test_that("positions are checked (non-finite, negative, decimal, NA, vector, character)", {
  x <- model_ab1(8)
  for (bad in list(Inf, -1, 2.5, NA, c(1, 2), "3", 9))
    expect_error(getTransitionMatrix(x, bad), "'pos' must be a single integer between 0 and 8")
  expect_error(getTransitionMatrix(x), "'pos' must be given")
  expect_error(getStationaryLaw(x, pos = Inf), "'pos' must be a single integer")
  expect_error(getStationaryLaw(x), "'pos' must be given")
  expect_error(getStationaryLaw(x, all.pos = "yes"), "'all.pos' must be TRUE or FALSE")
  expect_error(getDistribution(x, pos = 0), "between 1 and 8")
})

test_that("words and frames of positions are checked", {
  x <- model_ab1(8)
  expect_error(word_probability("abz", 1, x), "not states of the model")
  expect_error(word_probability("ab", 9, x), "between 0 and 8")
  expect_error(word_probability("abb", 7, x), "must end at most at position n = 8")
  expect_error(word_probabilities("ab", c(5, 2), x), "start must be at most end")
  expect_error(word_probabilities("ab", 3, x), "c\\(start, end\\)")
  expect_error(word_probabilities(c("ab", "ba"), c(1, 3), x), "single word")
  expect_error(words_probabilities(c("ab", "ba"), c(2, 2), x), "smaller than end")
  expect_error(lengthWord_probabilities(2, c("a", "z", "b"), c(1, 2), x), "not in the model")
})

test_that("frames and states of the reliability measures are checked", {
  x <- model_ab1(8)
  expect_error(reliability(x, 0, Inf, "a"), "'k2' must be a single integer")
  expect_error(reliability(x, 5, 3, "a"), "'k2' must be a single integer between 6 and 8")
  expect_error(availability(x, 0, 4, "z"), "'upstates' must be states of the model")
  expect_error(maintainability(x, 0, 4), "'upstates' must be a character vector")
  expect_error(failureRate(x, 0, 4, c("a", "b")), "must not contain all the states")
  expect_error(reliability(x, 0), "'k2' \\(end of the frame\\) must be given")
  expect_error(stationary_distributions(x, end = 100), "'end' must be a single integer")
  expect_error(distributions(x, step = 0), "'step' must be a positive integer")
})
