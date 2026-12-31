# Checks of the arguments: clear error messages naming the argument and the
# allowed values, instead of internal errors

test_that("positions are checked (non-finite, negative, decimal, NA, vector, character)", {
  x <- model_ab1(8)
  for (bad in list(Inf, -1, 2.5, NA, c(1, 2), "3", 9))
    expect_error(transition_matrix(x, bad), "'pos' must be an integer between 0 and n = 8")
  expect_error(transition_matrix(x), "'pos' must be given")
  expect_error(stationary_law(x, pos = Inf), "'pos' must be an integer")
  expect_error(stationary_law(x), "'pos' must be given")
  expect_error(stationary_law(x, all_pos = "yes"), "'all_pos' must be TRUE or FALSE")
  expect_error(state_distribution(x, pos = 0), "between 1 and n = 8")
})

test_that("words and frames of positions are checked", {
  x <- model_ab1(8)
  expect_error(word_probability("abz", 1, x), "not states of the model")
  expect_error(word_probability("ab", 9, x), "between 0 and n = 8")
  expect_error(word_probability("abb", 7, x), "must end at most at position n = 8")
  expect_error(word_probabilities("ab", c(5, 2), x), "start must be at most end")
  expect_error(word_probabilities("ab", 3, x), "c\\(start, end\\)")
  expect_error(word_probabilities(c("ab", "ba"), c(1, 3), x), "single word")
  expect_error(words_probabilities(c("ab", "ba"), c(2, 2), x), "smaller than end")
  expect_error(length_word_probabilities(2, c("a", "z", "b"), c(1, 2), x), "not in the model")
})

test_that("frames and states of the reliability measures are checked", {
  x <- model_ab1(8)
  expect_error(reliability(x, 0, Inf, "a"), "'k2' must be an integer")
  expect_error(reliability(x, 5, 3, "a"), "'k2' must be an integer between 6 and n = 8")
  expect_error(availability(x, 0, 4, "z"), "'upstates' must be states of the model")
  expect_error(maintainability(x, 0, 4), "'upstates' must be a character vector")
  expect_error(failure_rate(x, 0, 4, c("a", "b")), "must not contain all the states")
  expect_error(reliability(x, 0), "'k2' \\(end of the frame\\) must be given")
  expect_error(stationary_distributions(x, end = 100), "'end' must be an integer")
  expect_error(distributions(x, step = 0), "'step' must be a positive integer")
})

test_that("other arguments give clear errors instead of internal ones", {
  x <- model_ab1(8)
  expect_error(print(x, digits = "a"), "'digits' must be a positive integer")
  expect_error(plot(x, contexts = list()), "'contexts' must be words")
  expect_error(simulate(x, seed = NA), "'seed' must be NULL or a single number")
  expect_error(failure_rate(x, 0, 4, "a", type = "XX"), "\"BMP\" or \"RG\"")
  expect_error(dmm(c("a", "b"), "unif", list(diag(2), diag(2)), 1e9, 1, 10), "'order' is too large")
  expect_error(fit_dmm("a", 1, 1, c("a", "b")), "longer than the order")
  expect_error(fit_dmm(rep(c("a", "b"), 10), 1, 1e9, c("a", "b")), "'degree' must be smaller")
  expect_error(fit_dmm(c("a", "a", "a", "b"), 1, 1, c("a", "b")), "singular for the context 'b'")
  expect_error(fit_dmm(rep("a", 10), 1, 1, NA), "'states' must be a character vector")
})

test_that("nsim given by name is never taken for the former positional output_file", {
  x <- model_ab1(8)
  expect_error(simulate(x, nsim = "out.txt"), "'nsim' must be a positive integer")
  expect_false(file.exists("out.txt"))
})

test_that("positions and model_length of fit_dmm() are checked", {
  s <- list(rep(c("a", "b", "b"), 20), rep(c("a", "b"), 15))
  expect_error(fit_dmm(s, 1, 1, c("a", "b"), positions = "x"), "\"absolute\" or \"relative\"")
  expect_error(fit_dmm(s, 1, 1, c("a", "b"), positions = NA), "\"absolute\" or \"relative\"")
  expect_error(fit_dmm(s, 1, 1, c("a", "b"), model_length = Inf), "'model_length' must be a positive integer")
  expect_error(fit_dmm(s, 1, 1, c("a", "b"), model_length = 10), "at least the length of each sequence")
  expect_error(fit_dmm(s, 1, 1, c("a", "b"), model_length = 100, positions = "relative"), "not both")
})

test_that("choices are checked", {
  x <- model_ab1(8)
  s <- rep(c("a", "b", "b"), 20)
  expect_error(fit_dmm(s, 1, 1, c("a", "b"), init_estim = "x"), "'init_estim' must be one of")
  expect_error(fit_dmm(s, 1, 1, c("a", "b"), fit_method = 1), "'fit_method' must be one of")
  expect_error(plot(x, what = NA), "'what' must be one of")
})

test_that("simulate() refuses the arguments of fit_dmm() instead of ignoring them", {
  states <- c("a", "b")
  P <- matrix(c(.9, .1, .2, .8), 2, byrow = TRUE)
  x <- dmm(states, c(.5, .5), list(P, P[2:1, ]), order = 1, length = 100)
  expect_error(simulate(x, model_length = 10), "unused argument: model_length")
  expect_length(simulate(x, sequence_size = 10), 10)
})
