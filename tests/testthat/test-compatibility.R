## Use with the other packages: generic functions, coef() and nobs()

test_that("the reliability measures are generic functions with the same results as before", {
  M <- matrix(c(.8, .1, .1, .2, .7, .1, .2, .2, .6), 3, byrow = TRUE)
  x <- dmm(c("a", "b", "c"), c(1, 0, 0), list(M, M), order = 1, length = 50)
  R <- reliability(x, k1 = 0, k2 = 5, upstates = c("a", "b"))$values
  expect_equal(unname(R[, "reliability"]), 0.9^(0:5))
  expect_equal(reliability(x, 0, 5, c("a", "b"))$values, R)
  expect_identical(failureRate(x, k2 = 5, upstates = c("a", "b")),
                   failure_rate(x, k2 = 5, upstates = c("a", "b")))
  expect_error(reliability(x, k2 = 5, upstates = "a", other = 1), "unused argument")
  expect_error(transition_matrix(x, 5, other = 1), "unused argument")
})

test_that("the methods are found by the generic functions of smmR", {
  skip_if_not_installed("smmR")
  M <- matrix(c(.8, .1, .1, .2, .7, .1, .2, .2, .6), 3, byrow = TRUE)
  x <- dmm(c("a", "b", "c"), c(1, 0, 0), list(M, M), order = 1, length = 50)
  up <- c("a", "b")
  for (f in c("reliability", "availability", "maintainability", "failureRate")) {
    generic <- getExportedValue("smmR", f)
    expect_identical(generic(x, 0, 5, up), get(f)(x, 0, 5, up))
  }
})

test_that("coef() and nobs()", {
  data(lambda, package = "drimmR", envir = environment())
  s <- lambda[1:3000]
  E <- c("a", "c", "g", "t")
  x <- fit_dmm(list(s[1:1000], s[1001:3000]), 1, 2, E)
  expect_length(coef(x), 48)
  expect_equal(coef(x)[["Pi1(c,g)"]], x$matrices$Pi1["c", "g"])
  expect_equal(nobs(x), 3000)
  expect_equal(nobs(x), attr(logLik(x, list(s[1:1000], s[1001:3000])), "nobs"))
  x0 <- suppressWarnings(fit_dmm(s, 0, 1, E))
  expect_equal(coef(x0)[["Pi1(g)"]], x0$matrices$Pi1[[3]])
  M <- matrix(c(.8, .2, .3, .7), 2, byrow = TRUE)
  expect_error(nobs(dmm(c("a", "b"), "unif", list(M, M), 1, length = 9)), "no observations")
})
