# transition matrix, states (in the order of the matrix) and simulated sequence
P3 <- matrix(c(.8, .1, .1, .2, .7, .1, .3, .3, .4), 3, byrow = TRUE)
chain3 <- function(states, n, seed = 1) {
  set.seed(seed)
  s <- integer(n)
  s[1] <- 1L
  for (i in 2:n) s[i] <- sample.int(3L, 1L, prob = P3[s[i - 1L], ])
  states[s]
}
# the same model with the states x, y, z renamed
rename <- function(m, from, to) {
  for (i in seq_along(from)) m <- gsub(from[i], paste0("<", i, ">"), m, fixed = TRUE)
  for (i in seq_along(to)) m <- gsub(paste0("<", i, ">"), to[i], m, fixed = TRUE)
  m
}
expect_same_fit <- function(states, order) {
  xyz <- c("x", "y", "z")
  y <- chain3(xyz, 3000)
  ref <- fit_dmm(y, order, 1, xyz)
  z <- states[match(y, xyz)]
  f <- fit_dmm(z, order, 1, states)
  for (i in seq_along(ref$matrices)) {
    m <- ref$matrices[[i]]
    dimnames(m) <- lapply(dimnames(m), rename, from = xyz, to = states)
    expect_equal(f$matrices[[i]][rownames(m), colnames(m)], m)
  }
  expect_equal(as.numeric(logLik(f, z)), as.numeric(logLik(ref, y)))
  expect_equal(reliability(f, k2 = 5, upstates = states[1:2])$values,
               reliability(ref, k2 = 5, upstates = c("x", "y"))$values)
  w <- c(1, 1, 3, 2)
  for (l in 1:4) for (p in c(0, 1, 7))
    expect_equal(unname(word_probability(paste(states[w[1:l]], collapse = ""), p, f)),
                 unname(word_probability(paste(xyz[w[1:l]], collapse = ""), p, ref)))
  expect_equal(length_word_probabilities(3, z, c(1, 9), f)$values$probability,
               length_word_probabilities(3, y, c(1, 9), ref)$values$probability)
}

test_that("the estimates do not depend on the locale nor on the names of the states", {
  old <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", old))
  for (loc in c("C", "fr_FR.UTF-8", "en_US.UTF-8", "C.UTF-8")) {
    if (!nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", loc)))) next
    for (k in 1:2) {
      expect_same_fit(c("a", "A", "b"), k)
      expect_same_fit(c("b", "a", "B"), k)
      expect_same_fit(c("up", "down", "repair"), k)
      expect_same_fit(c("1", "10", "2"), k)
    }
  }
})

test_that("states of several characters: names, ambiguous words, FASTA", {
  m <- dmm(c("up", "down"), "unif", list(matrix(c(.9, .1, .5, .5), 2, byrow = TRUE),
                                         matrix(c(.6, .4, .5, .5), 2, byrow = TRUE)), 1, 1, 100)
  expect_equal(rownames(transition_matrix(m, 1)), c("down", "up"))
  expect_equal(transition_matrix(m, 0)["up", "down"], .1)
  expect_error(word_probability("upx", 1, m), "not states")
  expect_true(all(simulate(m, sequence_size = 20) %in% c("up", "down")))
  expect_error(simulate(m, output_file = tempfile()), "FASTA")
  y <- rep(c("a", "aa", "a", "a", "aa", "aa"), 50)
  expect_error(fit_dmm(y, 2, 1, c("a", "aa")), "rename the states")
  f <- fit_dmm(y, 1, 1, c("a", "aa"))
  expect_error(word_probability("aaa", 1, f), "several ways")
  expect_error(fit_dmm(c("a", "", "a"), 1, 1, c("a", "")), "non-empty")
})

test_that("failure_rate() is correct when the reliability underflows", {
  # homogeneous chain with two up states: the ratio converges to the largest eigenvalue
  A <- matrix(c(.3, .2, .5, .1, .3, .6, .4, .4, .2), 3, byrow = TRUE)
  m <- dmm(c("a", "b", "d"), "unif", list(A, A), 1, 1, 3000)
  ev <- max(Re(eigen(A[1:2, 1:2])$values))
  f <- failure_rate(m, k2 = 3000, upstates = c("a", "b"))$values
  expect_equal(reliability(m, k2 = 3000, upstates = c("a", "b"))$values[3001, 2], c(reliability = 0))
  expect_equal(unname(f[c(1000, 2000, 3001), 2]), rep(1 - ev, 3))
  g <- failure_rate(m, k2 = 3000, upstates = c("a", "b"), type = "RG")$values
  expect_equal(unname(g[3001, 2]), -log(ev))
  # definition from the reliability for small times
  R <- reliability(m, k2 = 30, upstates = c("a", "b"))$values[, 2]
  expect_equal(unname(f[1:31, 2]), unname(1 - R / c(1, R[-31])))
})

test_that("init_estim = \"freq\" counts the words in each sequence", {
  set.seed(2)
  s <- lapply(1:400, function(i) c("a", sample(c("a", "b"), 4, TRUE)))
  w <- table(unlist(lapply(s, function(z) paste0(z[-5], z[-1]))))
  expect_equal(fit_dmm(s, 2, 1, c("a", "b"), init_estim = "freq")$init, c(w / sum(w)))
  w1 <- table(vapply(s, function(z) paste0(z[1], z[2]), ""))
  expect_equal(fit_dmm(s, 2, 1, c("a", "b"), init_estim = "mle")$init[c("aa", "ab")], c(w1 / 400))
  expect_error(fit_dmm(s, 1, 1, c("a", "b"), init_estim = c(x = .5, b = .5)), "names of 'init_estim'")
  expect_equal(fit_dmm(s, 1, 1, c("a", "b"), init_estim = c(b = .2, a = .8))$init, c(a = .8, b = .2))
})

test_that("plot() accepts the graphical parameters", {
  pdf(NULL)
  on.exit(dev.off())
  m <- fit_dmm(chain3(c("a", "b", "c"), 3000), 1, 1, c("a", "b", "c"))
  for (w in c("transition", "stationary")) {
    expect_silent(plot(m, what = w, main = "x", ylim = c(0, 1), xlab = "t", ylab = "p",
                       col = c("red", "blue", "black"), lty = 1:3, lwd = 2, col.axis = "grey"))
    expect_silent(plot(m, what = w))
  }
})

test_that("stationary laws that are not unique, seed and flags", {
  I <- diag(3)
  m <- dmm(c("a", "b", "c"), "unif", list(I, matrix(1 / 3, 3, 3)), 1, 1, 10)
  expect_error(stationary_law(m, 0), "not unique")
  s <- summary(m)
  expect_true(all(is.na(s$stationary[1, ])))
  expect_equal(unname(s$stationary[3, ]), rep(1 / 3, 3))
  expect_output(print(s), "not unique")
  set.seed(5); a <- runif(1)
  set.seed(5); x1 <- simulate(m, seed = 1); b <- runif(1)
  expect_equal(a, b)
  expect_equal(x1, simulate(m, seed = 1))
  expect_error(reliability(m, k2 = 2, upstates = "a", plot = "a"), "'plot'")
  expect_error(AIC(m, x1, k = NA), "'k'")
})
