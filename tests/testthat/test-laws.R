test_that("loglik is the log-probability of the sequence", {
  for (x in list(model_ab1(), model_ab2())) {
    m <- 5
    ap <- all_paths(x, m)
    ll <- vapply(seq_len(nrow(ap$paths)), function(i) as.numeric(logLik(x, ap$paths[i, ])), numeric(1))
    expect_equal(exp(ll), unname(ap$prob))
    expect_equal(sum(exp(ll)), 1)
  }
})

test_that("aic and bic are computed from loglik", {
  x <- model_ab1()
  s <- c("a", "b", "b", "a", "a")
  ll <- as.numeric(logLik(x, s))
  nb <- 2 * 2 * 1
  expect_equal(AIC(x, s), -2 * ll + 2 * nb)
  expect_equal(BIC(x, s), -2 * ll + nb * log(5))
})

test_that("state_distribution and distributions give the law of X_t", {
  for (x in list(model_ab1(), model_ab2())) {
    m <- x$length
    ap <- all_paths(x, m)
    exact <- t(vapply(0:m, function(t) tapply(ap$prob, ap$paths[, t + 1], sum)[ab], numeric(2)))
    k <- x$order
    all <- state_distribution(x, all_pos = TRUE)
    expect_equal(unname(all), unname(exact[(k:m) + 1, ]))
    d <- distributions(x)$values
    expect_equal(d[, "position"], 1:m)
    expect_equal(unname(d[, ab]), unname(exact[(1:m) + 1, ]))
    expect_equal(unname(distributions(x, start = 0, end = 0)$values[, ab]), unname(exact[1, ]))
  }
  x <- model_ab1()
  expect_equal(as.vector(state_distribution(x, pos = 4)), unname(state_distribution(x, all_pos = TRUE)[4, ]))
})

test_that("reliability, availability, maintainability and failure rates", {
  U <- "a"
  for (x in list(model_ab1(), model_ab2())) {
    k <- x$order
    k2 <- 4
    ap <- all_paths(x, k2 + k - 1)
    up <- ap$paths == U
    exactR <- vapply(0:k2, function(t) sum(ap$prob[rowSums(!up[, 1:(t + k), drop = FALSE]) == 0]), numeric(1))
    exactA <- vapply(0:k2, function(t) sum(ap$prob[up[, t + k]]), numeric(1))
    exactM <- vapply(0:k2, function(t) 1 - sum(ap$prob[rowSums(up[, 1:(t + k), drop = FALSE]) == 0]), numeric(1))

    R <- reliability(x, k1 = 0, k2 = k2, upstates = U)$values
    expect_equal(R[, "positions"], 0:k2)
    expect_equal(R[, "reliability"], exactR)
    expect_equal(availability(x, k1 = 0, k2 = k2, upstates = U)$values[, "availability"], exactA)
    expect_equal(maintainability(x, k1 = 0, k2 = k2, upstates = U)$values[, "maintainability"], exactM)
    expect_equal(reliability(x, k1 = 2, k2 = k2, upstates = U)$values[, "reliability"], exactR[3:5])

    bmp <- failure_rate(x, k1 = 0, k2 = k2, upstates = U, type = "BMP")$values[, "BMP"]
    expect_equal(bmp, 1 - exactR / c(1, exactR[-(k2 + 1)]))
    rg <- failure_rate(x, k1 = 0, k2 = k2, upstates = U, type = "RG")$values[, "RG"]
    expect_equal(rg, -log(exactR / c(1, exactR[-(k2 + 1)])))
  }
})

test_that("word probabilities are exact", {
  # P(word at p), computed by enumerating all the sequences, for words longer and
  # shorter than the order; their sum over the positions is E(number of occurrences)
  for (x in list(model_ab1(length = 6), model_ab2(length = 6))) {
    m <- x$length
    ap <- all_paths(x, m)
    seqs <- apply(ap$paths, 1, paste, collapse = "")
    for (w in c("a", "ab", "aba", "bbab")) {
      h <- nchar(w)
      exact <- vapply(0:(m + 1 - h), function(p) sum(ap$prob[substr(seqs, p + 1, p + h) == w]), numeric(1))
      got <- words_probabilities(w, c(0, m + 1 - h), x)$values[, 2]
      if (m + 1 - h == 0) got <- unname(word_probability(w, 0, x))
      expect_equal(got, exact)
    }
  }
  x <- model_ab1(length = 10)
  expect_equal(unname(word_probability("ab", 3, x)),
               unname(state_distribution(x, pos = 3)[1, "a"] * transition_matrix(x, 4)["a", "b"]))
  s <- c("a", "b", "b", "a", "a", "b")
  res <- length_word_probabilities(2, s, c(1, 4), x)$values
  expect_type(res$position, "integer")
  expect_type(res$probability, "double")
  expect_equal(res$word, c("ab", "bb", "ba", "aa"))
  expect_equal(res$probability[1], unname(word_probability("ab", 0, x)))
})

test_that("loglik, aic and bic are deprecated but still give the same values", {
  x <- dmm(c("u", "d"), c(0.4, 0.6), list(matrix(c(0.7, 0.4, 0.3, 0.6), 2), matrix(c(0.5, 0.2, 0.5, 0.8), 2)),
           order = 1, length = 4)
  s <- c("u", "d", "d", "u", "d")
  expect_warning(l <- loglik(x, s), "deprecated")
  expect_equal(l[[1]], as.numeric(logLik(x, s)))
  expect_warning(a <- aic(x, s), "deprecated")
  expect_equal(a[[1]], AIC(x, s))
  expect_warning(b <- bic(x, s), "deprecated")
  expect_equal(b[[1]], BIC(x, sequences = s))
  expect_error(logLik(x), "sequences")
})
