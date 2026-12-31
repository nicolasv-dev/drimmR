# TRUE for a single non-negative finite integer value
.is_count <- function(num) {
  is.numeric(num) && length(num) == 1L && is.finite(num) && num >= 0 && num == round(num)
}

# Checks of the arguments, with error messages that name the argument and the
# allowed values (call. = FALSE: the message is about the user's argument, not
# about the internal call)
.check_dmm <- function(x, name = "x") {
  if (!inherits(x, "dmm")) stop("'", name, "' must be an object of class 'dmm'", call. = FALSE)
}

.check_flag <- function(value, name) {
  if (!(is.logical(value) && length(value) == 1L && !is.na(value)))
    stop("'", name, "' must be TRUE or FALSE", call. = FALSE)
}

# Former names of arguments, received in '...': their values are assigned to the new
# arguments in the calling function. 'map' gives the new name of each former one;
# 'ncpu' (all the computations are sequential) is ignored. Anything else is an error.
.former_args <- function(map, ...) {
  dots <- list(...)
  if (length(dots) == 0L) return(invisible())
  env <- parent.frame()
  nms <- names(dots)
  if (is.null(nms)) nms <- rep("", length(dots))
  bad <- !(nms %in% c("ncpu", names(map)))
  if (any(bad))
    stop("unused argument", if (sum(bad) > 1L) "s", ": ",
         paste(ifelse(nzchar(nms[bad]), nms[bad], "(without name)"), collapse = ", "), call. = FALSE)
  if ("ncpu" %in% nms)
    warning("'ncpu' is deprecated and ignored: the computations are sequential", call. = FALSE)
  for (old in setdiff(nms, "ncpu")) {
    new <- map[[old]]
    if (!eval(call("missing", as.name(new)), env))
      stop("give '", new, "' only ('", old, "' is its former name)", call. = FALSE)
    assign(new, dots[[old]], envir = env)
  }
  invisible()
}

# choice among character values; the default vector of all the choices gives the first
.check_choice <- function(value, choices, name) {
  if (is.null(value) || identical(value, choices)) return(choices[1])
  if (!(is.character(value) && length(value) == 1L && value %in% choices))
    stop("'", name, "' must be one of ", paste0("\"", choices, "\"", collapse = ", "), call. = FALSE)
  value
}

# number of significant digits for printing
.check_digits <- function(digits) {
  if (!(.is_count(digits) && digits >= 1))
    stop("'digits' must be a positive integer", call. = FALSE)
}

# state space: at least two distinct states
.check_states <- function(states) {
  if (!is.character(states) || is.matrix(states) || length(states) < 2L || anyNA(states) ||
      anyDuplicated(states) > 0L || !all(nzchar(states)))
    stop("'states' must be a character vector of s >= 2 unique non-empty states", call. = FALSE)
}

# the words of length k are named by pasting their states: with states of several
# characters, two different words could have the same name (states "a" and "aa", k = 2)
.check_word_names <- function(order, states) {
  if (order > 1L && any(nchar(states) != 1L) && anyDuplicated(.get_mers(order, states)) > 0L)
    stop("two different words of length ", order, " made of these states have the same name ",
         "(the states are pasted, as in \"a\" + \"aa\" = \"aa\" + \"a\"): rename the states",
         call. = FALSE)
}

# order: the model has s^order contexts, which must remain reasonable
.check_order <- function(order, s) {
  if (!.is_count(order)) stop("'order' must be a non-negative integer", call. = FALSE)
  if (order * log(s) > log(1e6))
    stop("'order' is too large: the model would have s^order = ", format(s^order, digits = 3),
         " contexts (at most 1e6)", call. = FALSE)
}

# a single position between lo and hi (by default 0 and n)
.check_pos <- function(pos, x, name = "pos", lo = 0L, hi = x$length) {
  if (is.null(pos)) stop("'", name, "' must be given", call. = FALSE)
  if (!.is_count(pos) || pos < lo || pos > hi)
    stop("'", name, "' must be an integer between ", lo, " and ",
         if (hi == x$length) "n = " else "", hi, ", not ", .show(pos), call. = FALSE)
}

# a frame c(start, end) of positions between lo and hi
.check_frame_pos <- function(pos, x, lo = 0L, hi = x$length, strict = FALSE, name = "pos") {
  ok <- is.numeric(pos) && length(pos) == 2L && all(is.finite(pos)) && all(pos == round(pos))
  if (!ok) stop("'", name, "' must be a vector c(start, end) of two integers, not ", .show(pos),
                call. = FALSE)
  if (pos[1] < lo || pos[2] > hi)
    stop("The positions of '", name, "' must be between ", lo, " and ", hi, ", not ", .show(pos),
         call. = FALSE)
  if (if (strict) pos[1] >= pos[2] else pos[1] > pos[2])
    stop("'", name, "': start must be ", if (strict) "smaller than" else "at most", " end, not ",
         .show(pos), call. = FALSE)
}

# short printable form of a value for the error messages
.show <- function(v) {
  if (is.null(v)) return("NULL")
  txt <- if (is.character(v)) paste0("\"", v, "\"") else format(v, trim = TRUE)
  if (length(v) == 1L) txt else paste0("c(", paste(utils::head(txt, 5), collapse = ", "),
                                        if (length(v) > 5) ", ..." else "", ")")
}

# words: character vector of words made of states of the model; returns the list of
# their states
.check_words <- function(words, x, name = "word") {
  if (!is.character(words) || length(words) == 0L || anyNA(words) || any(!nzchar(words)))
    stop("'", name, "' must be a non-empty character string (or vector) of states", call. = FALSE)
  parses <- lapply(words, .split_word, states = x$states)
  bad <- lengths(parses) == 0L
  if (any(bad))
    stop("'", name, "' contains letters that are not states of the model (",
         paste(x$states, collapse = ", "), "): ", .show(words[bad]), call. = FALSE)
  several <- lengths(parses) > 1L
  if (any(several))
    stop("'", name, "' can be read in several ways as a sequence of states (",
         paste(x$states, collapse = ", "), "): ", .show(words[several]), call. = FALSE)
  lapply(parses, `[[`, 1L)
}

# Decompositions of a word into states: a list with no element (not a word), one element
# (the vector of its states), or two elements when the word is ambiguous
.split_word <- function(word, states) {
  if (all(nchar(states) == 1L)) {
    l <- strsplit(word, "", fixed = TRUE)[[1L]]
    return(if (all(l %in% states)) list(l) else list())
  }
  n <- nchar(word)
  # ways[[i + 1]]: decompositions (at most two) of the i first characters
  ways <- c(list(list(character(0))), rep(list(list()), n))
  for (i in seq_len(n)) {
    for (e in states[nchar(states) <= i]) {
      m <- nchar(e)
      if (length(ways[[i - m + 1L]]) > 0L && substr(word, i - m + 1L, i) == e)
        ways[[i + 1L]] <- c(ways[[i + 1L]], lapply(ways[[i - m + 1L]], c, e))
    }
    ways[[i + 1L]] <- utils::head(ways[[i + 1L]], 2L)
  }
  ways[[n + 1L]]
}

# Indices of the words of length k starting at each position of a sequence, given by the
# indices 1, ..., s of its states: 1, ..., s^k in the order of .get_mers() (the rows of the
# matrices); NA for the k - 1 last positions
.word_index <- function(seq, s, k) {
  L <- length(seq)
  code <- seq - 1
  for (j in seq_len(k - 1L)) code <- code * s + seq[seq_len(L) + j] - 1
  code + 1
}

# Check the parameter 'sequences' and return a list of character vectors
.check_sequences <- function(sequences) {
  if (is.matrix(sequences) || is.array(sequences))
    stop("The parameter 'sequences' should be a list of character vector(s), not a matrix or an array")
  if (is.character(sequences)) sequences <- list(sequences)
  if (!is.list(sequences) || length(sequences) == 0L ||
      !all(vapply(sequences, is.character, logical(1))))
    stop("The parameter 'sequences' should be a character vector or a list of character vectors")
  sequences
}

# Index of the last state of each word of length k (words in the order of the
# rows of the transition matrices, states sorted)
.last_state_index <- function(s, k) {
  ((seq_len(s^k) - 1L) %% s) + 1L
}

# States (indices) of the words of length k: matrix s^k x k, words in the order of the rows
.word_digits <- function(s, k) {
  matrix(vapply(seq_len(k), function(j) as.integer(((seq_len(s^k) - 1L) %/% s^(k - j)) %% s) + 1L,
                integer(s^k)), ncol = k)
}

# Transition matrix on the words of length k (order 1 matrix) at position pos
.word_transition_matrix <- function(x, pos) {
  P <- transition_matrix(x, pos)
  if (x$order > 1L) P <- .overlap_states(P)
  P
}

# Function testing square matrices Author : Geoffray Brelurut
.is_square <- function(matrix) {
  if ( !is.matrix( matrix ) )
    stop( "argument matrix is not a matrix" )
  return(ncol(matrix) == nrow(matrix))
}


# Function defining coefficients of the polynome
.Polynomials_coeff <- function(degree) {
  pos <- seq(0, degree) / degree
  pos <- sapply(pos, function(pos, degree) {
    pow <- c()
    for (i in seq(0, degree)) {
      pow <- c(pow, pos^i)
    }
    return(pow)
  }, degree = degree)
  res <- solve(pos)
  colnames(res) <- paste0("t^", seq(0, degree))
  rownames(res) <- paste0("A_", seq(0, degree))
  return(res)
}




#  Author : Geoffray Brelurut,
# Function returning a vector of all possible kmers from an states
#
.get_mers <- function(size, states) {
  if (size == 1)
    return(states) else return(c(sapply(states, paste0, .get_mers(size - 1, states))))
}


#  Author : Alexandre Seiller
# Function correcting negative probabilities in transition matrix








# Function giving powers of positions. Return A matrix of size [degree+1:1] : Anthomy Gilles
#
.powers_pos<-function(pos,degree) {
  l<-rep(pos,each=degree+1)
  p<-0:degree
  m<-matrix(l,nrow = degree+1)^p
  return(m)
}



## Functions for point estimate
## ---------------------------------------------------------------------

# Get position of a state (end) Author : Geoffray Brelurut
# (words given by their indices, see .word_index())
.get_pos <- function(word, sequence, size) {
  pos <- which(sequence == word)
  pos <- pos + size - 1
  return(pos)
}

# Get result matrix for point estimate
# Author :  Brelurut Geoffray, Alexandre Seiller
.result_matrix <- function(pos, degree, coef, model.length){
  # apply to each element of the list
  R <- sapply(pos, function(p, degree, coef, model.length) {
    if (length(p) == 0) return(rep(0, degree + 1))
    # Get Polynomials for every positions
    # p is the R index of the last letter of the word, i.e. t + 1 for X_t:
    # position of X_t normalized as t / n, as in transition_matrix()
    p <- (p - 1) / model.length
    Polynomials <- coef %*% .powers_pos(p, degree)
    # Return sums
    return(rowSums(Polynomials))
  }, degree = degree, coef = coef, model.length = model.length)

  return(R)
}

# Get coefficient matrix for point estimate
# Author :  Brelurut Geoffray, Alexandre Seiller
.coef_matrix<-function(pos, degree, coef, model.length) {

  # Get all order mers
  pos <- (unlist(pos) - 1) / model.length
  # If some are found
  if(length(pos) != 0) {
    M <- coef %*% .powers_pos(pos, degree)
    M <- M %*% t(M)
    # Else all coeffs are 0
  } else {
    M <-matrix(rep(0, (degree+1)^2), nrow=degree+1)
  }

  return(M)
}


# Iternal function adding zeros to non square matrix Author : Geoffray Brelurut
.add_zeros <- function(vector, alphaSize, n, index) {
  # Get line modulo
  modulo <- index%%n
  # Set modulo to |A|^order-1 if equal to 0
  if(modulo == 0) modulo <- n
  # Add zeros to vector
  return(c(rep(0, alphaSize*(modulo - 1)), vector, rep(0, alphaSize*(n - modulo))))
}



# Function changing states to get order 1 square matrix Author : Geoffray Brelurut
.overlap_states <- function(mat) {
  # Get rownames
  rwnms <- rownames(mat)
  # Get states size |A|
  alphaSize <- ncol(mat)
  # Get |A|^order-1
  n <- nrow(mat)/alphaSize

  # Change states in matrix
  res <- sapply(1:nrow(mat), function(i, n, alphaSize, mat){
    .add_zeros(vector = mat[i,], n = n, alphaSize = alphaSize, index = i)
  }, n = n, alphaSize = alphaSize, mat = mat)

  # Set dim names
  rownames(res) <- rwnms
  colnames(res) <- rwnms
  # Return matrix
  return(t(res))
}



# Support Matrices getter (x = "Dmm" object)
.get_support_matrices <- function(x, pos = NULL) {
  if (is.null(pos)) {
    return(x$matrices)
  }
  if (pos > 0 & pos <= x$degree + 1) {
    return(x$matrices[[pos]])
  }
}

# Negative least squares probabilities of the support point matrices set to 0 and rows
# normalized, with a warning
.correct_support <- function(matrices) {
  neg <- unlist(lapply(matrices, function(m) m[m < -sqrt(.Machine$double.eps)]))
  if (length(neg) > 0) {
    warning(sprintf(paste0("%d negative estimated probabilit%s (minimum %.4g) set to 0; ",
                           "the rows of the transition matrices were normalized"),
                    length(neg), if (length(neg) > 1) "ies" else "y", min(neg)),
            call. = FALSE)
  }
  lapply(matrices, function(m) {
    v <- pmax(m, 0)
    v / if (is.matrix(v)) rowSums(v) else sum(v)
  })
}



## .productProb: used to compute the initial distribution when init_estim == "prod"

.productProb <- function(length = 2, prob) {
  if (length == 1) {
    return(prob)
  } else {
    return(kronecker(prob, .productProb(length - 1, prob)))
  }
}





## Vectorized transition matrices
## ---------------------------------------------------------------------

# Transition matrices at the given positions, as an array
# [position, context (word of length k), state]: Pi_{t/n} = sum_i A_i(t/n) Pi_{i/d},
# negative values set to 0, then each row normalized (as transition_matrix).
.transition_array <- function(x, positions) {
  s <- length(x$states)
  nbl <- s^x$order
  S <- t(vapply(seq_len(x$degree + 1L), function(i) as.vector(.get_support_matrices(x, i)),
                numeric(nbl * s)))
  coefs <- .Polynomials_coeff(x$degree) %*% .powers_pos(positions / x$length, x$degree)
  P <- pmax(crossprod(coefs, S), 0)
  P <- array(P, c(length(positions), nbl, s))
  P / as.vector(rowSums(P, dims = 2L))
}

# Apply f(P, position) to the transition matrices of the positions, computed by
# blocks (to bound the memory used by the array)
.for_positions <- function(x, positions, f) {
  size <- length(x$states)^(x$order + 1)
  block <- max(1L, floor(2e6 / size))
  for (b in split(seq_along(positions), ceiling(seq_along(positions) / block))) {
    A <- .transition_array(x, positions[b])
    for (j in seq_along(b)) f(A[j, , ], positions[b[j]])
  }
  invisible(NULL)
}

# Index (in the words of length k) of the word obtained by shifting the word r
# and adding the state c: used to build the order 1 matrix on the words
.shift_index <- function(s, k) {
  nbl <- s^k
  r <- rep(seq_len(nbl) - 1L, times = s)
  c <- rep(seq_len(s) - 1L, each = nbl)
  (r * s + c) %% nbl + 1L
}

# One step of the law v of the words of length k with the transition matrix P
# (rows: words of length k, columns: states)
.word_step <- function(v, P, shift) {
  s <- ncol(P)
  m <- length(v) / s
  # word r = (first state a, suffix u) -> word (u, c): sum over a of v[r] P[r, c]
  contrib <- array(v * P, c(m, s, s))
  out <- contrib[, 1, ]
  for (a in seq_len(s)[-1]) out <- out + contrib[, a, ]
  as.vector(t(matrix(out, m, s)))
}

# Law of the last state of the words of length k from the law v of the words
.last_state_law <- function(v, s) {
  rowSums(matrix(v, nrow = s))
}

# Order 1 transition matrix on the words of length k built from P (rows: words
# of length k, columns: states), with the words as row and column names
.word_matrix <- function(P, shift, rows) {
  nbl <- length(rows)
  Q <- matrix(0, nbl, nbl, dimnames = list(rows, rows))
  Q[cbind(rep(seq_len(nbl), times = ncol(P)), shift)] <- as.vector(P)
  Q
}

# Solution of the linear system of the stationary law (last equation: sum equal to 1)
.solve_stationary <- function(M) {
  nbl <- nrow(M)
  tryCatch(solve(M, c(rep(0, nbl - 1), 1)), error = function(e)
    stop("the stationary law is not unique (or cannot be computed): the transition matrix ",
         "has several closed classes of states", call. = FALSE))
}

# Stationary law of the words of length k for the transition matrix P
.stationary_words <- function(P, shift, nbl) {
  Q <- .word_matrix(P, shift, seq_len(nbl))
  M <- t(Q) - diag(nbl)
  M[nbl, ] <- 1
  .solve_stationary(M)
}

# Stationary laws at the given positions: of the words of length k
# (words = TRUE) or of the states (marginal of the last state of the word)
.stationary_laws <- function(x, positions, words = FALSE) {
  s <- length(x$states)
  k <- x$order
  nbl <- s^k
  shift <- .shift_index(s, k)
  last <- .last_state_index(s, k)
  res <- matrix(NA_real_, length(positions), if (words) nbl else s)
  j <- 0L
  .for_positions(x, positions, function(P, p) {
    j <<- j + 1L
    v <- .stationary_words(matrix(P, nbl), shift, nbl)
    res[j, ] <<- if (words) v else as.vector(rowsum(v, last, reorder = TRUE))
  })
  res
}

# Exact laws of the words of length k (contexts) (X_{T-k+1}, ..., X_T) at the
# positions T (k - 1 <= T <= n): the law x$init of X_0 ... X_{k-1} is propagated
# with the transition matrices Pi_{t/n}, t = k .. max(T). Rows: positions T,
# columns: words of length k (in the order of the rows of the matrices), or, with
# words = FALSE, states (marginal of the last state of the word).
.context_laws <- function(x, Tpos, words = TRUE) {
  s <- length(x$states)
  k <- x$order
  nbl <- s^k
  Tpos <- sort(unique(Tpos))
  store <- if (words || k == 1L) identity else function(v) .last_state_law(v, s)
  res <- matrix(NA_real_, length(Tpos), if (words) nbl else s)
  v <- as.vector(x$init)
  j <- 0L   # last position of Tpos stored
  if (Tpos[1] == k - 1L) {
    res[1, ] <- store(v)
    j <- 1L
  }
  if (max(Tpos) >= k) {
    shift <- .shift_index(s, k)
    .for_positions(x, k:max(Tpos), function(P, p) {
      v <<- if (k == 1L) as.vector(v %*% P) else .word_step(v, matrix(P, nbl), shift)
      if (p == Tpos[j + 1L]) {
        j <<- j + 1L
        res[j, ] <<- store(v)
      }
    })
  }
  list(T = Tpos, law = res)
}

# Exact probabilities of the words words[i] at the positions positions[i]:
# P(X_p ... X_{p+m-1} = w), the law of the context being propagated from the
# initial law x$init (since drimmR 1.2.1; 1.2.0 used the stationary law of
# Pi_{p/n} for the k first states of the word, an approximation)
# words: list of the states of each word
.word_probs_pairs <- function(x, words, positions) {
  k <- x$order
  states <- x$states
  s <- length(states)
  lett <- lapply(words, match, table = states)
  L <- lengths(lett)
  if (any(positions < 0)) stop("The positions must be non-negative", call. = FALSE)
  if (any(positions + pmax(L - 1L, 0L) > x$length))
    stop("A word starting at position p must end at most at position n = ", x$length,
         " (p + length of the word - 1 <= n)", call. = FALSE)
  prob <- numeric(length(words))
  if (k > 0L) {
    # states (indices) of the words of length k, one row for each word
    digits <- .word_digits(s, k)
    row_of <- function(l) sum((l - 1) * s^((k - 1L):0)) + 1
    long <- L >= k
    # position of the context window: ending at the k-th letter of the word (long
    # words), at its last letter, or X_0 ... X_{k-1} for a short word inside it
    Tw <- ifelse(long, positions + k - 1L, pmax(positions + L - 1L, k - 1L))
    cl <- .context_laws(x, Tw)
    ti <- match(Tw, cl$T)
  }
  # blocks of pairs, to bound the memory used by the arrays
  for (b in split(seq_along(words), ceiling(seq_along(words) / 5000))) {
    pb <- positions[b]
    Lb <- L[b]
    lb <- lett[b]
    need <- sort(unique(unlist(lapply(seq_along(b), function(i) pb[i] + seq_len(max(Lb[i], 1L)) - 1L))))
    A <- .transition_array(x, need)
    at <- function(p) match(p, need)
    letter_at <- function(sel, j) vapply(lb[sel], `[`, 1L, j)
    if (k == 0L) {
      pr <- rep(1, length(b))
      for (j in seq_len(max(Lb))) {
        sel <- Lb >= j
        pr[sel] <- pr[sel] * A[cbind(at(pb[sel] + j - 1L), 1L, letter_at(sel, j))]
      }
    } else {
      pr <- numeric(length(b))
      lg <- long[b]
      tb <- ti[b]
      pr[lg] <- cl$law[cbind(tb[lg], vapply(lb[lg], function(l) row_of(l[seq_len(k)]), 1))]
      for (i in which(!lg)) {
        # offset of the word in the window: it ends the window, or it is inside
        # X_0 ... X_{k-1}, at the offset pb[i]
        from <- if (pb[i] + Lb[i] - 1L >= k - 1L) k - Lb[i] else pb[i]
        sel <- colSums(t(digits[, from + seq_len(Lb[i]), drop = FALSE]) == lb[[i]]) == Lb[i]
        pr[i] <- sum(cl$law[tb[i], sel])
      }
      if (max(Lb) > k) for (j in (k + 1):max(Lb)) {
        sel <- Lb >= j
        ctx <- vapply(lb[sel], function(l) row_of(l[(j - k):(j - 1)]), 1)
        pr[sel] <- pr[sel] * A[cbind(at(pb[sel] + j - 1L), ctx, letter_at(sel, j))]
      }
    }
    prob[b] <- pr
  }
  prob
}

# Number of free parameters of a drifting Markov model (without the initial law)
.nb_param <- function(x) {
  (x$degree + 1) * length(x$states)^x$order * (length(x$states) - 1)
}
