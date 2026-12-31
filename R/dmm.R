

## Model fitting functions
## =====================================================================



#' Estimation of a Drifting Markov Model
#'
#' @description Estimates a drifting Markov model (DMM) of order \eqn{k} and degree \eqn{d} from
#'   one or several sequences: the \eqn{d + 1} transition matrices \eqn{\Pi_{i/d}},
#'   \eqn{i = 0, \ldots, d}, called points of support, and the initial law of the first \eqn{k} states.
#'
#' @details Let \eqn{E = \{1, \ldots, s\}}{E = {1, ..., s}} be a finite state space. A sequence
#'   \eqn{X_0, X_1, \ldots, X_n} with values in \eqn{E} is a linear drifting Markov chain of order 1
#'   and length \eqn{n} between the Markov transition matrices \eqn{\Pi_0} and \eqn{\Pi_1} if
#'   \deqn{P(X_t = v \mid X_{t-1} = u, X_{t-2}, \ldots) = \Pi_{t/n}(u, v), \quad t = 1, \ldots, n,}{P(X_t = v | X_{t-1} = u, X_{t-2}, ...) = Pi_{t/n}(u, v), t = 1, ..., n,}
#'   where \eqn{\Pi_{t/n} = (1 - t/n) \Pi_0 + (t/n) \Pi_1}. Polynomial drifting Markov chains of
#'   order \eqn{k} and degree \eqn{d} are defined in the same way from \eqn{d + 1} transition
#'   matrices of order \eqn{k}, with Lagrange polynomials of degree \eqn{d} instead of the linear
#'   weights (see \link[drimmR]{dmm}).
#'
#'   The points of support are estimated by least squares. A sequence \eqn{h} is
#'   \eqn{X_0, \ldots, X_{m_h}}, the beginning (or the whole, if \eqn{m_h = n_h}) of a drifting
#'   Markov chain of length \eqn{n_h}, and the transition into \eqn{X_t} has the position
#'   \eqn{t/n_h}. For one sequence, \eqn{m = n} (complete sequence, the default) or \eqn{m < n}
#'   (give \code{model_length = n}). For several independent sequences, four settings are
#'   considered:
#'   \describe{
#'   \item{(b1)}{\eqn{m_h = n_h = n} for all \eqn{h} (complete sequences of chains of the same
#'     length): the default.}
#'   \item{(b2)}{\eqn{n_h = n} for all \eqn{h} (incomplete sequences of chains of the same length):
#'     \code{positions = "absolute"}, the default of \code{fit_method = "sum"}, with
#'     \eqn{n = \max_h m_h}{n = max_h m_h}: the sequences are aligned on their first state, and a short sequence
#'     only informs the beginning of the drift; or \code{model_length = n} for a larger length.}
#'   \item{(b3)}{\eqn{m_h = n_h} for all \eqn{h} (complete sequences of chains of different
#'     lengths): \code{positions = "relative"}, the default of \code{fit_method = "mean"}: each
#'     sequence is normalized by its own length, so that the beginning and the end of all the
#'     sequences correspond to the same matrices.}
#'   \item{(b4)}{\eqn{m_h \le n_h} (incomplete sequences of chains of different, known lengths):
#'     \code{model_length = c(n_1, ..., n_H)}.}
#'   }
#'   In each setting, the sequences are combined either by summing the least squares criteria
#'   (\code{fit_method = "sum"}: one estimator computed from all the data) or by averaging the
#'   estimators of the sequences (\code{fit_method = "mean"}: each sequence must then be long
#'   enough to be fitted alone; the raw least squares solutions are averaged, then their negative
#'   values are corrected). For instance, \code{fit_method = "sum"} with
#'   \code{positions = "relative"} estimates the model of the setting (b3) from all the sequences
#'   at once, which also works for short sequences. The positions are real numbers of
#'   \eqn{[0, 1]} and need not coincide between sequences. The fitted model has the length
#'   \eqn{n = \max_h n_h}{n = max_h n_h} (positions of \code{transition_matrix()} and default length of
#'   \code{simulate()}).
#'
#'   The least squares estimator may give negative probabilities, mainly for high orders and
#'   degrees. They are set to 0 at the points of support and the rows are normalized; the
#'   transition matrices between the points of support are corrected in the same way when they
#'   are used.
#'
#'   The initial law is the law of the word \eqn{X_0 \ldots X_{k-1}} of the first \eqn{k} states.
#'   It is given by the user (numeric vector) or estimated by one of the following methods:
#'   \describe{
#'   \item{\code{"stationary"} (default)}{the stationary law, on the words of length \eqn{k}, of
#'     the transition matrix \eqn{\Pi_{(k-1)/n}} at the position of the last state of the word;
#'     it adds no parameter to the model.}
#'   \item{\code{"mle"}}{the maximum likelihood estimator \eqn{\hat\mu_i = N^{start}_i / L}{mu_i = N^start_i / L},
#'     where \eqn{N^{start}_i} is the number of sequences beginning with the word \eqn{i} and
#'     \eqn{L} the number of sequences (a Dirac mass for a single sequence); it is reliable when
#'     \eqn{L} is large.}
#'   \item{\code{"freq"}}{the relative frequencies \eqn{\hat\mu_i = N_i / N}{mu_i = N_i / N} of the words of
#'     length \eqn{k} in all the sequences.}
#'   \item{\code{"prod"}}{the product of the relative frequencies of the states of the word in all
#'     the sequences.}
#'   \item{\code{"unif"}}{the uniform law on the words of length \eqn{k}.}
#'   }
#'
#' @param sequences A character vector (one sequence) or a list of character vectors (several
#'   sequences).
#' @param order Order \eqn{k} of the Markov chain (non-negative integer).
#' @param degree Degree \eqn{d} of the polynomials (positive integer): \code{degree = 1} gives a
#'   linear drift.
#' @param states Character vector of the \eqn{s > 1} states. In the returned object, the states are
#'   sorted in alphabetical order, and the rows and columns of the transition matrices follow this
#'   order. The states may have several characters (\code{"up"}, \code{"down"}); the words of
#'   length \eqn{k > 1} are named by pasting their states.
#' @param init_estim Initial law: one of the methods \code{"stationary"} (default), \code{"mle"},
#'   \code{"freq"}, \code{"prod"} and \code{"unif"} described in Details, or a numeric vector of
#'   length \eqn{s^k} (named by the words of length \eqn{k}, or in the order of the words built from
#'   \code{states} as given).
#' @param fit_method Method for several sequences: \code{"sum"} (default) for the least squares
#'   estimator over all the sequences, \code{"mean"} for the mean of the estimators of the sequences.
#'   Both give the same result for a single sequence.
#' @author Geoffray Brelurut, Alexandre Seiller
#'
#' @param positions How the positions of the transitions are computed for several sequences:
#'   \code{"absolute"} (default for \code{fit_method = "sum"}) or \code{"relative"} (default for
#'   \code{fit_method = "mean"}); see Details. Ignored if \code{model_length} is given.
#' @param model_length Optional length(s) \eqn{n} of the drifting Markov model, the \eqn{n} of
#'   the positions \eqn{t/n}, when the sequences are only the beginning of longer chains: one integer \eqn{n}, common to all the sequences (at least the length of the
#'   longest one minus one), or one integer \eqn{n_h} for each sequence (at least its length minus
#'   one); see Details. Give either \code{positions} or \code{model_length}. It is not the number of
#'   states to simulate, which is the argument \code{sequence_size} of
#'   \code{\link[drimmR]{simulate.dmm}}.
#' @param ... Former names \code{init.estim} and \code{fit.method} of the arguments, still
#'   accepted. The former argument \code{ncpu} is ignored, with a warning.
#'
#' @return An object of class \code{dmm}, a list with the elements \code{states}, \code{order},
#'   \code{degree}, \code{length} (the length \eqn{n} of the model, the largest \eqn{n_h}),
#'   \code{matrices} (the points of support \code{Pi0}, \code{Pi1}, ...), \code{init} (the
#'   initial law), \code{positions} (\code{"absolute"}, \code{"relative"} or \code{"given"}),
#'   \code{model_lengths} (the lengths \eqn{n_h} of the chains of the sequences) and \code{nobs}
#'   (the number of states of the sequences).
#' @export
#' @import seqinr
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{dmm}, \link[drimmR]{logLik.dmm}, \link[drimmR]{simulate.dmm},
#'   \link[drimmR]{summary.dmm}
#' @examples
#' data(lambda, package = "drimmR")
#' states <- c("a", "c", "g", "t")
#' x <- fit_dmm(lambda, order = 1, degree = 1, states = states, init_estim = "freq")
#' x
#'
#' # several sequences of different lengths (see Details, settings (b1) to (b4))
#' x1 <- lambda[1:3001]       # X_0, ..., X_3000
#' x2 <- lambda[5001:7001]    # X_0, ..., X_2000
#' # (b2) beginnings of chains of the same length n = 3000 (absolute positions t / 3000)
#' m_abs <- fit_dmm(list(x1, x2), 1, 1, states, init_estim = "freq")
#' # (b3) complete chains of lengths 3000 and 2000 (relative positions t / n_h)
#' m_rel <- fit_dmm(list(x1, x2), 1, 1, states, init_estim = "freq", positions = "relative")
#' # same setting, mean of the estimators of the two sequences
#' m_mean <- fit_dmm(list(x1, x2), 1, 1, states, init_estim = "freq", fit_method = "mean")
#' # (b2) with a larger common length: beginnings of chains of length n = 5000
#' m_5000 <- fit_dmm(list(x1, x2), 1, 1, states, init_estim = "freq", model_length = 5000)
#' # (b4) beginnings of chains of known lengths 4000 and 2500
#' m_b4 <- fit_dmm(list(x1, x2), 1, 1, states, init_estim = "freq", model_length = c(4000, 2500))
#' m_b4$model_lengths
#' sapply(list(absolute = m_abs, relative = m_rel, mean = m_mean, n5000 = m_5000, b4 = m_b4),
#'        function(m) m$matrices$Pi1["a", "a"])
#' logLik(m_b4, list(x1, x2))
fit_dmm <- function(sequences, order, degree, states,  init_estim = c("stationary", "mle", "freq", "prod", "unif"), fit_method=c("sum", "mean"), positions = NULL, model_length = NULL, ...){

  .former_args(list(init.estim = "init_estim", fit.method = "fit_method"), ...)


  # ----------------------------------------------------------- Test input parameters

  if(is.null(fit_method)){
    # default fit method
    fit_method <- "sum"
  }
  fit_method <- .check_choice(fit_method, c("sum", "mean"), "fit_method")
  if (!is.null(model_length) && !is.null(positions))
    stop("Give either 'positions' or 'model_length', not both", call. = FALSE)
  if (is.null(positions)) positions <- if (fit_method == "mean") "relative" else "absolute"
  if (!(is.character(positions) && length(positions) == 1L && positions %in% c("absolute", "relative")))
    stop("'positions' must be \"absolute\" or \"relative\"", call. = FALSE)

  ############################
  # Test input sequences
  ############################

  sequences <- .check_sequences(sequences)

  ############################
  # Checking parameter states
  ############################

  .check_states(states)
  s <- length(states)

  # the rows and columns of the transition matrices follow the alphabetical
  # order of the states (the estimation below relies on it)
  user.states <- states
  states <- sort(states)

  if (!all(unlist(sequences) %in% states))
    stop("The sequences contain states that are not in 'states'")

  .check_order(order, s)
  .check_word_names(order, states)
  if (!.is_count(degree)) stop("'degree' must be a positive integer", call. = FALSE)
  if (max(lengths(sequences)) <= order)
    stop("The sequences must be longer than the order (at least order + 1 states)", call. = FALSE)
  if (degree >= max(lengths(sequences)) - 1L)
    stop("'degree' must be smaller than the length n of the longest sequence", call. = FALSE)


  # ----------------------------------------------------------- Set model


  ############################
  # Checking parameter degree
  ############################

  if (degree==0L)
    stop("DMM of degree 0 not allowed")


  #######
  # size
  #######

  # model length = length of the sequence - 1 since the model is of length n and starts at (X_0, ..., X_n)
  # lengths n_h of the drifting Markov chains of the sample paths: the transition into X_t of the
  # sample path h has the position t / n_h
  model_lengths <- .model_lengths(sequences, positions, model_length)
  if (!is.null(model_length)) positions <- if (length(model_length) == 1L) "absolute" else "given"
  model.length <- max(model_lengths)



  ## calculate model
  #matrices------------------------------------------------ Get Polynomials

  ##############
  # coefficients
  ##############

  pCoef <- .Polynomials_coeff(degree)

  # Initialize matrices
  matrices <- NULL

  # contexts (words of length order), in the order of the rows of the matrices
  rows <- if (order > 0L) .get_mers(order, states) else ""

  # indices of the states of the sequences, and of their words of length order + 1: the
  # words (r - 1) s + 1, ..., r s begin with the context r. No sorting of the words as
  # character strings here: their order would depend on the locale
  listI <- lapply(sequences, match, table = states)
  listS <- lapply(listI, .word_index, s = s, k = order + 1L)



  ## Solve by row == for each order mer
  # Get all order mers + 1 positions

  output <- unlist(lapply(seq_along(rows), function(r) {
    row.mers <- (r - 1) * s + seq_len(s)
    if(fit_method=="sum"){
      R <- 0
      M <- 0
      ## Sum the Result and Coefficient matrices of the sequences
      for (h in seq_along(listS)) {
        pos <- lapply(row.mers, .get_pos, sequence = listS[[h]], size = order + 1)
        # position t / n_h, n_h = length of the chain of the sample path h
        R <- R + .result_matrix(pos, degree, pCoef, model_lengths[h])
        M <- M + .coef_matrix(pos, degree, pCoef, model_lengths[h])
      }
      colnames(R) <- states
      # least squares solution (raw: negative values are corrected position by position
      # when the transition matrices are used)
      X <- .solve_lse(M, R, rows[r], degree)
    }
    if(fit_method=="mean"){
      # mean of the solutions computed on each sequence (with the length n_h of its chain)
      X <- 0
      for (h in seq_along(listS)) {
        pos <- lapply(row.mers, .get_pos, sequence = listS[[h]], size = order + 1)
        seq.length <- model_lengths[h]
        R <- .result_matrix(pos, degree, pCoef, seq.length)
        colnames(R) <- states
        M <- .coef_matrix(pos, degree, pCoef, seq.length)
        X <- X + .solve_lse(M, R, rows[r], degree)
      }
      X <- X / length(listS)
    }
    X
  }))


  # Distribute results on corresponding matrices

  seq.from <- Vectorize(seq.default, vectorize.args = c("from","to"))

  if(is.null(matrices)){
    matrices <- lapply(lapply(split(seq.from(from = c(1:c(degree+1)), to = length(output), by =c(degree+1)),
                                    cut(seq_len(length(output)), c(degree+1))),
                              function(w) output[w]), matrix, ncol=length(states), byrow=TRUE)
  }

  # Set names
  if (order > 0) {
    matrices <- lapply(matrices, function(mat, rowNames, colNames) {
      rownames(mat) <- rowNames
      colnames(mat) <- colNames
      return(mat)
    }, rowNames = rows, colNames = states)
  } else {
    matrices <- lapply(matrices, function(mat, colNames) {
      names(mat) <- colNames
      return(mat)
    }, colNames = states)
  }
  names(matrices) <- paste0("Pi", 0:(length(matrices) - 1))

  # negative least squares probabilities at the support points are set to 0 and the rows
  # normalized; the transition matrices between the support
  # points are corrected in the same way when they are used
  matrices <- .correct_support(matrices)



  # ----------------------------------------------------------- initial law

  # temporary model output for internal use of stationary_law function
  temp.res <- list(states = states, order = as.integer(order),
                   degree = as.integer(degree), Polynomials = pCoef, length = as.integer(model.length),
                   matrices = matrices)
  class(temp.res) <- c("dmm")

  # default (or partial) method name; a numeric vector is a custom initial law
  if (is.character(init_estim)) {
    init_estim <- .check_choice(init_estim, c("stationary", "mle", "freq", "prod", "unif"), "init_estim")
    init.method <- init_estim
  } else {
    init.method <- "custom"
  }

  if(order==0L){init <-NULL}
    else if (init.method == "mle") {
    Nstart <- tabulate(unlist(lapply(listI, function(l) .word_index(l, s, order)[1L])), nbins = s^order)
    init <- Nstart / sum(Nstart)
  } else if (init.method == "freq") {
    # words counted in each sequence (not across the end of a sequence and the next one)
    Nstart <- tabulate(unlist(lapply(listI, .word_index, s = s, k = order)), nbins = s^order)
    init <- Nstart / sum(Nstart)
  } else if (init.method == "stationary") {
    init <- stationary_law(temp.res, pos=c(order-1), all_pos=FALSE, words=TRUE)
  } else if (init.method == "prod"){
    Nstart <- tabulate(unlist(listI), nbins = s)
    prob <- Nstart / sum(Nstart)
    init <- .productProb(length = order, prob = prob)
    names(init) <- rownames(temp.res$matrices$Pi0)
  }  else if (init.method=="unif"){
    init <- rep(1/c(length(states)^order), length(states)^order)
  } else {  # custom initial law
    if (!is.numeric(init_estim) || anyNA(init_estim)){stop("'init_estim' must be a numeric vector")}
    if (length(init_estim) != length(states)^order){stop("Length of 'init_estim' is not equal to : number of states ^ order")}
    if (!(all(init_estim >= 0) && all(init_estim <= 1))) {stop("Probabilities in 'init_estim' must be between [0, 1]")}
    if (abs(sum(init_estim) - 1) > sqrt(.Machine$double.eps)){ stop("The sum of 'init_estim' is not equal to one")}
      init <- init_estim
      # without names, the law follows the words built from the user's order of the states
      if (is.null(names(init))) names(init) <- .get_mers(order, user.states)
      if (!setequal(names(init), rows))
        stop("The names of 'init_estim' must be ", if (order == 1L) "the states" else
          paste("the words of length", order), ": ", .show(rows), call. = FALSE)
  }

  # initial law as a named vector, in the same order as the rows of the matrices
  if (order != 0L) {
    init <- c(init)
    if (is.null(names(init))) names(init) <- rownames(matrices$Pi0)
    else init <- init[rownames(matrices$Pi0)]
  }





  # ----------------------------------------------------------- construct dmm object

  res <- list(states = states, order = as.integer(order),
              degree = as.integer(degree), Polynomials = pCoef, length = as.integer(model.length),
              matrices = matrices, init = init, positions = positions,
              model_lengths = as.integer(model_lengths), nobs = sum(lengths(sequences)))
  class(res) <- c("dmm")

  return(res)
  }




#' Specification of a Drifting Markov Model
#'
#' @description Creates an object of class \code{dmm} from parameters given by the user, without
#'   estimation.
#'
#' @details The returned object has the same structure as the one returned by
#'   \link[drimmR]{fit_dmm}, so that it can be used with all the functions of the package
#'   (\link[drimmR]{simulate.dmm}, \link[drimmR]{transition_matrix}, \link[drimmR]{reliability},
#'   ...).
#'
#'   A polynomial drifting Markov chain of order \eqn{k}, degree \eqn{d} and length \eqn{n} is
#'   defined by \eqn{d + 1} Markov transition matrices of order \eqn{k}, \eqn{\Pi_{i/d}},
#'   \eqn{i = 0, \ldots, d}, called points of support. The transition matrix at position \eqn{t},
#'   \eqn{t = 1, \ldots, n}, is
#'   \deqn{\Pi_{t/n} = \sum_{i=0}^d A_i(t) \Pi_{i/d},}
#'   where the \eqn{A_i} are the Lagrange polynomials of degree \eqn{d} such that
#'   \eqn{A_i(nj/d) = 1} if \eqn{i = j} and 0 otherwise. For a linear drifting Markov chain
#'   (\eqn{d = 1}), \eqn{\Pi_{t/n} = (1 - t/n) \Pi_0 + (t/n) \Pi_1}.
#'
#'   Each matrix of \code{matrices} has \eqn{s^k} rows (one for each word of length \eqn{k}) and
#'   \eqn{s} columns (one for each state). Without names, the columns are in the order of
#'   \code{states} and the rows are the words of length \eqn{k} built from \code{states} in this
#'   order (for \code{states = c("u", "d")} and \eqn{k = 2}: uu, ud, du, dd); with names, they are
#'   reordered according to their names. The same rule applies to \code{init}. In the returned
#'   object, the states are sorted in alphabetical order, as in \link[drimmR]{fit_dmm}, and the rows
#'   of the matrices and the initial law are reordered accordingly.
#'
#' @param states Character vector of the \eqn{s > 1} states, of one or several characters.
#' @param init Initial law of the first \eqn{k} states: a numeric vector of length \eqn{s^k} (named,
#'   or in the order of the words of length \eqn{k} built from \code{states}), \code{"unif"} for the
#'   uniform law, or \code{"stationary"} for the stationary law of \eqn{\Pi_{(k-1)/n}}.
#' @param matrices A list of \code{degree + 1} transition matrices of dimension \eqn{s^k \times s}{s^k x s}:
#'   the points of support \eqn{\Pi_0, \ldots, \Pi_1}.
#' @param order Order \eqn{k} of the Markov chain (non-negative integer).
#' @param degree Degree \eqn{d} of the polynomials; by default \code{length(matrices) - 1}.
#' @param length Length \eqn{n} of the drifting Markov chain, whose states are
#'   \eqn{X_0, \ldots, X_n}.
#' @author Georges Sadaka
#'
#' @return An object of class \code{dmm} (see \link[drimmR]{fit_dmm}).
#' @export
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{fit_dmm}, \link[drimmR]{simulate.dmm}, \link[drimmR]{transition_matrix}
#' @examples
#' states <- c("a", "c", "g", "t")
#' # points of support
#' Pi0 <- matrix(c(0.25, 0.25, 0.25, 0.25,
#'                 0.10, 0.40, 0.40, 0.10,
#'                 0.30, 0.20, 0.20, 0.30,
#'                 0.40, 0.10, 0.10, 0.40),
#'               nrow = 4, byrow = TRUE)
#' Pi1 <- matrix(c(0.70, 0.10, 0.10, 0.10,
#'                 0.10, 0.70, 0.10, 0.10,
#'                 0.10, 0.10, 0.70, 0.10,
#'                 0.10, 0.10, 0.10, 0.70),
#'               nrow = 4, byrow = TRUE)
#' model <- dmm(states = states, init = c(0.25, 0.25, 0.25, 0.25),
#'              matrices = list(Pi0, Pi1), order = 1, degree = 1, length = 1000)
#' transition_matrix(model, pos = 500)
dmm <- function(states, init, matrices, order, degree = length(matrices) - 1, length) {

  ############################
  # Checking parameter states
  ############################

  .check_states(states)
  s <- length(states)

  ############################
  # Checking parameters order, degree and length
  ############################

  .check_order(order, s)
  .check_word_names(order, states)

  if (!.is_count(degree))
    stop("'degree' must be a positive integer")

  if (degree == 0L)
    stop("DMM of degree 0 not allowed")

  if (!(.is_count(length) && length > 0))
    stop("'length' must be a positive integer")

  ############################
  # Checking parameter matrices
  ############################

  if (is.matrix(matrices) || !is.list(matrices))
    stop("'matrices' must be a list of transition matrices")

  if (length(matrices) != degree + 1)
    stop("'matrices' must contain degree + 1 transition matrices")

  # states sorted as in fit_dmm; columns given without names follow the user's order
  user.states <- states
  states <- sort(states)

  # words of length order, in the same order as in fit_dmm
  rows <- NULL
  if (order > 0L) {
    rows <- .get_mers(order, states)
  }

  matrices <- lapply(seq_along(matrices), function(i) {
    mat <- matrices[[i]]
    if (order == 0L && is.vector(mat)) mat <- matrix(mat, nrow = 1L)
    if (!(is.numeric(mat) && is.matrix(mat) && !anyNA(mat)))
      stop(paste0("'matrices[[", i, "]]' is not a matrix with numeric values"))
    if (!(nrow(mat) == s^order && ncol(mat) == s))
      stop(paste0("The dimension of 'matrices[[", i, "]]' must be equal to (s^order, s)"))
    if (!(all(mat >= 0) && all(mat <= 1)))
      stop(paste0("Probabilities in 'matrices[[", i, "]]' must be between [0, 1]"))
    if (!all(abs(rowSums(mat) - 1) <= sqrt(.Machine$double.eps)))
      stop(paste0("'matrices[[", i, "]]' is not a stochastic matrix (the sum of each row must be equal to one)"))

    if (is.null(colnames(mat))) colnames(mat) <- user.states
    if (!setequal(colnames(mat), states))
      stop(paste0("The column names of 'matrices[[", i, "]]' must be the states"))
    mat <- mat[, states, drop = FALSE]
    if (order > 0L) {
      # without row names, the rows follow the order of the words of length order
      # built from the states in the order given by the user (as the columns)
      if (is.null(rownames(mat))) rownames(mat) <- .get_mers(order, user.states)
      if (!setequal(rownames(mat), rows))
        stop(paste0("The row names of 'matrices[[", i, "]]' must be the words of length order"))
      mat <- mat[rows, , drop = FALSE]
      rownames(mat) <- rows
      colnames(mat) <- states
    } else {
      mat <- as.vector(mat)
      names(mat) <- states
    }
    return(mat)
  })
  names(matrices) <- paste0("Pi", 0:(length(matrices) - 1))

  res <- list(states = states, order = as.integer(order),
              degree = as.integer(degree), Polynomials = .Polynomials_coeff(degree),
              length = as.integer(length), matrices = matrices)
  class(res) <- c("dmm")

  ############################
  # Checking parameter init
  ############################

  if (order == 0L) {
    init <- NULL
  } else if (identical(init, "unif")) {
    init <- rep(1 / s^order, s^order)
    names(init) <- rows
  } else if (identical(init, "stationary")) {
    init <- stationary_law(res, pos = c(order - 1), all_pos = FALSE, words = TRUE)
  } else {
    # a table is converted to a named vector
    if (is.numeric(init) && is.table(init)) init <- c(init)
    if (!(is.numeric(init) && is.vector(init) && !anyNA(init) && length(init) == s^order))
      stop("'init' must be \"unif\", \"stationary\" or a numeric vector of length s^order")
    if (!(all(init >= 0) && all(init <= 1)))
      stop("Probabilities in 'init' must be between [0, 1]")
    if (abs(sum(init) - 1) > sqrt(.Machine$double.eps))
      stop("The sum of 'init' is not equal to one")
    # without names, init follows the order of the words built from the user's states
    if (is.null(names(init))) names(init) <- .get_mers(order, user.states)
    if (!setequal(names(init), rows))
      stop("The names of 'init' must be the words of length order")
    init <- init[rows]
    names(init) <- rows
  }

  res$init <- init

  return(res)
}






## Getting Transition Matrices and Steady State
## =====================================================

#' @rdname transition_matrix
#' @export
transition_matrix.dmm <- function(x, pos, ...) {

  .former_args(list(), ...)
  .check_dmm(x)
  if (missing(pos)) stop("'pos' must be given", call. = FALSE)
  .check_pos(pos, x)

  # negative probabilities (possible when degree > 1) are set to 0, then each row is normalized
  transition_matrix <- matrix(.transition_array(x, pos)[1, , ], ncol = length(x$states))
  if (x$order > 0L) rownames(transition_matrix) <- rownames(x$matrices$Pi0)
  colnames(transition_matrix) <- x$states
  return(transition_matrix)
}







#' @rdname stationary_law
#' @export
stationary_law.dmm <- function(x, pos, all_pos=FALSE, words=FALSE, ...){

  .former_args(list(all.pos = "all_pos", internal = "words"), ...)
  .check_dmm(x)
  .check_flag(all_pos, "all_pos")
  .check_flag(words, "words")
  if (isFALSE(all_pos)) {
    if (missing(pos)) stop("'pos' must be given (or all_pos = TRUE)", call. = FALSE)
    .check_pos(pos, x)
  }

  seq.from <- Vectorize(seq.default, vectorize.args = c("from"))

  # Treating order 0: the law of the next state does not depend on the past
  if (x$order == 0L) {
    if (isTRUE(all_pos)) {
      res <- matrix(.transition_array(x, 0:x$length)[, 1, ], ncol = length(x$states),
                    dimnames = list(paste0("pos ", 0:x$length), x$states))
      return(res)
    }
    return(transition_matrix(x, pos))
  }

  if(isFALSE(all_pos)){

    # Get transition matrix
    m <- transition_matrix(x, pos)
    names_states <- colnames(m)

    # Test if matrix is square
    if (!.is_square(m))
      m <- .overlap_states(m)

    # Get coefficient matrix
    size <- nrow(m)
    M <- t(m) - diag(size)
    M[size,] <- rep(1, size)

    # Get stationary law
    res <- .solve_stationary(M)
    stationary_law <- res

    names(stationary_law) <- rownames(x$matrices$Pi0)
    if(x$order>1L && isFALSE(words)){
      stationary_law <- apply(seq.from(from = c(1:length(x$states)), to = size, by = length(x$states)),2,function(j) sum(res[j]))

      # Return result
      names(stationary_law) <- names_states

    }
  }

  if(isTRUE(all_pos)){
    stationary_law <- .stationary_laws(x, 0:x$length, words = words)
    colnames(stationary_law) <- if (words) rownames(x$matrices$Pi0) else x$states
    rownames(stationary_law) <- paste0("pos ", 0:x$length)
  }

  return(stationary_law)
}




#' @rdname state_distribution
#' @export
state_distribution.dmm <- function(x, pos, all_pos=FALSE, words=FALSE, ...){

  .former_args(list(all.pos = "all_pos"), ...)
  .check_dmm(x)
  .check_flag(all_pos, "all_pos")
  .check_flag(words, "words")
  if (isFALSE(all_pos) && missing(pos)) stop("'pos' must be given (or all_pos = TRUE)", call. = FALSE)

  k <- x$order
  # the laws are computed from position k (after the k states of the initial law)
  if (isTRUE(all_pos)) pos <- k:x$length else .check_pos(pos, x, lo = k)

  if (k == 0L) {
    # the law of a state does not depend on the previous ones
    laws <- matrix(.transition_array(x, pos)[, 1, ], ncol = length(x$states))
  } else {
    # law of the word of length k ending at each position, propagated from the initial
    # law, or its marginal on the last state
    laws <- .context_laws(x, pos, words = words)$law
  }
  dimnames(laws) <- list(paste0("pos ", pos),
                         if (words && k > 0L) rownames(x$matrices$Pi0) else x$states)
  laws
}




#' @rdname drimmR-deprecated
#' @export
loglik.dmm <- function(x, sequences, ncpu=2){
  .Deprecated(msg = "loglik() is deprecated: use logLik(x, sequences) (attribute 'by.sequence' for one value per sequence)")
  .loglik_dmm(x, sequences)
}

# log-likelihood of each sequence (list), used by logLik(), summary() and the deprecated loglik()
.loglik_dmm <- function(x, sequences){

  if(isFALSE(inherits(x, "dmm"))){stop("'x' parameter must be of class 'dmm'")}

  sequences <- .check_sequences(sequences)

  sizes <- .loglik_sizes(x, sequences)
  lapply(seq_along(sequences), function(h) .loglik_sequence(x, sequences[[h]], sizes[h]))
}

# Lengths n_h of the chains of the sample paths for the fitting, from the arguments 'positions'
# and 'model_length' of fit_dmm()
.model_lengths <- function(sequences, positions, model_length) {
  own <- vapply(sequences, length, integer(1)) - 1L
  H <- length(sequences)
  if (is.null(model_length)) {
    return(if (positions == "relative") own else rep(max(own), H))
  }
  if (!is.numeric(model_length) || length(model_length) == 0L || any(!is.finite(model_length)) || any(model_length < 1) ||
      any(model_length != round(model_length)))
    stop("'model_length' must be a positive integer or a vector of positive integers", call. = FALSE)
  if (!(length(model_length) %in% c(1L, H)))
    stop("'model_length' must be one integer (length n common to all the sequences) or one integer ",
         "per sequence (", H, " values)", call. = FALSE)
  sizes <- as.integer(rep_len(model_length, H))
  if (any(sizes < own))
    stop("'model_length' must be at least the length of each sequence minus one: ",
         "a sequence X_0, ..., X_m is (the beginning of) a chain of length n >= m", call. = FALSE)
  sizes
}

# Lengths n_h used to compute the log-likelihood of the sequences under a model
.loglik_sizes <- function(x, sequences) {
  own <- vapply(sequences, length, integer(1)) - 1L
  if (identical(x$positions, "relative")) return(pmax(own, 1L))
  if (identical(x$positions, "given")) {
    if (length(sequences) != length(x$model_lengths) || any(own > x$model_lengths))
      stop("The model was fitted with one length per sequence ('model_length'): give the ",
           "sample paths used for the fit, in the same order")
    return(x$model_lengths)
  }
  if (max(own) > x$length) stop("Length of parameter sequences > Model length +1")
  rep(x$length, length(sequences))
}


# Log-likelihood of one sequence X_0, ..., X_{L-1} (seq[t+1] = X_t):
# log mu(X_0 ... X_{k-1}) + sum_{t=k}^{L-1} log Pi_{t/n}(X_{t-k} ... X_{t-1}, X_t)
.loglik_sequence <- function(x, seq, size = x$length) {
  k <- x$order
  states <- x$states
  L <- length(seq)
  if (!all(seq %in% states)) stop("The sequence contains states that are not in the model")
  if (L < max(k, 1L)) stop("The sequence is shorter than the order of the model")

  ll <- 0
  idx <- match(seq, states)
  if (k > 0L) {
    # word (row of the matrices) starting at each position of the sequence
    words <- .word_index(idx, length(states), k)
    ll <- log(unname(x$init[rownames(x$matrices$Pi0)[words[1L]]]))
  }
  if (L == k) return(ll)

  t <- k:(L - 1L)
  col <- idx[t + 1L]
  if (k > 0L) {
    row <- words[t - k + 1L]
  } else {
    row <- rep(1L, length(t))
  }
  # position t / n_h, n_h = length of the chain of the sequence (see .loglik_sizes())
  coefs <- .Polynomials_coeff(x$degree) %*% .powers_pos(t / size, x$degree)

  # rows of Pi_{t/n} for the observed contexts, as in transition_matrix():
  # negative values set to 0, then each row normalized
  rowsP <- 0
  for (i in seq_len(x$degree + 1L)) {
    M <- matrix(.get_support_matrices(x, i), ncol = length(states))
    rowsP <- rowsP + M[row, , drop = FALSE] * coefs[i, ]
  }
  rowsP <- pmax(rowsP, 0)
  p <- rowsP[cbind(seq_along(t), col)] / rowSums(rowsP)

  ll + sum(log(p))
}


#' @rdname drimmR-deprecated
#' @export
aic.dmm <- function(x, sequences, ncpu=2) {

  if(isFALSE(inherits(x, "dmm"))){stop("'x' parameter must be of class 'dmm'")}

  sequences <- .check_sequences(sequences)
  .Deprecated(msg = "aic() is deprecated: use AIC(x, sequences)")
  nb.param <- .nb_param(x)
  lapply(.loglik_dmm(x, sequences), function(ll) -2 * ll + 2 * nb.param)
}

#' @rdname drimmR-deprecated
#' @export
bic.dmm <- function(x, sequences, ncpu=2) {

  if(isFALSE(inherits(x, "dmm"))){stop("'x' parameter must be of class 'dmm'")}

  sequences <- .check_sequences(sequences)
  .Deprecated(msg = "bic() is deprecated: use BIC(x, sequences)")
  nb.param <- .nb_param(x)
  ll <- .loglik_dmm(x, sequences)
  lapply(seq_along(sequences), function(h) -2 * ll[[h]] + nb.param * log(length(sequences[[h]])))
}


#' Simulation of Sequences under a Drifting Markov Model
#'
#' @description Simulates one or several sequences under a drifting Markov model (method of the
#'   generic function \code{\link[stats]{simulate}}).
#'
#' @param object An object of class \code{dmm}.
#' @param nsim Number of sequences to simulate (default 1).
#' @param seed Optional seed of the random number generator, passed to \code{\link[base]{set.seed}};
#'   the state of the generator before the call is then restored at the end.
#' @param output_file Optional name of a file where the simulated sequences are written in FASTA
#'   format (for states of one character).
#' @param sequence_size Number of simulated states: \code{sequence_size = m + 1} gives
#'   \eqn{X_0, \ldots, X_m}. By default \code{object$length + 1}, a complete sequence
#'   \eqn{X_0, \ldots, X_n} of the model of length \eqn{n}, which is the maximum. The length \eqn{n} itself is chosen
#'   when the model is defined or fitted (argument \code{model_length} of
#'   \code{\link[drimmR]{fit_dmm}}).
#' @param model_size Deprecated: former name of \code{sequence_size}, with the same meaning (the
#'   number of simulated states, not the length \eqn{n} of the model).
#' @param ... Not used.
#' @details The first \eqn{k} states are drawn from the initial law \code{object$init}; then each
#'   state \eqn{X_t} is drawn from the row of \eqn{\Pi_{t/n}} given by the \eqn{k} previous states.
#'
#'   The argument \code{model_size} is deprecated since \pkg{drimmR} 1.2.1, because its name
#'   suggested the length \eqn{n} of the model while it is the number of simulated states: use
#'   \code{sequence_size}, which has the same meaning. The former call
#'   \code{simulate(x, output_file, size)}, with positional arguments, still works but is
#'   deprecated: name the arguments \code{output_file} and \code{sequence_size}.
#' @author Annthomy Gilles, Alexandre Seiller
#' @export
#' @importFrom stats simulate
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{fit_dmm}, \link[drimmR]{dmm}, \link[drimmR]{logLik.dmm}
#' @return A character vector (the simulated sequence) if \code{nsim = 1}, otherwise a list of
#'   \code{nsim} character vectors.
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' simulate(x, sequence_size = 100, seed = 1)
#' simulate(x, nsim = 2, sequence_size = 50)
simulate.dmm <- function(object, nsim = 1, seed = NULL, output_file = NULL, sequence_size = NULL,
                         model_size = NULL, ...) {

  if(isFALSE(inherits(object, "dmm"))){stop("'object' parameter must be of class 'dmm'")}

  # no other argument (model_length, for instance, would otherwise be silently ignored)
  .former_args(list(), ...)

  # former name of sequence_size
  if (!is.null(model_size)) {
    if (!is.null(sequence_size)) stop("give 'sequence_size' only ('model_size' is its deprecated name)")
    warning("'model_size' is deprecated: use 'sequence_size' (same meaning: number of simulated states, ",
            "at most n + 1)", call. = FALSE)
    sequence_size <- model_size
  }
  # former call simulate(x, output_file, size) with positional arguments (not when nsim is
  # given by name: then it must be a number)
  nsim_named <- "nsim" %in% names(sys.call())
  if (!nsim_named && (is.character(nsim) || is.null(nsim))) {
    warning("simulate(x, output_file, size) is deprecated: use simulate(x, output_file = ..., sequence_size = ...)")
    output_file <- nsim
    if (!is.null(seed)) sequence_size <- seed
    nsim <- 1
    seed <- NULL
  }
  if (!(.is_count(nsim) && nsim >= 1)) stop("'nsim' must be a positive integer", call. = FALSE)
  if (!is.null(seed)) {
    if (!(is.numeric(seed) && length(seed) == 1L && is.finite(seed)))
      stop("'seed' must be NULL or a single number", call. = FALSE)
    # the state of the generator is restored at the end, as in the methods of stats
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
      on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
    } else {
      on.exit(rm(".Random.seed", envir = globalenv()), add = TRUE)
    }
    set.seed(seed)
  }
  if (!is.null(output_file) && any(nchar(object$states) != 1L))
    stop("'output_file': the FASTA format needs states of one character", call. = FALSE)

  if (is.null(sequence_size)) sequence_size <- object$length + 1L
  if (!(.is_count(sequence_size) && sequence_size >= 1)) stop("'sequence_size' must be a positive integer")
  if (sequence_size > object$length + 1) {
    stop("'sequence_size' must be at most n + 1 = ", object$length + 1,
         " (the states X_0, ..., X_n of a model of length n)")
  }
  if (sequence_size > 100000) {
    warning("The sequence size is greater than 100000. The simulate function could be time consuming!")
  }

  sims <- lapply(seq_len(nsim), function(i) .simulate_one(object, sequence_size))

  if(!is.null(output_file)){
    seqinr::write.fasta(sequences = sims, names = paste0("simulation_", seq_len(nsim)),
                        nbchar = 80, file.out = output_file)
  }

  if (nsim == 1L) sims[[1L]] else sims
}


# One sequence of length sequence_size simulated under the model x
.simulate_one <- function(x, sequence_size) {

  states <- x$states
  order <- x$order

  s <- length(states)
  nbl <- s^order
  simulated <- integer(sequence_size)

  #  first k states : a word of length k drawn according to the initial law
  ctx <- 1L
  if (order > 0L) {
    ctx <- sample.int(nbl, 1, prob = x$init[rownames(x$matrices$Pi0)])
    first <- ((ctx - 1L) %/% s^((order - 1L):0)) %% s + 1L
    simulated[seq_len(min(order, sequence_size))] <- first[seq_len(min(order, sequence_size))]
  }

  #  other states : each state depends on the k previous ones (index ctx of
  #  the word of length k), so the simulation is sequential
  if (sequence_size > order) {
    idx <- seq(order + 1L, sequence_size)
    j <- 0L
    # X_t is simulated[t + 1], drawn with the transition matrix at position t
    .for_positions(x, idx - 1L, function(P, p) {
      j <<- j + 1L
      st <- sample.int(s, 1, prob = matrix(P, nbl)[ctx, ])
      simulated[idx[j]] <<- st
      if (order > 0L) ctx <<- ((ctx - 1L) * s + st - 1L) %% nbl + 1L
    })
  }
  simulated_sequence <- states[simulated]

  return(simulated_sequence)
}




# least squares system of a context; singular when the context is too rare
.solve_lse <- function(M, R, context, degree) {
  tryCatch(as.vector(solve(M, R)), error = function(e)
    stop("The least squares system is singular for the context '", context,
         "': it does not occur at enough positions of the sequences for a model of degree ",
         degree, ". Use a smaller order or degree, or longer sequences.", call. = FALSE))
}
