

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
#'   Markov chain of size \eqn{n_h}, and the transition into \eqn{X_t} has the position
#'   \eqn{t/n_h}. For one sequence, \eqn{m = n} (complete sequence, the default) or \eqn{m < n}
#'   (give \code{model.size = n}). For several independent sequences, four settings are
#'   considered:
#'   \describe{
#'   \item{(b1)}{\eqn{m_h = n_h = n} for all \eqn{h} (complete sequences of chains of the same
#'     size): the default.}
#'   \item{(b2)}{\eqn{n_h = n} for all \eqn{h} (incomplete sequences of chains of the same size):
#'     \code{positions = "absolute"}, the default of \code{fit.method = "sum"}, with
#'     \eqn{n = \max_h m_h}{n = max_h m_h}: the sequences are aligned on their first state, and a short sequence
#'     only informs the beginning of the drift; or \code{model.size = n} for a larger size.}
#'   \item{(b3)}{\eqn{m_h = n_h} for all \eqn{h} (complete sequences of chains of different
#'     sizes): \code{positions = "relative"}, the default of \code{fit.method = "mean"}: each
#'     sequence is normalized by its own length, so that the beginning and the end of all the
#'     sequences correspond to the same matrices.}
#'   \item{(b4)}{\eqn{m_h \le n_h} (incomplete sequences of chains of different, known sizes):
#'     \code{model.size = c(n_1, ..., n_H)}.}
#'   }
#'   In each setting, the sequences are combined either by summing the least squares criteria
#'   (\code{fit.method = "sum"}: one estimator computed from all the data) or by averaging the
#'   estimators of the sequences (\code{fit.method = "mean"}: each sequence must then be long
#'   enough to be fitted alone; the raw least squares solutions are averaged, then their negative
#'   values are corrected). For instance, \code{fit.method = "sum"} with
#'   \code{positions = "relative"} estimates the model of the setting (b3) from all the sequences
#'   at once, which also works for short sequences. The positions are real numbers of
#'   \eqn{[0, 1]} and need not coincide between sequences. The fitted model has the length
#'   \eqn{n = \max_h n_h}{n = max_h n_h} (positions of \code{transition_matrix()} and default size of
#'   \code{simulate()}).
#'
#'   The least squares estimator may give negative probabilities, mainly for high orders and
#'   degrees. They are set to 0 at the points of support and the rows are normalized; the
#'   transition matrices between the points of support are corrected in the same way when they
#'   are used. Estimators under stochasticity constraints (least squares or maximum likelihood)
#'   and with a logistic link are available in the package \pkg{gdrimmR}.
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
#'   order.
#' @param init.estim Initial law: one of the methods \code{"stationary"} (default), \code{"mle"},
#'   \code{"freq"}, \code{"prod"} and \code{"unif"} described in Details, or a numeric vector of
#'   length \eqn{s^k} (named by the words of length \eqn{k}, or in the order of the words built from
#'   \code{states} as given).
#' @param fit.method Method for several sequences: \code{"sum"} (default) for the least squares
#'   estimator over all the sequences, \code{"mean"} for the mean of the estimators of the sequences.
#'   Both give the same result for a single sequence.
#' @param ncpu Kept for compatibility; the estimation is sequential.
#' @author Geoffray Brelurut, Alexandre Seiller
#'
#' @param positions How the positions of the transitions are computed for several sequences:
#'   \code{"absolute"} (default for \code{fit.method = "sum"}) or \code{"relative"} (default for
#'   \code{fit.method = "mean"}); see Details. Ignored if \code{model.size} is given.
#' @param model.size Optional size(s) of the drifting Markov chain(s) of which the sequences are
#'   the beginning: one integer \eqn{n}, common to all the sequences (at least the length of the
#'   longest one minus one), or one integer \eqn{n_h} for each sequence (at least its length minus
#'   one); see Details. Give either \code{positions} or \code{model.size}.
#'
#' @return An object of class \code{dmm}, a list with the elements \code{states}, \code{order},
#'   \code{degree}, \code{length} (the length \eqn{n} of the model, the largest \eqn{n_h}),
#'   \code{matrices} (the points of support \code{Pi0}, \code{Pi1}, ...), \code{init} (the
#'   initial law), \code{positions} (\code{"absolute"}, \code{"relative"} or \code{"given"}) and
#'   \code{model.sizes} (the sizes \eqn{n_h} of the sequences).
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
#' x <- fit_dmm(lambda, order = 1, degree = 1, states = states, init.estim = "freq")
#' x
#'
#' # several sequences of different lengths (see Details, settings (b1) to (b4))
#' x1 <- lambda[1:3001]       # X_0, ..., X_3000
#' x2 <- lambda[5001:7001]    # X_0, ..., X_2000
#' # (b2) beginnings of chains of the same size n = 3000 (absolute positions t / 3000)
#' m_abs <- fit_dmm(list(x1, x2), 1, 1, states, init.estim = "freq")
#' # (b3) complete chains of sizes 3000 and 2000 (relative positions t / n_h)
#' m_rel <- fit_dmm(list(x1, x2), 1, 1, states, init.estim = "freq", positions = "relative")
#' # same setting, mean of the estimators of the two sequences
#' m_mean <- fit_dmm(list(x1, x2), 1, 1, states, init.estim = "freq", fit.method = "mean")
#' # (b2) with a larger common size: beginnings of chains of size n = 5000
#' m_5000 <- fit_dmm(list(x1, x2), 1, 1, states, init.estim = "freq", model.size = 5000)
#' # (b4) beginnings of chains of known sizes 4000 and 2500
#' m_b4 <- fit_dmm(list(x1, x2), 1, 1, states, init.estim = "freq", model.size = c(4000, 2500))
#' m_b4$model.sizes
#' sapply(list(absolute = m_abs, relative = m_rel, mean = m_mean, n5000 = m_5000, b4 = m_b4),
#'        function(m) m$matrices$Pi1["a", "a"])
#' logLik(m_b4, list(x1, x2))
fit_dmm <- function(sequences, order, degree, states,  init.estim = c("stationary", "mle", "freq", "prod", "unif"), fit.method=c("sum", "mean"), ncpu=2, positions = NULL, model.size = NULL){


  # ----------------------------------------------------------- Test input parameters

  if(is.null(fit.method)){
    # default fit method
    fit.method <- "sum"
  }
  fit.method <- match.arg(fit.method)
  if (!is.null(model.size) && !is.null(positions))
    stop("Give either 'positions' or 'model.size', not both", call. = FALSE)
  if (is.null(positions)) positions <- if (fit.method == "mean") "relative" else "absolute"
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

  # model size = length of the sequence - 1 since the model if of length n and starts at (X_0, ..., X_n)
  # sizes n_h of the drifting Markov chains of the sample paths: the transition into X_t of the
  # sample path h has the position t / n_h
  model.sizes <- .model_sizes(sequences, positions, model.size)
  if (!is.null(model.size)) positions <- if (length(model.size) == 1L) "absolute" else "given"
  model.length <- max(model.sizes)



  ## calculate model
  #matrices------------------------------------------------ Get Polynomials

  ##############
  # coefficients
  ##############

  pCoef <- .Polynomials_coeff(degree)

  # Initialize matrices
  matrices <- NULL

  # Get all order +1 mers
  mers <- .get_mers(order + 1, states)
  mers <- mers[order(mers)]

  # Get all observed mers
  listS <- lapply(sequences, .to_mers, k = order+1)



  ## Solve by row == for each order mer
  # Get all order mers + 1 positions

  output <- unlist(lapply(seq(from = 1, to = length(mers), by = length(states)), function(i) {
    row.mers <- mers[i:(i + length(states) - 1)]
    if(fit.method=="sum"){
      R <- 0
      M <- 0
      ## Sum the Result and Coefficient matrices of the sequences
      for (h in seq_along(listS)) {
        pos <- lapply(row.mers, .get_pos, sequence = listS[[h]], size = order + 1)
        # position t / n_h, n_h = size of the chain of the sample path h
        R <- R + .result_matrix(pos, degree, pCoef, model.sizes[h])
        M <- M + .coef_matrix(pos, degree, pCoef, model.sizes[h])
      }
      colnames(R) <- states
      # least squares solution (raw: negative values are corrected position by position
      # when the transition matrices are used, as in DRIMM)
      X <- .solve_lse(M, R, row.mers[1], order, degree)
    }
    if(fit.method=="mean"){
      # mean of the solutions computed on each sequence (with the size n_h of its chain)
      X <- 0
      for (h in seq_along(listS)) {
        pos <- lapply(row.mers, .get_pos, sequence = listS[[h]], size = order + 1)
        seq.length <- model.sizes[h]
        R <- .result_matrix(pos, degree, pCoef, seq.length)
        colnames(R) <- states
        M <- .coef_matrix(pos, degree, pCoef, seq.length)
        X <- X + .solve_lse(M, R, row.mers[1], order, degree)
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
    rows <- unique(sapply(mers, function(word, size) {
      splt <- unlist(strsplit(word, ""))[1:size]
      return(paste(splt, collapse = ""))
    }, size = order))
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
  # normalized (as the option -Poly of DRIMM); the transition matrices between the support
  # points are corrected in the same way when they are used
  matrices <- .correct_support(matrices)



  # ----------------------------------------------------------- initial law

  # temporary model output for internal use of stationary_law function
  temp.res <- list(states = states, order = as.integer(order),
                   degree = as.integer(degree), Polynomials = pCoef, length = as.integer(model.length),
                   matrices = matrices)
  class(temp.res) <- c("dmm")

  # default (or partial) method name; a numeric vector is a custom initial law
  if (is.character(init.estim)) {
    init.estim <- match.arg(init.estim)
    init.method <- init.estim
  } else {
    init.method <- "custom"
  }

  if(order==0L){init <-NULL}
    else if (init.method == "mle") {
    Nstart <- seqinr::count(seq = unlist(lapply(sequences, function(x) x[1:order])), wordsize = order, by = order, alphabet = states)
    init <- Nstart / sum(Nstart)
  } else if (init.method == "freq") {
    Nstart <- seqinr::count(seq = unlist(sequences), wordsize = order, alphabet = states)
    init <- Nstart / sum(Nstart)
  } else if (init.method == "stationary") {
    init <- stationary_law(temp.res, pos=c(order-1), all.pos=FALSE, internal=TRUE)
  } else if (init.method == "prod"){
    Nstart <- seqinr::count(seq = unlist(sequences), wordsize = 1, alphabet = states)
    prob <- Nstart / sum(Nstart)
    init <- .productProb(length = order, prob = prob)
    names(init) <- rownames(temp.res$matrices$Pi0)
  }  else if (init.method=="unif"){
    init <- rep(1/c(length(states)^order), length(states)^order)
  } else {  # custom initial law
    if (!is.numeric(init.estim) || anyNA(init.estim)){stop("'init.estim' must be a numeric vector")}
    if (length(init.estim) != length(states)^order){stop("Length of 'init.estim' is not equal to : number of states ^ order")}
    if (!(all(init.estim >= 0) && all(init.estim <= 1))) {stop("Probabilities in 'init.estim' must be between [0, 1]")}
    if (abs(sum(init.estim) - 1) > sqrt(.Machine$double.eps)){ stop("The sum of 'init.estim' is not equal to one")}
      init <- init.estim
      # without names, the law follows the words built from the user's order of the states
      if (order > 0L && is.null(names(init))) names(init) <- .get_mers(order, user.states)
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
              model.sizes = as.integer(model.sizes))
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
#' @param states Character vector of the \eqn{s > 1} states.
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
    mers <- .get_mers(order + 1, states)
    mers <- mers[order(mers)]
    rows <- unique(sapply(mers, function(word, size) {
      splt <- unlist(strsplit(word, ""))[1:size]
      return(paste(splt, collapse = ""))
    }, size = order))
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
    init <- stationary_law(res, pos = c(order - 1), all.pos = FALSE, internal = TRUE)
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
transition_matrix.dmm <- function(x, pos) {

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
stationary_law.dmm <- function(x, pos, all.pos=FALSE, internal=FALSE, ncpu=2){

  .check_dmm(x)
  .check_flag(all.pos, "all.pos")
  .check_flag(internal, "internal")
  if (isFALSE(all.pos)) {
    if (missing(pos)) stop("'pos' must be given (or all.pos = TRUE)", call. = FALSE)
    .check_pos(pos, x)
  }

  seq.from <- Vectorize(seq.default, vectorize.args = c("from"))

  # Treating order 0: the law of the next state does not depend on the past
  if (x$order == 0L) {
    if (isTRUE(all.pos)) {
      res <- matrix(.transition_array(x, 0:x$length)[, 1, ], ncol = length(x$states),
                    dimnames = list(paste0("pos ", 0:x$length), x$states))
      return(res)
    }
    return(transition_matrix(x, pos))
  }

  if(isFALSE(all.pos)){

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

    # Get result vector
    R <- c(rep(0, size-1), 1)

    # Get stationary law
    res <- solve(M, R)
    stationary_law <- res

    if(x$order>1L && isFALSE(internal)){
      stationary_law <- apply(seq.from(from = c(1:length(x$states)), to = size, by = length(x$states)),2,function(j) sum(res[j]))

      # Return result
      names(stationary_law) <- names_states

    }
  }

  if(isTRUE(all.pos)){
    stationary_law <- .stationary_laws(x, 0:x$length)
    colnames(stationary_law) <- x$states
    rownames(stationary_law) <- paste0("pos ", 0:x$length)
  }

  return(stationary_law)
}




#' @rdname state_distribution
#' @export
state_distribution.dmm <- function(x, pos, all.pos=FALSE, internal=FALSE, ncpu=2){

  .check_dmm(x)
  .check_flag(all.pos, "all.pos")
  .check_flag(internal, "internal")
  if (isFALSE(all.pos) && missing(pos)) stop("'pos' must be given (or all.pos = TRUE)", call. = FALSE)

  order <- x$order
  states <- x$states
  init.law <- x$init
  mod.length <- x$length

  # Treating order 0
  if (order == 0L) {
    if (isTRUE(all.pos)) {
      res <- t(vapply(0:mod.length, function(t) as.vector(transition_matrix(x, t)), numeric(length(states))))
      colnames(res) <- states
      rownames(res) <- paste0("pos ", 0:mod.length)
      return(res)
    }
    return(transition_matrix(x, pos))
  }

  if(isFALSE(all.pos)){

    # the law of the word of length k ending at pos is defined from pos = k
    .check_pos(pos, x, lo = order)

    if(order>4L){warning("The state_distribution function is time consuming beyond order 4")}

    # transition matrices on the words of length k, from position k to pos
    output <- lapply(order:pos, .word_transition_matrix, x = x)

    # get distribution (product with initial law of k first states)

    if(isFALSE(internal)){
      state_distribution <- init.law %*% Reduce(`%*%`, output)

      # set names
      if(order==1L){colnames(state_distribution) <- states}
      else{colnames(state_distribution) <- names(init.law)}
      rownames(state_distribution) <- paste0("pos ", pos)
    }

    # recursive product of the transition matrices only (no initial law)
    if(isTRUE(internal)){
      state_distribution <-  Reduce(`%*%`, output)
    }
  }


  if(isTRUE(all.pos)){

    # law of the states at positions k, ..., n (marginal of the last state of
    # the word of length k), computed recursively
    positions <- order:mod.length
    s <- length(states)
    last <- .last_state_index(s, order)
    shift <- .shift_index(s, order)
    state_distribution <- matrix(NA_real_, nrow = length(positions), ncol = s)
    v <- as.vector(init.law)
    j <- 0L
    .for_positions(x, positions, function(P, p) {
      j <<- j + 1L
      if (order == 1L) {
        v <<- as.vector(v %*% P)
        state_distribution[j, ] <<- v
      } else {
        v <<- .word_step(v, matrix(P, s^order), shift)
        state_distribution[j, ] <<- .last_state_law(v, s)
      }
    })
    colnames(state_distribution) <- states
    rownames(state_distribution) <- paste0("pos ", positions)
  }

  return(state_distribution)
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

# Sizes n_h of the chains of the sample paths for the fitting, from the arguments 'positions'
# and 'model.size' of fit_dmm()
.model_sizes <- function(sequences, positions, model.size) {
  own <- vapply(sequences, length, integer(1)) - 1L
  H <- length(sequences)
  if (is.null(model.size)) {
    return(if (positions == "relative") own else rep(max(own), H))
  }
  if (!is.numeric(model.size) || length(model.size) == 0L || any(!is.finite(model.size)) || any(model.size < 1) ||
      any(model.size != round(model.size)))
    stop("'model.size' must be a positive integer or a vector of positive integers", call. = FALSE)
  if (!(length(model.size) %in% c(1L, H)))
    stop("'model.size' must be one integer (size n common to all the sequences) or one integer ",
         "per sequence (", H, " values)", call. = FALSE)
  sizes <- as.integer(rep_len(model.size, H))
  if (any(sizes < own))
    stop("'model.size' must be at least the length of each sequence minus one: ",
         "a sequence X_0, ..., X_m is (the beginning of) a chain of size n >= m", call. = FALSE)
  sizes
}

# Sizes n_h used to compute the log-likelihood of the sequences under a model
.loglik_sizes <- function(x, sequences) {
  own <- vapply(sequences, length, integer(1)) - 1L
  if (identical(x$positions, "relative")) return(pmax(own, 1L))
  if (identical(x$positions, "given")) {
    if (length(sequences) != length(x$model.sizes) || any(own > x$model.sizes))
      stop("The model was fitted with one size per sample path ('model.size'): give the ",
           "sample paths used for the fit, in the same order")
    return(x$model.sizes)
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
  if (k > 0L) {
    first <- paste(seq[seq_len(k)], collapse = "")
    ll <- log(unname(x$init[first]))
  }
  if (L == k) return(ll)

  t <- k:(L - 1L)
  col <- match(seq[t + 1L], states)
  if (k > 0L) {
    ctx <- vapply(t, function(i) paste(seq[(i - k + 1L):i], collapse = ""), character(1))
    row <- match(ctx, rownames(x$matrices$Pi0))
  } else {
    row <- rep(1L, length(t))
  }
  # position t / n_h, n_h = size of the chain of the sequence (see .loglik_sizes())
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
#' @param seed Optional seed of the random number generator, passed to \code{\link[base]{set.seed}}.
#' @param output_file Optional name of a file where the simulated sequences are written in FASTA
#'   format.
#' @param sequence_size Number of simulated states: \code{sequence_size = m + 1} gives
#'   \eqn{X_0, \ldots, X_m}. By default \code{object$length + 1}, a complete sequence
#'   \eqn{X_0, \ldots, X_n} of the model of length \eqn{n}, which is the maximum.
#' @param model_size Deprecated: former name of \code{sequence_size}, with the same meaning (the
#'   number of simulated states, not the length \eqn{n} of the model).
#' @param ... Not used.
#' @details The first \eqn{k} states are drawn from the initial law \code{object$init}; then each
#'   state \eqn{X_t} is drawn from the row of \eqn{\Pi_{t/n}} given by the \eqn{k} previous states.
#'
#'   The argument \code{model_size} is deprecated since \pkg{drimmR} 1.2.0.9000, because its name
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
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init.estim = "freq")
#' simulate(x, sequence_size = 100, seed = 1)
#' simulate(x, nsim = 2, sequence_size = 50)
simulate.dmm <- function(object, nsim = 1, seed = NULL, output_file = NULL, sequence_size = NULL,
                         model_size = NULL, ...) {

  if(isFALSE(inherits(object, "dmm"))){stop("'object' parameter must be of class 'dmm'")}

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
    set.seed(seed)
  }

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
.solve_lse <- function(M, R, mer, order, degree) {
  tryCatch(as.vector(solve(M, R)), error = function(e)
    stop("The least squares system is singular for the context '", substr(mer, 1, order),
         "': it does not occur at enough positions of the sequences for a model of degree ",
         degree, ". Use a smaller order or degree, or longer sequences.", call. = FALSE))
}
