## Metrics Functions
## =======================================================




#' Stationary Laws of a Drifting Markov Model over a Range of Positions
#'
#' @description Computes the stationary laws of the states at the positions
#'   \code{start}, \code{start + step}, ..., up to \code{end} (see \link[drimmR]{stationary_law}).
#'
#' @param x An object of class \code{dmm}.
#' @param start First position (default 1).
#' @param end Last position, at most the length \eqn{n} of the model (by default \eqn{n}).
#' @param step Step between two positions (default 1).
#' @param output_file Optional name of a file where the table is written.
#' @param plot If \code{TRUE}, the graph of the stationary laws against the position is also
#'   returned (default \code{FALSE}).
#' @param ... Not used: an unknown argument is an error.
#' @author Alexandre Seiller
#' @return A list with the elements \code{values}, a matrix with the column \code{position} and one column for
#'   each state, and \code{plot}, the \pkg{ggplot2} graph if \code{plot = TRUE} (otherwise \code{NULL}).
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
#' @seealso \link[drimmR]{stationary_law}, \link[drimmR]{distributions}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' stationary_distributions(x, start = 1, end = 1000, step = 100, plot = TRUE)
stationary_distributions <- function(x, ...) {
  UseMethod("stationary_distributions", x)
}

#' @rdname stationary_distributions
#' @export
stationary_distributions.dmm <- function(x, start = 1, end = NULL, step = 1, output_file=NULL, plot=FALSE, ...) {

  .former_args(list(), ...)

  .check_dmm(x)
  .check_flag(plot, "plot")
  if (is.null(step)) step <- 1
  if (is.null(end)) end <- x$length
  .check_pos(start, x, "start")
  .check_pos(end, x, "end", lo = start)
  if (!(.is_count(step) && step > 0)) stop("'step' must be a positive integer", call. = FALSE)

  states <- x$states
  positions <- seq(from=start, to=end, by=step)

  stat_law <- if (x$order == 0L) {
    t(vapply(positions, function(p) as.vector(transition_matrix(x, p)), numeric(length(states))))
  } else .stationary_laws(x, positions)
  stat_law <- cbind(positions, stat_law)
  colnames(stat_law) <-  c("position",states)

  if (!is.null(output_file))
    utils::write.table(stat_law, file=output_file, row.names=FALSE, col.names=TRUE,sep = "\t")

  if(isTRUE(plot)){
    tab <- data.frame(pos = rep(positions, length(states)),
                      States = rep(states, each = length(positions)),
                      values = c(stat_law[, -1]))
    fig <- ggplot(tab, aes(x=pos, y=values, group=States, colour=States)) +
      geom_line() + geom_point() + theme_bw() +
      labs(x = "Position", y = "Stationary laws", title = "Evolution of stationary laws along the sequence")
  }

  return(list(values = stat_law, plot = if (isTRUE(plot)) fig))
}

#' Distributions of a Drifting Markov Model over a Range of Positions
#'
#' @description Computes the laws of the state at the positions \code{start},
#'   \code{start + step}, ..., up to \code{end}, starting from the initial law of the model (see
#'   \link[drimmR]{state_distribution}).
#'
#' @param x An object of class \code{dmm}.
#' @param start First position (default 1).
#' @param end Last position, at most the length \eqn{n} of the model (by default \eqn{n}).
#' @param step Step between two positions (default 1).
#' @param output_file Optional name of a file where the table is written.
#' @param plot If \code{TRUE}, the graph of the laws against the position is also returned
#'   (default \code{FALSE}).
#' @param ... Not used (the former argument \code{ncpu} is ignored, with a warning).
#' @author Alexandre Seiller
#' @return A list with the elements \code{values}, a matrix with the column \code{position} and one column for
#'   each state, and \code{plot}, the \pkg{ggplot2} graph if \code{plot = TRUE} (otherwise \code{NULL}).
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
#' @seealso \link[drimmR]{state_distribution}, \link[drimmR]{stationary_distributions}
#' @examples
#' \donttest{
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' distributions(x, start = 1, end = 1000, step = 100, plot = TRUE)
#' }
distributions <- function(x, ...) {
  UseMethod("distributions", x)
}

#' @rdname distributions
#' @export
distributions.dmm <- function(x, start = 1, end = NULL, step = 1, output_file=NULL, plot=FALSE, ...) {

  .former_args(list(), ...)

  .check_dmm(x)
  .check_flag(plot, "plot")
  if (is.null(step)) step <- 1
  if (is.null(end)) end <- x$length
  .check_pos(start, x, "start")
  .check_pos(end, x, "end", lo = start)
  if (!(.is_count(step) && step > 0)) stop("'step' must be a positive integer", call. = FALSE)

  states <- x$states
  s <- length(states)
  k <- x$order
  positions <- seq(from=start, to=end, by=step)

  # law of X_t for t = k..n, by recursion from the initial law x$init
  laws <- state_distribution(x, all_pos = TRUE)
  law_at <- function(t) {
    if (k == 0L) return(laws[t + 1L, ])
    if (t >= k) return(laws[t - k + 1L, ])
    # t < k: marginal of the (t+1)-th state of the initial word of length k
    idx <- ((seq_len(s^k) - 1L) %/% s^(k - 1L - t)) %% s + 1L
    as.vector(rowsum(as.vector(x$init), idx, reorder = TRUE))
  }
  distrib <- cbind(positions, t(vapply(positions, law_at, numeric(s))))
  colnames(distrib) <-  c("position",states)

  if (!is.null(output_file))
    utils::write.table(distrib, file=output_file, row.names=FALSE, col.names=TRUE,sep = "\t")

  if(isTRUE(plot)){
    tab <- data.frame(pos = rep(positions, s), States = rep(states, each = length(positions)),
                      values = c(distrib[, -1]))
    fig <- ggplot(tab, aes(x=pos, y=values, group=States, colour=States)) +
      geom_line() + geom_point() + theme_bw() +
      labs(x = "Position", y = "Distributions", title = "Evolution of distributions along the sequence")
  }

  return(list(values = distrib, plot = if (isTRUE(plot)) fig))
}

#' Availability of a Drifting Markov Model
#'
#' @description Computes the pointwise availability \eqn{A(t)}, the probability that the system is
#'   in a working state at time \eqn{t}, whether or not it has failed before.
#'
#' @details Let \eqn{E} be the state space, split into the working states \eqn{U} (the
#'   \code{upstates}) and the down states \eqn{D = E \setminus U}{D = E - U}, both non-empty. The states of
#'   \eqn{U} can be seen as operating modes of the system, and those of \eqn{D} as failures. For a
#'   model of order \eqn{k}, time \eqn{t = 0} corresponds to the word \eqn{X_0 \ldots X_{k-1}}, and
#'   time \eqn{t} to the state \eqn{X_{t+k-1}}: the measures are computed for
#'   \eqn{t = 0, \ldots, n - k + 1}. They are not defined for models of order 0.
#'
#' @param x An object of class \code{dmm} of order at least 1.
#' @param k1 Start of the frame of times (default 0).
#' @param k2 End of the frame of times: an integer such that \code{k1 < k2 <= n - k + 1}, where
#'   \eqn{n} is the length and \eqn{k} the order of the model.
#' @param upstates Character vector of the working states \eqn{U}, a non-empty subset of the
#'   states that does not contain all of them.
#'
#' @param output_file Optional name of a file where the table is written.
#' @param plot If \code{TRUE}, the graph of the availability against time is also returned
#'   (default \code{FALSE}).
#'
#' @param ... Arguments of the method, given above (the former argument \code{ncpu} is ignored, with
#'   a warning).
#' @author Alexandre Seiller
#'
#' @return A list with the elements \code{values}, a matrix with the columns \code{positions} (the times from
#'   \code{k1} to \code{k2}) and \code{availability}, and \code{plot}, the \pkg{ggplot2} graph if
#'   \code{plot = TRUE} (otherwise \code{NULL}).
#'
#' @note The package \pkg{smmR} has a generic function with the same name for semi-Markov models. The
#'   method for the class \code{dmm} is declared to both generic functions: both packages can be
#'   attached, in any order (with \pkg{smmR} 1.1.0 or later).
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
#' @seealso \link[drimmR]{reliability}, \link[drimmR]{maintainability}, \link[drimmR]{failure_rate}
#'
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' upstates <- c("c", "t")
#' availability(x, k1 = 0, k2 = 200, upstates = upstates, plot = TRUE)
availability <- function(x, ...) {
  UseMethod("availability", x)
}

#' @rdname availability
#' @export
#' @rawNamespace S3method(smmR::availability, dmm)
availability.dmm <- function(x, k1=0L,k2, upstates, output_file=NULL, plot=FALSE, ...) {

  .former_args(list(), ...)

  .check_flag(plot, "plot")
  if (missing(k2)) stop("'k2' (end of the frame) must be given", call. = FALSE)
  .check_frame(x, k1, k2)

  U <- .upstates(x, upstates)
  # A(t) = P(X_{t+k-1} in U): the last state of the word of length k is in U
  last <- .last_state_index(length(x$states), x$order)
  f <- as.numeric(x$states[last] %in% U)

  getA <- .frame_table(.measure_path(x, k2, names(x$init), f), k1, k2, "availability")

  if (!is.null(output_file))
    utils::write.table(getA, file=output_file, row.names=FALSE, col.names=TRUE,sep = "\t")

  if(isTRUE(plot)) fig <- .plot_measure(getA, "Availability", k2)

  return(list(values = getA, plot = if (isTRUE(plot)) fig))
}

#' Reliability of a Drifting Markov Model
#'
#' @description Computes the reliability (survival function) \eqn{R(t)}, the probability that the
#'   system has been in working states during the whole period \eqn{[0, t]}.
#'
#' @details Let \eqn{E} be the state space, split into the working states \eqn{U} (the
#'   \code{upstates}) and the down states \eqn{D = E \setminus U}{D = E - U}, both non-empty. The states of
#'   \eqn{U} can be seen as operating modes of the system, and those of \eqn{D} as failures. For a
#'   model of order \eqn{k}, time \eqn{t = 0} corresponds to the word \eqn{X_0 \ldots X_{k-1}}, and
#'   time \eqn{t} to the state \eqn{X_{t+k-1}}: the measures are computed for
#'   \eqn{t = 0, \ldots, n - k + 1}. They are not defined for models of order 0.
#'
#' @param x An object of class \code{dmm} of order at least 1.
#' @param k1 Start of the frame of times (default 0).
#' @param k2 End of the frame of times: an integer such that \code{k1 < k2 <= n - k + 1}, where
#'   \eqn{n} is the length and \eqn{k} the order of the model.
#' @param upstates Character vector of the working states \eqn{U}, a non-empty subset of the
#'   states that does not contain all of them.
#'
#' @param output_file Optional name of a file where the table is written.
#' @param plot If \code{TRUE}, the graph of the reliability against time is also returned
#'   (default \code{FALSE}).
#'
#' @param ... Arguments of the method, given above (the former argument \code{ncpu} is ignored, with
#'   a warning).
#' @author Alexandre Seiller
#'
#' @return A list with the elements \code{values}, a matrix with the columns \code{positions} (the times from
#'   \code{k1} to \code{k2}) and \code{reliability}, and \code{plot}, the \pkg{ggplot2} graph if
#'   \code{plot = TRUE} (otherwise \code{NULL}).
#'
#' @note The package \pkg{smmR} has a generic function with the same name for semi-Markov models. The
#'   method for the class \code{dmm} is declared to both generic functions: both packages can be
#'   attached, in any order (with \pkg{smmR} 1.1.0 or later).
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
#' @seealso \link[drimmR]{availability}, \link[drimmR]{maintainability}, \link[drimmR]{failure_rate}
#'
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' upstates <- c("c", "t")
#' reliability(x, k1 = 0, k2 = 200, upstates = upstates, plot = TRUE)
reliability <- function(x, ...) {
  UseMethod("reliability", x)
}

#' @rdname reliability
#' @export
#' @rawNamespace S3method(smmR::reliability, dmm)
reliability.dmm <- function(x, k1=0L,k2, upstates, output_file=NULL, plot=FALSE, ...) {

  .former_args(list(), ...)

  .check_flag(plot, "plot")
  if (missing(k2)) stop("'k2' (end of the frame) must be given", call. = FALSE)
  if (is.null(k1)) k1 <- 0L
  .check_frame(x, k1, k2)

  # R(t) = P(all the states up to X_{t+k-1} are in U)
  U <- .upstates(x, upstates)
  getR <- .frame_table(.measure_path(x, k2, .words_in(x, U)), k1, k2, "reliability")

  if (!is.null(output_file))
    utils::write.table(getR, file=output_file, row.names=FALSE, col.names=TRUE,sep = "\t")

  if(isTRUE(plot)) fig <- .plot_measure(getR, "Reliability", k2)

  return(list(values = getR, plot = if (isTRUE(plot)) fig))
}

#' Maintainability of a Drifting Markov Model
#'
#' @description Computes the maintainability \eqn{M(t) = 1 - P(}all the states up to time
#'   \eqn{t} are down states\eqn{)}: the probability that the system has left the down states at
#'   the latest at time \eqn{t}, which is the usual maintainability (probability of being repaired
#'   by time \eqn{t}) for a system that is down at time 0.
#'
#' @details Let \eqn{E} be the state space, split into the working states \eqn{U} (the
#'   \code{upstates}) and the down states \eqn{D = E \setminus U}{D = E - U}, both non-empty. The states of
#'   \eqn{U} can be seen as operating modes of the system, and those of \eqn{D} as failures. For a
#'   model of order \eqn{k}, time \eqn{t = 0} corresponds to the word \eqn{X_0 \ldots X_{k-1}}, and
#'   time \eqn{t} to the state \eqn{X_{t+k-1}}: the measures are computed for
#'   \eqn{t = 0, \ldots, n - k + 1}. They are not defined for models of order 0.
#'
#' @param x An object of class \code{dmm} of order at least 1.
#' @param k1 Start of the frame of times (default 0).
#' @param k2 End of the frame of times: an integer such that \code{k1 < k2 <= n - k + 1}, where
#'   \eqn{n} is the length and \eqn{k} the order of the model.
#' @param upstates Character vector of the working states \eqn{U}, a non-empty subset of the
#'   states that does not contain all of them.
#'
#' @param output_file Optional name of a file where the table is written.
#' @param plot If \code{TRUE}, the graph of the maintainability against time is also returned
#'   (default \code{FALSE}).
#'
#' @param ... Arguments of the method, given above (the former argument \code{ncpu} is ignored, with
#'   a warning).
#' @author Alexandre Seiller
#'
#' @return A list with the elements \code{values}, a matrix with the columns \code{positions} (the times from
#'   \code{k1} to \code{k2}) and \code{maintainability}, and \code{plot}, the \pkg{ggplot2} graph if
#'   \code{plot = TRUE} (otherwise \code{NULL}).
#'
#' @note The package \pkg{smmR} has a generic function with the same name for semi-Markov models. The
#'   method for the class \code{dmm} is declared to both generic functions: both packages can be
#'   attached, in any order (with \pkg{smmR} 1.1.0 or later).
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
#' @seealso \link[drimmR]{availability}, \link[drimmR]{reliability}, \link[drimmR]{failure_rate}
#'
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' upstates <- c("c", "t")
#' maintainability(x, k1 = 0, k2 = 200, upstates = upstates, plot = TRUE)
maintainability <- function(x, ...) {
  UseMethod("maintainability", x)
}

#' @rdname maintainability
#' @export
#' @rawNamespace S3method(smmR::maintainability, dmm)
maintainability.dmm <- function(x, k1=0L,k2, upstates, output_file=NULL, plot=FALSE, ...) {

  .former_args(list(), ...)

  .check_flag(plot, "plot")
  if (missing(k2)) stop("'k2' (end of the frame) must be given", call. = FALSE)
  .check_frame(x, k1, k2)

  # M(t) = 1 - P(all the states up to X_{t+k-1} are in D)
  U <- .upstates(x, upstates)
  D <- setdiff(x$states, U)
  getM <- .frame_table(1 - .measure_path(x, k2, .words_in(x, D)), k1, k2, "maintainability")

  if (!is.null(output_file))
    utils::write.table(getM, file=output_file, row.names=FALSE, col.names=TRUE,sep = "\t")

  if(isTRUE(plot)) fig <- .plot_measure(getM, "Maintainability", k2)

  return(list(values = getM, plot = if (isTRUE(plot)) fig))
}

#' Failure Rates of a Drifting Markov Model
#'
#' @description Computes the BMP-failure rate or the RG-failure rate of the system.
#'
#' @details The BMP-failure rate, named after Barlow, Marshall and Proschan, is
#'   \eqn{\lambda(t) = 1 - R(t)/R(t-1)} (and \eqn{\lambda(0) = 1 - R(0)}): the probability that the
#'   system fails at time \eqn{t}, given that it has worked until time \eqn{t - 1}. The RG-failure
#'   rate of Roy and Gupta (1992), adapted to discrete time, is
#'   \eqn{r(t) = -\log(R(t)/R(t-1))}{r(t) = -log(R(t)/R(t-1))} (and \eqn{r(0) = -\log R(0)}{r(0) = -log R(0)}). Here \eqn{R} is the
#'   reliability (see \link[drimmR]{reliability}).
#'
#'   Let \eqn{E} be the state space, split into the working states \eqn{U} (the \code{upstates})
#'   and the down states \eqn{D = E \setminus U}{D = E - U}, both non-empty. For a model of order \eqn{k},
#'   time \eqn{t = 0} corresponds to the word \eqn{X_0 \ldots X_{k-1}}, and time \eqn{t} to the
#'   state \eqn{X_{t+k-1}}. The failure rates are not defined for models of order 0.
#'
#' @param x An object of class \code{dmm} of order at least 1.
#' @param k1 Start of the frame of times (default 0).
#' @param k2 End of the frame of times: an integer such that \code{k1 < k2 <= n - k + 1}, where
#'   \eqn{n} is the length and \eqn{k} the order of the model.
#' @param upstates Character vector of the working states \eqn{U}, a non-empty subset of the
#'   states that does not contain all of them.
#'
#' @param type \code{"BMP"} (default) for the BMP-failure rate, \code{"RG"} for the
#'   RG-failure rate.
#'
#' @param output_file Optional name of a file where the table is written.
#' @param plot If \code{TRUE}, the graph of the failure rate against time is also returned
#'   (default \code{FALSE}).
#'
#' @param ... Arguments of the method, given above, and former name \code{failure.rate} of the argument \code{type}, still accepted.
#' @author Alexandre Seiller
#' @return A list with the elements \code{values}, a matrix with the columns \code{positions} (the times from
#'   \code{k1} to \code{k2}) and \code{BMP} or \code{RG}, and \code{plot}, the \pkg{ggplot2} graph if
#'   \code{plot = TRUE} (otherwise \code{NULL}).
#' @note The package \pkg{smmR} has a generic function \code{failureRate} for semi-Markov models. The
#'   method for the class \code{dmm} is declared to both generic functions: both packages can be
#'   attached, in any order (with \pkg{smmR} 1.1.0 or later).
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' \insertRef{roygup1992}{drimmR}
#' @export
#' @seealso \link[drimmR]{reliability}, \link[drimmR]{availability}, \link[drimmR]{maintainability}
#'
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' upstates <- c("c", "t")
#' failure_rate(x, k1 = 0, k2 = 200, upstates = upstates, type = "BMP", plot = TRUE)
failure_rate <- function(x, ...) {
  UseMethod("failure_rate", x)
}

#' @rdname failure_rate
#' @export
failure_rate.dmm <- function(x, k1=0L,k2, upstates, type=c("BMP","RG"), output_file=NULL, plot=FALSE, ...) {

  .former_args(list(failure.rate = "type"), ...)

  if (is.null(type) || identical(type, c("BMP", "RG"))) type <- "BMP"
  if (!(is.character(type) && length(type) == 1L && type %in% c("BMP", "RG")))
    stop("'type' must be \"BMP\" or \"RG\"", call. = FALSE)
  .check_flag(plot, "plot")
  if (missing(k2)) stop("'k2' (end of the frame) must be given", call. = FALSE)
  .check_frame(x, k1, k2)

  # BMP: lambda(t) = 1 - R(t)/R(t-1), RG: r(t) = -log(R(t)/R(t-1)), with R(-1) = 1
  # (ratios computed step by step, since R(t) itself becomes smaller than the smallest
  # number of the machine for large t)
  ratio <- .measure_path(x, k2, .words_in(x, .upstates(x, upstates)), ratio = TRUE)
  values <- if (type == "BMP") 1 - ratio else -log(ratio)

  getFR <- .frame_table(values, k1, k2, type)

  if (!is.null(output_file))
    utils::write.table(getFR, file=output_file, row.names=FALSE, col.names=TRUE,sep = "\t")

  if(isTRUE(plot)) fig <- .plot_measure(getFR, paste(type, "failure rate"), k2)

  return(list(values = getFR, plot = if (isTRUE(plot)) fig))
}

# upstates given as a vector of states or as a string of states ("ac")
.upstates <- function(x, upstates) {
  if (missing(upstates) || !is.character(upstates) || length(upstates) == 0L || anyNA(upstates))
    stop("'upstates' must be a character vector of states of the model (the working states)", call. = FALSE)
  up <- if (all(upstates %in% x$states)) upstates else
    unlist(lapply(upstates, function(w) c(.split_word(w, x$states), list(NA_character_))[[1L]]))
  if (!all(up %in% x$states))
    stop("'upstates' must be states of the model (", paste(x$states, collapse = ", "), "), not ",
         .show(upstates), call. = FALSE)
  if (length(setdiff(x$states, up)) == 0L)
    stop("'upstates' must not contain all the states (at least one down state is needed)", call. = FALSE)
  x$states[x$states %in% up]
}

# words of length k (rows of the transition matrices) made only of states of U
.words_in <- function(x, U) {
  words <- names(x$init)
  s <- length(x$states)
  k <- x$order
  digits <- .word_digits(s, k)
  words[apply(digits, 1L, function(d) all(x$states[d] %in% U))]
}

# Checks shared by availability, reliability, maintainability and failure_rate
.check_frame <- function(x, k1, k2) {
  .check_dmm(x)
  if (x$order == 0L) stop("This measure is not relevant for DMM of order 0", call. = FALSE)
  hi <- x$length - x$order + 1L
  .check_pos(k1, x, "k1", hi = hi - 1L)
  .check_pos(k2, x, "k2", lo = k1 + 1L, hi = hi)
}

# Values at steps 0..k2 of v_0 = init[W], v_t = v_{t-1} P_t[W, W], where P_t is
# the transition matrix on the words of length k that generates X_{t+k-1}.
# Returns sum(v_t), or sum(v_t * f) when f is given, or, with ratio = TRUE, the ratios
# sum(v_t) / sum(v_{t-1}) (with 1 before the step 0, and 0 once the sum is 0), v_t being
# normalized at each step.
.measure_path <- function(x, k2, W, f = NULL, ratio = FALSE) {
  rows <- names(x$init)
  shift <- .shift_index(length(x$states), x$order)
  v <- x$init[W]
  val <- function(v) if (is.null(f)) sum(v) else sum(v * f)
  out <- numeric(k2 + 1L)
  out[1L] <- val(v)
  rescale <- function(v) if (ratio && sum(v) > 0) v / sum(v) else v
  v <- rescale(v)
  t <- 0L
  .for_positions(x, seq_len(k2) + x$order - 1L, function(P, p) {
    t <<- t + 1L
    Q <- .word_matrix(matrix(P, length(rows)), shift, rows)
    v <<- as.vector(v %*% Q[W, W, drop = FALSE])
    out[t + 1L] <<- val(v)
    v <<- rescale(v)
  })
  out
}

.plot_measure <- function(tab, name, k2) {
  tab <- data.frame(positions = tab[, 1], value = tab[, 2])
  ggplot2::ggplot(tab, aes(positions, value)) +
    geom_path() + theme_bw() + geom_point() +
    scale_y_continuous(name = name) +
    scale_x_continuous(name = "Position", breaks = if (k2 <= 20) {seq(0, k2, by = 1)}
                       else {seq(0, k2, by = 10^floor(log10(k2)))})
}

.frame_table <- function(values, k1, k2, name) {
  tab <- cbind(0:k2, values)[(k1 + 1L):(k2 + 1L), , drop = FALSE]
  colnames(tab) <- c("positions", name)
  tab
}
