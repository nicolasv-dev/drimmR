## Standard S3 methods for the class dmm: print, summary, plot
## =====================================================================


#' Print a Drifting Markov Model
#'
#' @description Prints the order, the degree, the length, the state space, the number of
#'   parameters, the initial law and the points of support of a drifting Markov model.
#'
#' @param x An object of class \code{dmm}.
#' @param digits Number of significant digits of the probabilities (default 4).
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @export
#' @seealso \link[drimmR]{fit_dmm}, \link[drimmR]{dmm}, \link[drimmR]{summary.dmm}, \link[drimmR]{plot.dmm}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' x
print.dmm <- function(x, digits = 4, ...) {
  .check_digits(digits)
  cat("Drifting Markov model of order ", x$order, " and degree ", x$degree,
      " (length n = ", x$length, ")\n", sep = "")
  cat("States:", paste(x$states, collapse = " "), "\n")
  if (identical(x$positions, "relative"))
    cat("Relative positions (each sequence normalized by its own length)\n")
  if (identical(x$positions, "given"))
    cat("Lengths of the chains of the sequences (model_length):", x$model_lengths, "\n")
  cat("Number of parameters:", .nb_param(x), "\n")
  if (x$order > 0L) {
    cat(if (x$order == 1L) "\nInitial law of the first state:\n" else
      paste0("\nInitial law of the ", x$order, " first states:\n"))
    print(signif(x$init, digits))
  }
  cat("\nPoints of support:\n")
  for (i in seq_along(x$matrices)) {
    cat("\n", names(x$matrices)[i], " (position t/n = ", format((i - 1) / x$degree, digits = 3),
        ")\n", sep = "")
    print(signif(x$matrices[[i]], digits))
  }
  invisible(x)
}


#' Summary of a Drifting Markov Model
#'
#' @description Summarizes a drifting Markov model: its characteristics, the stationary laws
#'   of the states at the beginning, in the middle and at the end of the sequence and, when
#'   sequences are given, their length, log-likelihood, AIC and BIC.
#'
#' @param object An object of class \code{dmm}.
#' @param sequences Optional character vector (one sequence) or list of character vectors
#'   (several sequences).
#' @param ... Not used.
#' @return An object of class \code{summary.dmm}: a list with the elements \code{order},
#'   \code{degree}, \code{length}, \code{states}, \code{nb.param}, \code{init},
#'   \code{stationary} (matrix of the stationary laws of the states at the positions 0,
#'   \eqn{n/2} and \eqn{n}) and \code{fit} (data frame with the length, log-likelihood, AIC and
#'   BIC of each sequence, or \code{NULL}).
#' @export
#' @seealso \link[drimmR]{logLik.dmm}, \link[drimmR]{stationary_law}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' summary(x, lambda)
summary.dmm <- function(object, sequences = NULL, ...) {
  if (isFALSE(inherits(object, "dmm"))) stop("'object' parameter must be of class 'dmm'")
  positions <- unique(c(0L, object$length %/% 2L, object$length))
  # NA at the positions where the stationary law is not unique (reducible matrix)
  stationary <- if (object$order == 0L) {
    .transition_array(object, positions)[, 1, ]
  } else {
    t(vapply(positions, function(p) tryCatch(.stationary_laws(object, p)[1L, ], error = function(e)
      rep(NA_real_, length(object$states))), numeric(length(object$states))))
  }
  stationary <- matrix(stationary, nrow = length(positions),
                       dimnames = list(paste0("pos ", positions), object$states))
  fit <- NULL
  if (!is.null(sequences)) {
    sequences <- .check_sequences(sequences)
    ll <- unlist(.loglik_dmm(object, sequences))
    np <- .nb_param(object)
    fit <- data.frame(length = lengths(sequences), loglik = ll,
                      AIC = -2 * ll + 2 * np,
                      BIC = -2 * ll + log(lengths(sequences)) * np)
    rownames(fit) <- if (!is.null(names(sequences))) names(sequences) else
      paste0("sequence ", seq_along(sequences))
  }
  res <- list(order = object$order, degree = object$degree, length = object$length,
              states = object$states, nb.param = .nb_param(object), init = object$init,
              stationary = stationary, fit = fit)
  class(res) <- "summary.dmm"
  res
}


#' @rdname summary.dmm
#' @param x An object of class \code{summary.dmm}.
#' @param digits Number of significant digits (default 4).
#' @export
print.summary.dmm <- function(x, digits = 4, ...) {
  .check_digits(digits)
  cat("Drifting Markov model of order ", x$order, " and degree ", x$degree,
      " (length n = ", x$length, ")\n", sep = "")
  cat("States:", paste(x$states, collapse = " "), "\n")
  cat("Number of parameters:", x$nb.param, "\n")
  cat("\nStationary laws of the states:\n")
  print(signif(x$stationary, digits))
  if (anyNA(x$stationary)) cat("(NA: the stationary law is not unique at this position)\n")
  if (!is.null(x$fit)) {
    cat("\nGoodness of fit:\n")
    print(x$fit, digits = max(digits, 7))
  }
  invisible(x)
}


#' Plot a Drifting Markov Model
#'
#' @description Plots the transition probabilities, or the stationary laws of the states,
#'   along the sequence.
#'
#' @param x An object of class \code{dmm}.
#' @param what What to draw: \code{"transition"} (default), one panel for each context (word of
#'   length \code{order}) giving the probabilities of the next state along the sequence, or
#'   \code{"stationary"}, the stationary laws of the states along the sequence.
#' @param contexts Optional contexts (rows of the transition matrices) to draw when
#'   \code{what = "transition"}; by default all of them, at most 16.
#' @param npoints Number of positions at which the curves are evaluated (default 200).
#' @param ... Graphical parameters passed to \code{\link[graphics]{matplot}}, which replace the
#'   default ones (\code{col}, \code{lty}: one value for each state; \code{main}: one title, or one
#'   for each context; \code{ylim}, \code{xlab}, ...).
#' @return Invisibly, a list with the positions and the plotted values (an array
#'   [position, context, state] for \code{what = "transition"}, a matrix [position, state] for
#'   \code{what = "stationary"}).
#' @export
#' @importFrom graphics matplot legend par
#' @seealso \link[drimmR]{transition_matrix}, \link[drimmR]{stationary_law}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' plot(x)
#' plot(x, what = "stationary")
plot.dmm <- function(x, what = c("transition", "stationary"), contexts = NULL,
                     npoints = 200, ...) {
  what <- .check_choice(what, c("transition", "stationary"), "what")
  if (!(.is_count(npoints) && npoints >= 2)) stop("'npoints' must be an integer >= 2")
  positions <- unique(round(seq(0, x$length, length.out = npoints)))
  s <- length(x$states)
  # graphical parameters: those of the user replace the default ones; 'main' may have one
  # value for each context
  dots <- list(...)
  cols <- if (is.null(dots[["col"]])) seq_len(s) else rep_len(dots[["col"]], s)
  ltys <- if (is.null(dots[["lty"]])) rep(1, s) else rep_len(dots[["lty"]], s)
  curves <- function(values, ylim, main, j = 1L) {
    if (!is.null(dots[["main"]])) dots[["main"]] <- rep_len(dots[["main"]], max(j, length(dots[["main"]])))[j]
    args <- utils::modifyList(list(type = "l", xlab = "Position", ylab = "Probability",
                                   ylim = ylim, main = main), dots)
    args[c("col", "lty")] <- list(cols, ltys)
    do.call(matplot, c(list(positions, values), args))
  }

  if (what == "stationary") {
    values <- if (x$order == 0L) {
      matrix(.transition_array(x, positions)[, 1, ], ncol = s)
    } else {
      .stationary_laws(x, positions)
    }
    colnames(values) <- x$states
    curves(values, range(values), "Stationary laws")
    legend("topright", legend = x$states, col = cols, lty = ltys, bty = "n")
    return(invisible(list(positions = positions, values = values)))
  }

  values <- .transition_array(x, positions)
  # order 0: a single "context" (the law of the next state does not depend on the past)
  rows <- if (x$order == 0L) "(none)" else rownames(x$matrices$Pi0)
  dimnames(values) <- list(NULL, rows, x$states)
  if (is.null(contexts)) {
    contexts <- utils::head(rows, 16)
    if (length(rows) > 16) message("Only the 16 first contexts are drawn (argument 'contexts')")
  }
  if (!is.character(contexts) || length(contexts) == 0L || !all(contexts %in% rows))
    stop("'contexts' must be words of length order (rows of the transition matrices)", call. = FALSE)
  nc <- length(contexts)
  ncol <- ceiling(sqrt(nc))
  # the legend (next states) is drawn once, in the top outer margin
  op <- par(mfrow = c(ceiling(nc / ncol), ncol), mar = c(4, 4, 2, 1), oma = c(0, 0, 2, 0))
  on.exit(par(op))
  for (j in seq_along(contexts)) {
    ctx <- contexts[j]
    curves(values[, ctx, ], c(0, max(values[, ctx, ])),
           if (x$order == 0L) "Transition probabilities" else paste("From", ctx), j)
  }
  .outer_legend(x$states, cols, ltys, title = "Next state:")
  invisible(list(positions = positions, values = values[, contexts, , drop = FALSE]))
}


# Horizontal legend in the top outer margin of the current figure
#' @importFrom graphics plot.new
.outer_legend <- function(labels, cols, ltys, title = NULL) {
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("top", legend = labels, col = cols, lty = ltys, horiz = TRUE, bty = "n",
         title = title, title.adj = 0, xpd = NA, inset = 0.005)
}


#' Coefficients and Number of Observations of a Drifting Markov Model
#'
#' @description \code{coef()} gives the points of support \eqn{\Pi_{i/d}}, \eqn{i = 0, \ldots, d},
#'   of the model in a named vector, and \code{nobs()} the number of states of the sequences used
#'   to fit the model (the number \eqn{N} of the BIC, see \link[drimmR]{logLik.dmm}).
#'
#' @param object An object of class \code{dmm}.
#' @param ... Not used.
#' @return \code{coef}: a named numeric vector of length \eqn{(d + 1) s^{k+1}}{(d + 1) s^(k+1)}; the name
#'   \code{"Pi0(a,c)"} is the entry of \eqn{\Pi_0} in the row of the word \code{a} and the column of the
#'   state \code{c}. Each row of a matrix sums to 1: the number of free parameters is given by
#'   \code{print()} and by the attribute \code{df} of \code{logLik()}.
#'   \code{nobs}: an integer; it is an error for a model specified by \link[drimmR]{dmm}, which has no
#'   observations.
#' @importFrom stats coef nobs
#' @name coef.dmm
#' @export
#' @seealso \link[drimmR]{fit_dmm}, \link[drimmR]{transition_matrix}, \link[drimmR]{logLik.dmm}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' head(coef(x))
#' nobs(x)
coef.dmm <- function(object, ...) {
  words <- if (object$order == 0L) "" else rownames(object$matrices$Pi0)
  res <- lapply(names(object$matrices), function(nm) {
    m <- matrix(object$matrices[[nm]], ncol = length(object$states))
    rows <- if (object$order == 0L) "" else paste0(words, ",")
    stats::setNames(c(t(m)), paste0(nm, "(", rep(rows, each = length(object$states)),
                                    object$states, ")"))
  })
  unlist(res)
}

#' @rdname coef.dmm
#' @export
nobs.dmm <- function(object, ...) {
  if (is.null(object$nobs))
    stop("the model has no observations: it was specified by dmm(), not fitted by fit_dmm()", call. = FALSE)
  object$nobs
}
