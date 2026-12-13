#' Deprecated Functions of drimmR
#'
#' @description These functions still work but give a deprecation warning. Use instead the
#'   methods of the generic functions of \pkg{stats} (see \link[drimmR]{logLik.dmm}):
#'   \itemize{
#'   \item \code{loglik(x, sequences)}: use \code{logLik(x, sequences)};
#'   \item \code{aic(x, sequences)}: use \code{AIC(x, sequences)};
#'   \item \code{bic(x, sequences)}: use \code{BIC(x, sequences)}.
#'   }
#'   Unlike the new methods, which sum over the sequences, the deprecated functions return one
#'   value for each sequence.
#'
#' @param x An object of class \code{dmm}.
#' @param sequences A character vector (one sequence) or a list of character vectors (several
#'   sequences).
#' @param ncpu Kept for compatibility; the computation is sequential.
#' @author Annthomy Gilles, Victor Mataigne, Alexandre Seiller
#' @return A list with one value for each sequence: log-likelihood, AIC or BIC.
#' @seealso \link[drimmR]{logLik.dmm}
#' @name drimmR-deprecated
#' @rdname drimmR-deprecated
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
loglik <- function(x, sequences, ncpu=2) {
  UseMethod("loglik", x)
}



#' @rdname drimmR-deprecated
#' @export
aic <- function(x, sequences, ncpu=2) {
  UseMethod("aic", x)
}



#' @rdname drimmR-deprecated
#' @export
bic <- function(x, sequences, ncpu=2) {
  UseMethod("bic", x)
}






## Transition Matrices and Steady State
## =====================================================

#' Transition Matrix of a Drifting Markov Model at a Position
#'
#' @description Computes the transition matrix \eqn{\Pi_{t/n}} of a drifting Markov model at a
#'   position \eqn{t}.
#'
#' @details Negative probabilities, which the least squares estimator may give for high orders
#'   and degrees, are set to 0 and the rows are normalized.
#'
#' @param x An object of class \code{dmm}.
#' @param pos Position \eqn{t}: an integer between 0 and the length \eqn{n} of the model.
#' @author Victor Mataigne, Alexandre Seiller
#' @return A matrix with \eqn{s^k} rows (the words of length \eqn{k}) and \eqn{s} columns (the
#'   states).
#' @export
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{getStationaryLaw}, \link[drimmR]{plot.dmm}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fitdmm(lambda, 1, 1, c("a", "c", "g", "t"), init.estim = "freq")
#' getTransitionMatrix(x, pos = 10)
getTransitionMatrix <- function(x, pos) {
  UseMethod("getTransitionMatrix", x)
}



## Stationary laws
## =====================================================

#' Stationary Law of a Drifting Markov Model
#'
#' @description Computes the stationary law of the transition matrix \eqn{\Pi_{t/n}} at a position
#'   \eqn{t}, or at every position.
#'
#' @details The stationary law \eqn{\mu_t} at position \eqn{t} is the solution of
#'   \eqn{\mu_t \Pi_{t/n} = \mu_t}. For order \eqn{k > 1}, it is computed on the words of length
#'   \eqn{k}, and the law of the states is its marginal on the last state of the word.
#'
#' @param x An object of class \code{dmm}.
#' @param pos Position \eqn{t}: an integer between 0 and the length \eqn{n} of the model. Not used
#'   if \code{all.pos = TRUE}.
#' @param all.pos If \code{FALSE} (default), the stationary law at the position \code{pos}; if
#'   \code{TRUE}, the stationary laws at all the positions from 0 to \eqn{n}.
#' @param internal For internal use only (the meaning of \code{TRUE} may change without notice):
#'   with \code{TRUE}, the stationary law of the words of length \eqn{k} instead of that of the
#'   states.
#' @param ncpu Kept for compatibility; the computation is sequential.
#' @author Alexandre Seiller
#' @return With \code{all.pos = FALSE}, a named vector giving the stationary law of the states at
#'   the position \code{pos}; with \code{all.pos = TRUE}, a matrix giving it at each position from 0
#'   to \eqn{n} (one row for each position). For order 0, the law of the state at each position.
#' @export
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{stationary_distributions}, \link[drimmR]{getDistribution},
#'   \link[drimmR]{getTransitionMatrix}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fitdmm(lambda, 1, 1, c("a", "c", "g", "t"), init.estim = "freq")
#' getStationaryLaw(x, pos = 10)
getStationaryLaw <- function(x, pos, all.pos=FALSE, internal=FALSE, ncpu=2) {
  UseMethod("getStationaryLaw", x)
}



## Distributions
## =====================================================

#' Distribution of a Drifting Markov Model at a Position
#'
#' @description Computes the law of the state at a position \eqn{l} of a drifting Markov model,
#'   starting from its initial law, or at every position.
#'
#' @details For order \eqn{k}, the law of the word of length \eqn{k} ending at position
#'   \eqn{l \ge k} is \eqn{\mu_l = \mu_0 \prod_{t=k}^{l} \Pi_{t/n}}, where \eqn{\mu_0} is the
#'   initial law of the first \eqn{k} states and the \eqn{\Pi_{t/n}} are written on the words of
#'   length \eqn{k}.
#'
#' @param x An object of class \code{dmm}.
#' @param pos Position \eqn{l}: an integer between the order \eqn{k} and the length \eqn{n} of the
#'   model. Not used if \code{all.pos = TRUE}.
#' @param all.pos If \code{FALSE} (default), the law at the position \code{pos}; if \code{TRUE},
#'   the law of the state at all the positions from \eqn{k} to \eqn{n}.
#' @param internal For internal use only (the meaning of \code{TRUE} may change without notice):
#'   with \code{TRUE}, only the product of the transition matrices from position \eqn{k} to
#'   \code{pos}, without the initial law.
#' @param ncpu Kept for compatibility; the computation is sequential.
#' @author Alexandre Seiller
#' @return With \code{all.pos = FALSE}, a one-row matrix giving the law of the state (order 1) or
#'   of the word of length \eqn{k} ending at \code{pos} (order \eqn{k > 1}). With
#'   \code{all.pos = TRUE}, a matrix giving the law of the state at each position from \eqn{k} to
#'   \eqn{n} (one row for each position).
#' @export
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{distributions}, \link[drimmR]{getStationaryLaw},
#'   \link[drimmR]{getTransitionMatrix}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fitdmm(lambda, 1, 1, c("a", "c", "g", "t"), init.estim = "freq")
#' getDistribution(x, pos = 10)
getDistribution <- function(x, pos, all.pos=FALSE, internal=FALSE, ncpu=2) {
  UseMethod("getDistribution", x)
}

