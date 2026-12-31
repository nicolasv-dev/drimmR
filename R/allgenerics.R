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
#' @param ... Not used by the method for the class \code{dmm}: an unknown argument is an error.
#' @author Victor Mataigne, Alexandre Seiller
#' @return A matrix with \eqn{s^k} rows (the words of length \eqn{k}) and \eqn{s} columns (the
#'   states).
#' @export
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{fit_dmm}, \link[drimmR]{stationary_law}, \link[drimmR]{plot.dmm}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' transition_matrix(x, pos = 10)
transition_matrix <- function(x, pos, ...) {
  UseMethod("transition_matrix", x)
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
#'   if \code{all_pos = TRUE}.
#' @param all_pos If \code{FALSE} (default), the stationary law at the position \code{pos}; if
#'   \code{TRUE}, the stationary laws at all the positions from 0 to \eqn{n}.
#' @param words If \code{TRUE}, the stationary law of the words of length \eqn{k} instead of that
#'   of the states (default \code{FALSE}). Without effect for the orders 0 and 1.
#' @param ... Arguments of the method. The former names \code{all.pos} and \code{internal} of
#'   \code{all_pos} and \code{words} are still accepted, and the former argument \code{ncpu} is
#'   ignored, with a warning.
#' @author Alexandre Seiller
#' @return With \code{all_pos = FALSE}, a named vector giving the stationary law of the states (or
#'   words) at the position \code{pos}; with \code{all_pos = TRUE}, a matrix giving it at each position from 0
#'   to \eqn{n} (one row for each position). For order 0, the law of the state at each position.
#' @export
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{stationary_distributions}, \link[drimmR]{state_distribution},
#'   \link[drimmR]{transition_matrix}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' stationary_law(x, pos = 10)
stationary_law <- function(x, pos, ...) {
  UseMethod("stationary_law", x)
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
#'   length \eqn{k}. The law of the state \eqn{X_l} is its marginal on the last state of the word.
#'   Up to version 1.2.0, the law of the word was returned for \eqn{k > 1} when
#'   \code{all_pos = FALSE}: use \code{words = TRUE}.
#'
#' @param x An object of class \code{dmm}.
#' @param pos Position \eqn{l}: an integer between the order \eqn{k} and the length \eqn{n} of the
#'   model. Not used if \code{all_pos = TRUE}.
#' @param all_pos If \code{FALSE} (default), the law at the position \code{pos}; if \code{TRUE},
#'   the law of the state at all the positions from \eqn{k} to \eqn{n}.
#' @param words If \code{TRUE}, the law of the word of length \eqn{k} ending at the position
#'   instead of that of the state (default \code{FALSE}). Without effect for the orders 0 and 1.
#' @param ... Arguments of the method. The former name \code{all.pos} of \code{all_pos} is still
#'   accepted, and the former argument \code{ncpu} is ignored, with a warning.
#' @author Alexandre Seiller
#' @return A matrix giving the law of the state (or of the word), with one row for each position:
#'   the position \code{pos}, or all the positions from \eqn{k} to \eqn{n} if
#'   \code{all_pos = TRUE}, and one column for each state (or word).
#' @export
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{distributions}, \link[drimmR]{stationary_law},
#'   \link[drimmR]{transition_matrix}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' state_distribution(x, pos = 10)
state_distribution <- function(x, pos, ...) {
  UseMethod("state_distribution", x)
}

