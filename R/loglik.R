## Log-likelihood and information criteria through the generic functions of stats
## =====================================================================

#' Log-Likelihood and Information Criteria of a Drifting Markov Model
#'
#' @description Methods of the generic functions \code{logLik}, \code{AIC} and \code{BIC} of the
#'   package \pkg{stats}: log-likelihood, AIC and BIC of sequences under the
#'   model \code{object} (training, new or simulated sequences). The log-likelihood of a sequence
#'   \eqn{X_0, \ldots, X_{L-1}} is
#'   \deqn{\log \mu(X_0 \ldots X_{k-1}) + \sum_{t=k}^{L-1} \log \Pi_{t/n}(X_{t-k} \ldots X_{t-1}, X_t),}{log mu(X_0 ... X_{k-1}) + sum_{t=k}^{L-1} log Pi_{t/n}(X_{t-k} ... X_{t-1}, X_t),}
#'   where \eqn{\mu} is the initial law of the model; for several sequences, the log-likelihoods
#'   are summed. \eqn{AIC = -2 \ell + 2 p}{AIC = -2 l + 2 p} and \eqn{BIC = -2 \ell + p \log(N)}{BIC = -2 l + p log(N)}, where \eqn{\ell}{l} is the log-likelihood, \eqn{p} is the
#'   number of free parameters of the model and \eqn{N} the number of states of the sequences.
#'   The transition matrices are estimated by least squares, not by maximum likelihood: AIC and
#'   BIC are computed with the log-likelihood of the least squares estimator.
#'
#'   The position \eqn{t/n} of the transitions follows the fit (see \link[drimmR]{fit_dmm}): with
#'   \code{positions = "absolute"}, \eqn{n} is the length of the model and the sequences have at most
#'   \eqn{n + 1} states; with \code{positions = "relative"}, each sequence is normalized by its own
#'   length; for a model fitted with one \code{model_length} per sequence, the sequences must be
#'   those used for the fit, in the same order.
#'
#'   These methods replace the functions \code{loglik}, \code{aic} and \code{bic}, which are
#'   deprecated.
#'
#' @param object An object of class \code{dmm}.
#' @param sequences A character vector (one sequence) or a list of character vectors (several
#'   sequences).
#' @param ... For \code{AIC} and \code{BIC}: \code{sequences} (by name or as the second argument).
#' @param k Penalty per parameter of the AIC (default 2).
#' @return \code{logLik}: an object of class \code{"logLik"} with attributes \code{df},
#'   \code{nobs} and \code{by.sequence} (one value per sequence). \code{AIC}, \code{BIC}: a number.
#' @importFrom stats logLik AIC BIC
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{fit_dmm}
#' @name logLik.dmm
#' @rdname drimmR-logLik
#' @export
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' logLik(x, lambda)
#' AIC(x, lambda)
#' BIC(x, sequences = lambda)
#' y <- simulate(x, seed = 1)
#' attr(logLik(x, list(lambda, y)), "by.sequence")
logLik.dmm <- function(object, sequences, ...) {
  if (missing(sequences)) stop("'sequences' must be given: the log-likelihood is computed for sequences")
  sequences <- .check_sequences(sequences)
  ll <- unlist(.loglik_dmm(object, sequences))
  structure(sum(ll), df = .nb_param(object), nobs = sum(lengths(sequences)),
            by.sequence = ll, class = "logLik")
}

#' @rdname drimmR-logLik
#' @export
AIC.dmm <- function(object, ..., k = 2) {
  if (!(is.numeric(k) && length(k) == 1L && is.finite(k))) stop("'k' must be a single number", call. = FALSE)
  ll <- logLik(object, ...)
  -2 * as.numeric(ll) + k * attr(ll, "df")
}

#' @rdname drimmR-logLik
#' @export
BIC.dmm <- function(object, ...) {
  ll <- logLik(object, ...)
  -2 * as.numeric(ll) + log(attr(ll, "nobs")) * attr(ll, "df")
}
