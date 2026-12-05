## Log-likelihood and information criteria through the generic functions of stats
## =====================================================================

#' Log-likelihood and information criteria of a drifting Markov model
#'
#' @description Methods of the generic functions \code{logLik}, \code{AIC} and \code{BIC} of the
#'   package \pkg{stats}, as in \pkg{smmR}: log-likelihood, AIC and BIC of any sequences under the
#'   model \code{object} (training, new or simulated sequences). The log-likelihood of a sequence
#'   \eqn{X_0, \ldots, X_{L-1}} is
#'   \deqn{\log \mu(X_0 \cdots X_{k-1}) + \sum_{t=k}^{L-1} \log \Pi_{t/n}(X_{t-k} \cdots X_{t-1}, X_t),}
#'   where \eqn{\mu} is the initial law of the model; for several sequences, the log-likelihoods
#'   are summed. \eqn{AIC = -2 \ell + 2 p} and \eqn{BIC = -2 \ell + p \log(N)}, where \eqn{p} is the
#'   number of free parameters of the model and \eqn{N} the number of states of the sequences.
#'   These methods replace the functions \code{loglik}, \code{aic} and \code{bic}, which are
#'   deprecated.
#'
#' @param object An object of class \code{dmm}.
#' @param sequences A character vector or a list of character vectors.
#' @param ... For \code{AIC} and \code{BIC}: \code{sequences} (by name or as the second argument).
#' @param k Penalty per parameter of \code{AIC} (default 2).
#' @return \code{logLik}: an object of class \code{"logLik"} with attributes \code{df},
#'   \code{nobs} and \code{by.sequence} (one value per sequence). \code{AIC}, \code{BIC}: a number.
#' @importFrom stats logLik AIC BIC
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{fitdmm}
#' @name logLik.dmm
#' @rdname drimmR-logLik
#' @export
#' @examples
#' data(lambda, package = "drimmR")
#' dmm <- fitdmm(lambda, 1, 1, c('a','c','g','t'), init.estim = "freq", fit.method = "sum")
#' logLik(dmm, lambda)
#' AIC(dmm, lambda)
#' BIC(dmm, sequences = lambda)
#' x <- simulate(dmm, seed = 1)
#' attr(logLik(dmm, list(lambda, x)), "by.sequence")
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
  ll <- logLik(object, ...)
  -2 * as.numeric(ll) + k * attr(ll, "df")
}

#' @rdname drimmR-logLik
#' @export
BIC.dmm <- function(object, ...) {
  ll <- logLik(object, ...)
  -2 * as.numeric(ll) + log(attr(ll, "nobs")) * attr(ll, "df")
}
