## Former names of functions, kept as aliases for compatibility with versions < 1.2.1
## (this file is collated last, after the definitions of the functions)
## =====================================================================

#' @rdname fit_dmm
#' @details \code{fitdmm()} is the former name of \code{fit_dmm()}, kept as an alias for
#'   compatibility with the versions of \pkg{drimmR} before 1.2.1.
#' @export
fitdmm <- fit_dmm

#' @rdname transition_matrix
#' @details \code{getTransitionMatrix()} is the former name of \code{transition_matrix()},
#'   kept as an alias for compatibility with the versions of \pkg{drimmR} before 1.2.1.
#' @export
getTransitionMatrix <- transition_matrix

#' @rdname stationary_law
#' @details \code{getStationaryLaw()} is the former name of \code{stationary_law()}, kept as
#'   an alias for compatibility with the versions of \pkg{drimmR} before 1.2.1.
#' @export
getStationaryLaw <- stationary_law

#' @rdname state_distribution
#' @details \code{getDistribution()} is the former name of \code{state_distribution()}, kept
#'   as an alias for compatibility with the versions of \pkg{drimmR} before 1.2.1.
#' @export
getDistribution <- state_distribution

#' @rdname length_word_probabilities
#' @details \code{lengthWord_probabilities()} is the former name of
#'   \code{length_word_probabilities()}, kept as an alias for compatibility with the versions
#'   of \pkg{drimmR} before 1.2.1.
#' @export
lengthWord_probabilities <- length_word_probabilities

#' @rdname failure_rate
#' @details \code{failureRate()} is the former name of \code{failure_rate()}, kept for
#'   compatibility with the versions of \pkg{drimmR} before 1.2.1. It is also the name of the
#'   generic function of \pkg{smmR}: it is a generic function here too, so that both packages can
#'   be attached in any order.
#' @export
failureRate <- function(x, ...) {
  UseMethod("failureRate", x)
}

#' @rdname failure_rate
#' @export
#' @rawNamespace S3method(smmR::failureRate, dmm)
failureRate.dmm <- failure_rate.dmm
