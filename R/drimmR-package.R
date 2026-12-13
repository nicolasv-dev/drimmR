## drimmR-package
## =====================================================================

#' drimmR: Estimation, Simulation and Reliability of Drifting Markov Models
#'
#' @description Estimation, simulation and exact computation of reliability measures of drifting
#'   Markov models (DMMs). These non-homogeneous Markov chains have a transition matrix that is a
#'   linear (or polynomial) function of the position, defined by two (or several) Markov
#'   transition matrices. The models can be estimated from one or several sequences, complete or
#'   incomplete, of equal or different lengths. The probabilities of appearance of words along a
#'   sequence are also computed.
#'
#' @details The main functions are \link[drimmR]{fit_dmm} (estimation), \link[drimmR]{dmm}
#'   (specification), \code{\link[drimmR]{simulate.dmm}} (simulation),
#'   \code{\link[drimmR]{logLik.dmm}} (log-likelihood, AIC and BIC), \link[drimmR]{reliability},
#'   \link[drimmR]{availability}, \link[drimmR]{maintainability} and \link[drimmR]{failure_rate}
#'   (reliability measures), and \link[drimmR]{word_probability} (probabilities of words). Objects
#'   of class \code{dmm} have \code{print()}, \code{summary()} and \code{plot()} methods.
#'
#' @references
#' \insertRef{Ver08}{drimmR}
#'
#' \insertRef{BaVe2018}{drimmR}
"_PACKAGE"
