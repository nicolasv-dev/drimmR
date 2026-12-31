#' Probability of a Word at a Position
#'
#' @description Computes the probability of appearance of a word at a given position of a drifting
#'   Markov model.
#'
#' @details The probability of the word \eqn{w_1 \ldots w_m} starting at position \eqn{p},
#'   \eqn{P(X_p = w_1, \ldots, X_{p+m-1} = w_m)}, is exact: the law of the states preceding the
#'   word is obtained by propagating the initial law of the model with the transition matrices
#'   from the beginning of the sequence (as in \link[drimmR]{state_distribution}). The sum of the
#'   probabilities of a word over the positions is therefore its expected number of occurrences.
#'   The word must end at most at position \eqn{n}. Up to version 1.2.0, the first \eqn{k}
#'   states of the word were drawn from the stationary law of \eqn{\Pi_{p/n}}, an approximation
#'   that is accurate only when the drift is slow.
#'
#' @param word A word, as a character string of states (for example \code{"acg"}, or
#'   \code{"updown"} for the states \code{"up"} and \code{"down"}), or a character vector of such
#'   words.
#' @param pos Starting position \eqn{p} of the word: an integer between 0 and the length \eqn{n} of
#'   the model.
#' @param x An object of class \code{dmm}.
#' @param output_file Optional name of a file where the probabilities are written.
#' @param ... Not used (the former argument \code{ncpu} is ignored, with a warning).
#' @author Victor Mataigne, Alexandre Seiller
#' @return A named numeric vector: the probability of each word at the position \code{pos}.
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
#' @seealso \link[drimmR]{word_probabilities}, \link[drimmR]{words_probabilities},
#'   \link[drimmR]{length_word_probabilities}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' word_probability("aggctga", 4, x)
word_probability <- function(word, pos, x, ...) {
  UseMethod("word_probability", x)
}

#' @rdname word_probability
#' @export
word_probability.dmm <- function(word, pos, x, output_file=NULL, ...) {

  .former_args(list(), ...)

  .check_dmm(x)
  letters_of <- .check_words(word, x)
  if (missing(pos)) stop("'pos' must be given", call. = FALSE)
  .check_pos(pos, x)

  word_proba <- .word_probs_pairs(x, letters_of, rep(pos, length(word)))

  names(word_proba) <- word

  if (!is.null(output_file))
    utils::write.table(data.frame(word_proba), file=output_file, sep=",", col.names= paste0(word, " position = ", pos))


  return(word_proba)
}


#' Probabilities of a Word over a Range of Positions
#'
#' @description Computes the probability of appearance of a word at each position of a frame
#'   of a drifting Markov model.
#'
#' @details The probability of the word \eqn{w_1 \ldots w_m} starting at position \eqn{p},
#'   \eqn{P(X_p = w_1, \ldots, X_{p+m-1} = w_m)}, is exact: the law of the states preceding the
#'   word is obtained by propagating the initial law of the model with the transition matrices
#'   from the beginning of the sequence (as in \link[drimmR]{state_distribution}). The sum of the
#'   probabilities of a word over the positions is therefore its expected number of occurrences.
#'   The word must end at most at position \eqn{n}. Up to version 1.2.0, the first \eqn{k}
#'   states of the word were drawn from the stationary law of \eqn{\Pi_{p/n}}, an approximation
#'   that is accurate only when the drift is slow.
#'
#' @param word A word, as a character string of states (for example \code{"acg"}).
#' @param pos A vector \code{c(start, end)} giving the first and last starting positions.
#' @param x An object of class \code{dmm}.
#' @param output_file Optional name of a file where the table is written.
#' @param plot If \code{TRUE}, the graph of the probabilities against the position is also
#'   returned (default \code{FALSE}).
#' @param ... Not used: an unknown argument is an error.
#' @author Victor Mataigne, Alexandre Seiller
#' @return A list with the elements \code{values}, a data frame with the columns \code{position} and
#'   \code{probability}, and the \pkg{ggplot2} graph if \code{plot = TRUE} (otherwise \code{NULL}).
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
#' @seealso \link[drimmR]{word_probability}, \link[drimmR]{words_probabilities}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' word_probabilities("aggctga", c(100, 300), x, plot = TRUE)
word_probabilities <- function(word, pos, x, ...) {
  UseMethod("word_probabilities", x)
}

#' @rdname word_probabilities
#' @export
word_probabilities.dmm <- function(word, pos, x,  output_file=NULL,plot=FALSE, ...) {

  .former_args(list(), ...)
  proba <- c()

  .check_dmm(x)
  letters_of <- .check_words(word, x)
  if (length(word) != 1L) stop("'word' must be a single word (see words_probabilities() for several words)", call. = FALSE)
  if (missing(pos)) stop("'pos' must be given as c(start, end)", call. = FALSE)
  .check_frame_pos(pos, x)
  .check_flag(plot, "plot")

  proba <- .word_probs_pairs(x, rep(letters_of, length(pos[1]:pos[2])), pos[1]:pos[2])

  word_probabilities <- data.frame(cbind(c(pos[1]:pos[2]),proba))
  colnames(word_probabilities) <- c("position","probability")

  if (!is.null(output_file))
    utils::write.table(word_probabilities, file=output_file, sep=",",col.names= colnames(word_probabilities))


  # probability plot on overall frame

  if(isTRUE(plot)){
  frame <- word_probabilities
  fig <- ggplot2::ggplot(data=frame, ggplot2::aes(x=position, y=probability)) +
  ggplot2::geom_line() + geom_point() + scale_x_continuous(name= "Position",
    breaks = c(pos[1],pos[2])) +
    ggplot2::ggtitle(paste0("Overall frame : \n Probability of the word '",
    word,"' at each position of the frame")) +
    ggplot2::theme_bw()
  }

  return(list(values = word_probabilities, plot = if (isTRUE(plot)) fig))

}

#' Probabilities of Several Words over a Range of Positions
#'
#' @description Computes the probabilities of appearance of several words at each position of a
#'   frame of a drifting Markov model.
#'
#' @details The probability of the word \eqn{w_1 \ldots w_m} starting at position \eqn{p},
#'   \eqn{P(X_p = w_1, \ldots, X_{p+m-1} = w_m)}, is exact: the law of the states preceding the
#'   word is obtained by propagating the initial law of the model with the transition matrices
#'   from the beginning of the sequence (as in \link[drimmR]{state_distribution}). The sum of the
#'   probabilities of a word over the positions is therefore its expected number of occurrences.
#'   The word must end at most at position \eqn{n}. Up to version 1.2.0, the first \eqn{k}
#'   states of the word were drawn from the stationary law of \eqn{\Pi_{p/n}}, an approximation
#'   that is accurate only when the drift is slow.
#'
#' @param words A character vector of words, each one a character string of states.
#' @param pos A vector \code{c(start, end)}, with \code{start < end}, giving the first and last
#'   starting positions.
#' @param x An object of class \code{dmm}.
#' @param output_file Optional name of a file where the table is written.
#' @param plot If \code{TRUE}, the graphs of the probabilities against the position (one for each
#'   word) are also returned (default \code{FALSE}).
#' @param ... Not used: an unknown argument is an error.
#' @author Victor Mataigne, Alexandre Seiller
#' @return A list of two elements: a data frame with the column \code{position} and one column of
#'   probabilities for each word, and \code{plot}, the list of \pkg{ggplot2} graphs if \code{plot = TRUE}
#'   (otherwise \code{NULL}).
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
#' @seealso \link[drimmR]{word_probability}, \link[drimmR]{word_probabilities}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda, 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' words <- c("atcgattc", "taggct", "ggatcgg")
#' words_probabilities(words, pos = c(100, 300), x, plot = TRUE)
words_probabilities <- function(words, pos, x, ...) {
  UseMethod("words_probabilities", x)
}

#' @rdname words_probabilities
#' @export
words_probabilities.dmm <- function(words, pos, x, output_file=NULL, plot=FALSE, ...) {

  .former_args(list(), ...)

  .check_dmm(x)
  letters_of <- .check_words(words, x, "words")
  if (missing(pos)) stop("'pos' must be given as c(start, end)", call. = FALSE)
  .check_frame_pos(pos, x, strict = TRUE)
  .check_flag(plot, "plot")

  probabilities <- matrix(0, nrow=length(pos[1]:pos[2]), ncol=length(words)+1)

  positions <- pos[1]:pos[2]
  probabilities[, 1] <- positions
  probabilities[, -1] <- .word_probs_pairs(x, rep(letters_of, each = length(positions)),
                                           rep(positions, times = length(words)))
  words_probabilities <- data.frame(probabilities)
  colnames(words_probabilities) <- c("position", paste0("probability word '", words, "'"))


  if (!is.null(output_file))
    utils::write.table(words_probabilities, file=output_file, sep=",", col.names=colnames(words_probabilities))

  # probability plot
  if(isTRUE(plot)){
    frame <- data.frame(position = rep(positions, times = length(words)),
                        word = rep(words, each = length(positions)),
                        probability = as.vector(probabilities[, -1]))
    fig <- list()
    for (o in c(1:length(words))){

      fig[[o]] <- ggplot2::ggplot(frame[frame$word == words[o], ], aes(x=position, y=probability)) +
        ggplot2::geom_line() + geom_point() + scale_x_continuous(name= "Position",breaks = c(pos[1],pos[2])) +
        ggplot2::ggtitle(paste0("Overall frame : \n Probability of the word '", words[o],"' at each position of the frame")) +
        ggplot2::theme_bw()
    }
  }
  return(list(values = words_probabilities, plot = if (isTRUE(plot)) fig))

}



#' Probabilities of the Observed Words of a Given Length along a Sequence
#'
#' @description For each index \eqn{i} of a frame of a sequence, computes the probability, under a
#'   drifting Markov model, of the word of length \code{m} observed in the sequence from index
#'   \eqn{i}.
#'
#' @details The probability of the word \eqn{w_1 \ldots w_m} starting at position \eqn{p},
#'   \eqn{P(X_p = w_1, \ldots, X_{p+m-1} = w_m)}, is exact: the law of the states preceding the
#'   word is obtained by propagating the initial law of the model with the transition matrices
#'   from the beginning of the sequence (as in \link[drimmR]{state_distribution}). The sum of the
#'   probabilities of a word over the positions is therefore its expected number of occurrences.
#'   The word must end at most at position \eqn{n}. Up to version 1.2.0, the first \eqn{k}
#'   states of the word were drawn from the stationary law of \eqn{\Pi_{p/n}}, an approximation
#'   that is accurate only when the drift is slow.
#'
#'   The element \code{sequence[i]} is the state \eqn{X_{i-1}}: the word observed from index
#'   \eqn{i} starts at position \eqn{i - 1} of the model.
#'
#' @param m Length of the words (positive integer).
#' @param sequence A character vector of states.
#' @param pos A vector \code{c(start, end)}, with \code{start < end}, of indices of
#'   \code{sequence} (1 for its first element).
#' @param x An object of class \code{dmm}.
#' @param output_file Optional name of a file where the table is written.
#' @param plot If \code{TRUE}, the graphs of the probabilities against the position are also
#'   returned: one for all the words, then one for each last state of the words (default
#'   \code{FALSE}).
#' @param ... Not used: an unknown argument is an error.
#' @author Victor Mataigne, Alexandre Seiller
#' @return A list with the elements \code{values}, a data frame with the columns \code{position}, \code{word} and
#'   \code{probability}, and \code{plot}, the list of \pkg{ggplot2} graphs if \code{plot = TRUE} (otherwise
#'   \code{NULL}).
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
#' @seealso \link[drimmR]{word_probability}, \link[drimmR]{words_probabilities}
#' @examples
#' data(lambda, package = "drimmR")
#' x <- fit_dmm(lambda[1:1000], 1, 1, c("a", "c", "g", "t"), init_estim = "freq")
#' length_word_probabilities(2, lambda, c(1, 998), x, plot = TRUE)
length_word_probabilities <- function(m, sequence, pos, x, ...) {
  UseMethod("length_word_probabilities", x)
}

#' @rdname length_word_probabilities
#' @export
length_word_probabilities.dmm <- function(m, sequence, pos, x, output_file=NULL, plot=FALSE, ...) {

  .former_args(list(), ...)


  .check_dmm(x)
  if (!(.is_count(m) && m >= 1)) stop("'m' (length of the words) must be a positive integer", call. = FALSE)
  if (!is.character(sequence) || length(sequence) < m)
    stop("'sequence' must be a character vector of states, of length at least 'm'", call. = FALSE)
  if (!all(sequence %in% x$states)) stop("'sequence' contains states that are not in the model", call. = FALSE)
  if (missing(pos)) stop("'pos' must be given as c(start, end)", call. = FALSE)
  # pos are indices in 'sequence' (1 = first letter): the word starting at sequence[i]
  # starts at position i - 1 of the model
  .check_frame_pos(pos, x, lo = 1L, hi = min(length(sequence) - m + 1L, x$length - m + 2L), strict = TRUE)
  .check_flag(plot, "plot")

  positions <- pos[1]:pos[2]

  # probabilities computation
  letters_of <- lapply(positions, function(i) sequence[i:(i+m-1)])
  words <- vapply(letters_of, paste, character(1), collapse="")
  probabilities <- data.frame(position = positions, word = words,
                              # sequence[i] is X_{i-1}: the word starts at position i - 1 of the model
                              probability = .word_probs_pairs(x, letters_of, positions - 1L),
                              row.names = positions)

  ##################### output file

  if (!is.null(output_file))
    utils::write.table(probabilities, file=output_file, sep=",", col.names=colnames(probabilities))


  ##################### display figure plots

  if(isTRUE(plot)){
    frame <- probabilities
    frame$position = as.numeric(frame$position)
    frame$probability = as.numeric(frame$probability)

    # probability plot on overall frame
    fig1 <- ggplot2::ggplot(data=frame, ggplot2::aes(x=position, y=probability)) +
      ggplot2::geom_line() + geom_point() +
      ggplot2::ggtitle("Overall frame : \n Probability of appearance of observed words along the sequence") +
      ggplot2::theme_bw()

    # probability plot by ending letter

    frame <- cbind(frame, vapply(letters_of, function(l) l[m], character(1)))
    colnames(frame)[4] <-"last"
    fig2 <- list()
    for (o in c(1:length(x$states))){

      fig2[[o]] <- ggplot(frame[frame$last == x$states[o], ], aes(x=position, y=as.numeric(probability), group=word,colour=word)) +
        geom_line() + geom_point() + theme_bw() + theme(panel.spacing.y=unit(1,"cm")) +
        guides(shape=guide_legend(title=NULL, override.aes = list(alpha = 1))) + scale_x_continuous(name= "Position",breaks = c(pos[1],pos[2])) +
        theme(axis.title.x = element_text(size=10, face="bold"), legend.title =element_text(size=10, face="bold" ), axis.text =element_text(size=10, face="bold" ),legend.text=element_text(size=10)) +
        facet_wrap(.~word, scales = "free_y") + labs(x = "Position", y = "Probability",title=paste0("Words ending with '",x$states[o],"'")) +
        theme(title=element_text(size=15,face="bold"))
    }
    fig <-  append(list(fig1),fig2)

  }

  return(list(values = probabilities, plot = if (isTRUE(plot)) fig))

}

