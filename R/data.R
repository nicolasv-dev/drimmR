#' Genome of the Bacteriophage Lambda
#'
#' Complete DNA sequence of the bacteriophage lambda (48,502 nucleotides).
#'
#' @name lambda
#' @docType data
#'
#' @usage data(lambda)
#'
#' @format A character vector of length 48,502, whose elements are the nucleotides
#'   \code{"a"}, \code{"c"}, \code{"g"} and \code{"t"}.
#'
#' @source GenBank accession number J02459.1 (Enterobacteria phage lambda, complete genome,
#'   identical to the RefSeq record NC_001416.1), \url{https://www.ncbi.nlm.nih.gov/nuccore/J02459}.
#'   The sequence of the package differs from this record at 4 positions (37589 c > t,
#'   37742 c > t, 43082 g > a and 45352 g > a), probably taken from an earlier version of the
#'   sequence; they are kept so that published results remain reproducible. The script
#'   \code{data-raw/lambda.R} of the source repository builds the data from GenBank.
#'
#' @references Sanger, F., Coulson, A. R., Hong, G. F., Hill, D. F. and Petersen, G. B. (1982).
#'   Nucleotide sequence of bacteriophage lambda DNA. \emph{Journal of Molecular Biology},
#'   162(4), 729--773. \doi{10.1016/0022-2836(82)90546-0}
#'
#' @keywords datasets
#'
#'
#' @examples
#' data(lambda)
NULL
