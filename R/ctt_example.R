#' Synthetic Multiscale Item-Response Data
#'
#' A synthetic dataset containing ordinal responses to 18 items organized
#' into three correlated subscales, together with two demographic variables.
#' The dataset was designed for examples, tests, and demonstrations of the
#' functions included in CTTtools.
#'
#' Scale A contains six items with five response options and an approximate
#' Cronbach's alpha of .80. Scale B contains five items with four response
#' options and an approximate alpha of .70. Scale C contains seven items with
#' three response options and an approximate alpha of .65.
#'
#' The correlations among the corresponding sum scores are approximately
#' .70 between scales A and B, .70 between scales A and C, and .30 between
#' scales B and C.
#' The dataset also contains a posttest administration of Scale A. The pretest
#' and posttest sum scores correlate approximately .60, while the cross-time
#' item correlations range approximately from .22 to .38.
#'
#' @format A data frame with 500 rows and 21 variables:
#' \describe{
#'   \item{id}{Integer participant identifier.}
#'   \item{A1-A6}{Ordinal items from Scale A, with values from 1 to 5.}
#'   \item{A1b-A6b}{Ordinal posttest items corresponding to A1-A6, with values from 1 to 5.}
#'   \item{B1-B5}{Ordinal items from Scale B, with values from 1 to 4.}
#'   \item{C1-C7}{Ordinal items from Scale C, with values from 1 to 3.}
#'   \item{sexo}{Factor with two randomly generated categories.}
#'   \item{edad}{Numeric age variable ranging from 18 to 40 years.}
#' }
#'
#' @details
#' All observations are synthetic and do not represent real participants.
#' The dataset is intended exclusively for software demonstration,
#' documentation, testing, and psychometric examples.
#'
#' @source Synthetic data generated for CTTtools.
#'
#' @examples
#' data(ctt_example)
#'
#' items_A <- ctt_example[paste0("A", 1:6)]
#' items_B <- ctt_example[paste0("B", 1:5)]
#' items_C <- ctt_example[paste0("C", 1:7)]
#'
#' scores <- data.frame(
#'   A = rowSums(items_A),
#'   B = rowSums(items_B),
#'   C = rowSums(items_C)
#' )
#'
#' cor(scores)
"ctt_example"
