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
#' @format A data frame with 27 variables:
#' \describe{
#'   \item{id}{Participant identifier.}
#'   \item{A1}{Scale A item 1}
#'   \item{A2}{Scale A item 2}
#'   \item{A3}{Scale A item 3}
#'   \item{A4}{Scale A item 4}
#'   \item{A5}{Scale A item 5}
#'   \item{A6}{Scale A item 6}
#'   \item{A1b}{Scale Ab posttest item 1}
#'   \item{A2b}{Scale Ab posttest item 2}
#'   \item{A3b}{Scale Ab posttest item 3}
#'   \item{A4b}{Scale Ab posttest item 4}
#'   \item{A5b}{Scale Ab posttest item 5}
#'   \item{A6b}{Scale Ab posttest item 6}
#'   \item{B1}{Scale B item 1}
#'   \item{B2}{Scale B item 2}
#'   \item{B3}{Scale B item 3}
#'   \item{B4}{Scale B item 4}
#'   \item{B5}{Scale B item 5}
#'   \item{C1}{Scale C item 1}
#'   \item{C2}{Scale C item 2}
#'   \item{C3}{Scale C item 3}
#'   \item{C4}{Scale C item 4}
#'   \item{C5}{Scale C item 5}
#'   \item{C6}{Scale C item 6}
#'   \item{C7}{Scale C item 7}
#'   \item{sexo}{Factor}
#'   \item{edad}{Age in years}
#'   }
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
