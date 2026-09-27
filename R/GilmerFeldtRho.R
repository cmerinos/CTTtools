#' Gilmer–Feldt Congeneric Reliability Coefficient, and Bootstrap Confidence Intervals
#'
#' @description
#' Computes the classical congeneric reliability coefficient proposed by
#' Gilmer and Feldt (1983), and estimates its confidence interval using
#' nonparametric case–resampling bootstrap.
#'
#' This function provides a unified, simple interface for obtaining
#' reliability estimates and bootstrap intervals for congeneric measures,
#' following modern recommendations for reliability assessment
#' (see Cho, 2016, 2021, 2024).
#'
#' @usage
#' GilmerFeldtRho(x, group = NULL, B = 2000,
#'               conf.level = 0.95,
#'               type = c("perc", "basic", "bca"),
#'               nd = 3)
#'
#' @param x A data frame or matrix of item responses (persons × items).
#' @param group Optional vector indicating group membership. If provided,
#'   the function returns results for the total sample and for each group.
#' @param B Number of bootstrap resamples. Defaults to 2000.
#' @param conf.level Confidence level for the interval. Defaults to 0.95.
#' @param type Type of bootstrap CI: \code{"perc"}, \code{"basic"}, or \code{"bca"}.
#' @param nd Number of decimal places used to round the output.
#'
#' @details
#' The Gilmer–Feldt coefficient is a classical reliability estimator suited
#' for congeneric tests, where items measure the same construct but do not
#' necessarily have equal loadings.
#'
#' Because the sampling distribution of congeneric reliability estimators
#' is often asymmetric, bootstrap resampling is recommended for interval
#' estimation (Cho, 2016; 2021; 2024).
#'
#' The function returns either:
#' \itemize{
#'   \item A data frame (if \code{group = NULL}), or
#'   \item A list with:
#'     \itemize{
#'       \item \code{Total}: reliability and CI for the whole sample
#'       \item \code{by.group}: reliability and CI for each group
#'     }
#' }
#'
#' @return A data frame or a list containing \code{Total} and \code{by.group}.
#'
#' @references
#' Gilmer, J. S., & Feldt, L. S. (1983). Reliability estimation for a test
#' with parts of unknown lengths. \emph{Psychometrika, 48}(1), 99–111.
#'
#' Cho, E. (2016). Making reliability reliable: A systematic approach to reliability coefficients.
#' \emph{Organizational Research Methods, 19}(4), 651–682.
#'
#' Cho, E. (2021). Neither Cronbach's Alpha nor McDonald's Omega:
#' A commentary on Sijtsma and Pfadt. \emph{Psychometrika, 86}(4), 877–886.
#'
#' Cho, E. (2024). The accuracy of reliability coefficients: A reanalysis of existing simulations.
#' \emph{Psychological Methods, 29}(2), 331–349.
#'
#' @seealso
#' \code{\link{Feldtci}}, \code{\link{Cronbachci}}
#'
#' @examples
#' \donttest{
#' GilmerFeldtRho(x = mydata[, 1:5], B = 500)
#' GilmerFeldtRho(x = mydata[, 1:5], group = mydata$sex)
#' }
#'
#' @export
GilmerFeldtRho <- function(x,
                          group = NULL,
                          B = 2000,
                          conf.level = 0.95,
                          type = c("perc", "basic", "bca"),
                          nd = 3) {

  type <- match.arg(type)
  x <- as.data.frame(x)

  # ---- GF coefficient
  GFcoef <- function(x) {
    x <- as.matrix(x)
    m <- stats::cov(x, use = "pairwise.complete.obs")
    k <- nrow(m)
    total <- sum(m)
    nondiag <- rowSums(m) - diag(m)
    key_row <- m[order(nondiag)[k], ]
    max_nd  <- max(nondiag)
    D <- ifelse(nondiag == max_nd,
                1,
                (nondiag - key_row) / (max_nd - key_row))
    W <- sum(D^2)
    Q <- (sum(D))^2
    (Q / (Q - W)) * (sum(nondiag) / total)
  }

  # ---- Bootstrap engine
  boot_one_group <- function(x) {

    stat_fun <- function(data, idx) GFcoef(data[idx, , drop = FALSE])

    bt <- boot::boot(data = x, statistic = stat_fun, R = B)
    theta <- bt$t0
    ci    <- boot::boot.ci(bt, conf = conf.level, type = type)

    if (type == "perc") {
      lwr <- ci$percent[4]
      upr <- ci$percent[5]
    } else if (type == "basic") {
      lwr <- ci$basic[4]
      upr <- ci$basic[5]
    } else {
      lwr <- ci$bca[4]
      upr <- ci$bca[5]
    }

    data.frame(
      N      = nrow(x),
      coef   = theta,
      lwr.ci = lwr,
      upr.ci = upr
    )
  }

  # =====================================================
  # CASE 1: NO GROUP
  # =====================================================
  if (is.null(group)) {

    out <- boot_one_group(x)

    # redondear antes de retornar
    out[, c("coef","lwr.ci","upr.ci")] <-
      round(out[, c("coef","lwr.ci","upr.ci")], nd)

    return(out)
  }

  # =====================================================
  # CASE 2: WITH GROUP
  # =====================================================

  if (length(group) != nrow(x)) {
    stop("'group' must have same length as rows of x.")
  }

  group <- factor(group)
  levs <- levels(group)

  # --- Total
  Total <- boot_one_group(x)
  Total[, c("coef","lwr.ci","upr.ci")] <-
    round(Total[, c("coef","lwr.ci","upr.ci")], nd)

  # --- By group
  by.group <- data.frame(
    group  = levs,
    N      = NA_real_,
    coef   = NA_real_,
    lwr.ci = NA_real_,
    upr.ci = NA_real_
  )

  for (i in seq_along(levs)) {
    idx <- which(group == levs[i])
    temp <- boot_one_group(x[idx, , drop = FALSE])
    temp[, c("coef","lwr.ci","upr.ci")] <-
      round(temp[, c("coef","lwr.ci","upr.ci")], nd)

    by.group$N[i]      <- temp$N
    by.group$coef[i]   <- temp$coef
    by.group$lwr.ci[i] <- temp$lwr.ci
    by.group$upr.ci[i] <- temp$upr.ci
  }

  return(list(
    Total = Total,
    by.group = by.group
  ))
}
