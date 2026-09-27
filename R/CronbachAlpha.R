#' Bootstrap Confidence Intervals for Cronbach's Alpha
#'
#' @description
#' Computes Cronbach's alpha and estimates its confidence interval using
#' nonparametric bootstrap resampling.
#'
#' Bootstrap estimation of the confidence interval is recommended because
#' alpha's sampling distribution can deviate substantially from normality,
#' especially in congeneric measurement conditions (Cho, 2016, 2021, 2024).
#'
#' @usage
#' CronbachAlpha(x, group = NULL, B = 2000,
#'            conf.level = 0.95,
#'            type = c("perc", "basic", "bca"),
#'            nd = 3)
#'
#' @param x A data frame or matrix of item responses (persons x items).
#' @param group Optional grouping vector (factor, character, or numeric).
#'   If provided, separate results for each group are computed in addition
#'   to the total sample.
#' @param B Number of bootstrap resamples. Defaults to 2000.
#' @param conf.level Confidence level for the interval. Defaults to 0.95.
#' @param type Type of bootstrap confidence interval: \code{"perc"},
#'   \code{"basic"}, or \code{"bca"}.
#' @param nd Number of decimal places to round the results.
#'
#' @details
#' Cronbach's alpha assumes tau–equivalence, but it is routinely applied in
#' congeneric scenarios. Bootstrap resampling provides more accurate interval
#' estimates under such violations.
#'
#' Output is either a single data frame (if \code{group = NULL}) or a list
#' containing:
#' \itemize{
#'   \item \code{Total}: Alpha estimate and CI for the whole sample.
#'   \item \code{by.group}: Group–specific results.
#' }
#'
#' @return A data frame or a list of two data frames.
#'
#' @references
#' Cho, E. (2016). Making reliability reliable: A systematic approach
#' to reliability coefficients. \emph{Organizational Research Methods, 19}(4), 651–682.
#'
#' Cho, E. (2021). Neither Cronbach's Alpha nor McDonald's Omega:
#' A commentary on Sijtsma and Pfadt. \emph{Psychometrika, 86}(4), 877–886.
#'
#' Cho, E. (2024). The accuracy of reliability coefficients: A reanalysis
#' of existing simulations. \emph{Psychological Methods, 29}(2), 331–349.
#'
#' @seealso
#' \code{\link{GilmerFeldtci}}, \code{\link{Feldtci}}
#'
#' @examples
#' \donttest{
#' # Simulated data
#' set.seed(123)
#' dat <- matrix(rnorm(100 * 5), ncol = 5)
#' CronbachAlpha(dat, B = 500)
#'
#' # With groups
#' group <- rep(1:2, each = 50)
#' CronbachAlpha(dat, group = group, B = 500)
#' }
#'
#' @export
CronbachAlpha <- function(x,
                       group = NULL,
                       B = 2000,
                       conf.level = 0.95,
                       type = c("perc", "basic", "bca"),
                       nd = 3) {

  type <- match.arg(type)
  x <- as.data.frame(x)

  # ---- Basic checks ----------------------------------------------------------
  if (ncol(x) < 2L) {
    stop("At least two items (columns) are required to compute Cronbach's alpha.")
  }
  if (!is.null(group) && length(group) != nrow(x)) {
    stop("'group' must have the same length as the number of rows in 'x'.")
  }

  # ---- Internal function: Cronbach's alpha -----------------------------------
  Cronbach_coef <- function(data) {
    data <- as.matrix(data)
    # Variances of individual items (ignoring NAs)
    vars <- apply(data, 2L, var, na.rm = TRUE)
    # Variance of total scores (ignoring NAs)
    total_var <- var(rowSums(data, na.rm = TRUE), na.rm = TRUE)
    k <- ncol(data)
    (k / (k - 1L)) * (1 - sum(vars) / total_var)
  }

  # ---- Bootstrap engine for one group ----------------------------------------
  boot_one_group <- function(data) {
    stat_fun <- function(d, idx) Cronbach_coef(d[idx, , drop = FALSE])

    bt <- boot::boot(data = data, statistic = stat_fun, R = B)
    theta <- bt$t0
    ci    <- boot::boot.ci(bt, conf = conf.level, type = type)

    if (type == "perc") {
      lwr <- ci$percent[4L]
      upr <- ci$percent[5L]
    } else if (type == "basic") {
      lwr <- ci$basic[4L]
      upr <- ci$basic[5L]
    } else { # bca
      lwr <- ci$bca[4L]
      upr <- ci$bca[5L]
    }

    data.frame(
      N      = nrow(data),
      coef   = theta,
      lwr.ci = lwr,
      upr.ci = upr
    )
  }

  # ---- No grouping -----------------------------------------------------------
  if (is.null(group)) {
    out <- boot_one_group(x)
    out[, c("coef", "lwr.ci", "upr.ci")] <-
      round(out[, c("coef", "lwr.ci", "upr.ci")], nd)
    return(out)
  }

  # ---- With grouping ---------------------------------------------------------
  group <- factor(group)
  levs  <- levels(group)

  # Total sample
  Total <- boot_one_group(x)
  Total[, c("coef", "lwr.ci", "upr.ci")] <-
    round(Total[, c("coef", "lwr.ci", "upr.ci")], nd)

  # Each group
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
    temp[, c("coef", "lwr.ci", "upr.ci")] <-
      round(temp[, c("coef", "lwr.ci", "upr.ci")], nd)

    by.group$N[i]      <- temp$N
    by.group$coef[i]   <- temp$coef
    by.group$lwr.ci[i] <- temp$lwr.ci
    by.group$upr.ci[i] <- temp$upr.ci
  }

  list(Total = Total, by.group = by.group)
}
