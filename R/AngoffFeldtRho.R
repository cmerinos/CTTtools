#' Angoff-Feldt Reliability for Two Parts with Bootstrap Confidence Interval
#'
#' @description
#' Computes the Angoff-Feldt reliability coefficient for a composite formed
#' by two congeneric parts and, if requested, a nonparametric bootstrap
#' confidence interval and standard error.
#'
#' @param data A data frame or matrix with exactly two numeric columns,
#'   representing the two parts (items, test halves, or parcels) whose
#'   Angoff-Feldt reliability is to be estimated. Each row corresponds to an
#'   observation (person).
#' @param group Optional vector (factor, character, or numeric) of length
#'   \code{nrow(data)} indicating group membership. If supplied, the
#'   coefficient is computed for the total sample and for each group.
#' @param ci Logical. If \code{TRUE} (default), a bootstrap confidence
#'   interval and standard error are computed. If \code{FALSE}, only point
#'   estimates are returned.
#' @param conf.level Confidence level for the interval. Defaults to 0.95.
#' @param B Number of bootstrap replications. Defaults to 1000.
#' @param type Type of bootstrap interval: \code{"perc"} (percentile) or
#'   \code{"bca"} (bias-corrected and accelerated). Defaults to \code{"perc"}.
#' @param nd Number of decimal places used to round the output. Defaults to 3.
#'
#' @details
#' Let \eqn{X_1} and \eqn{X_2} denote two congeneric parts with sample
#' variances \eqn{S_1^2} and \eqn{S_2^2}, and sample covariance \eqn{S_{12}}.
#' The observed total score is \eqn{X = X_1 + X_2}, with variance
#' \eqn{S_X^2 = S_1^2 + S_2^2 + 2 S_{12}}.
#'
#' Under a congeneric measurement model, Angoff (1953) and Feldt (1975)
#' showed that the reliability of the composite score can be estimated
#' without assuming equal variances of the two parts. Feldt and Charter (2003)
#' expressed the coefficient as
#' \deqn{\rho_{\mathrm{AF}} = \frac{4 S_{12}}{S_X^2 - \frac{(S_1^2 - S_2^2)^2}{S_X^2}}.}
#'
#' This coefficient reduces to the Spearman-Brown split-half reliability when
#' \eqn{S_1^2 = S_2^2}, but remains valid when the two parts have unequal
#' variances or effective lengths.
#'
#' When \code{ci = TRUE}, the sampling distribution of \eqn{\rho_{\mathrm{AF}}}
#' is approximated via nonparametric bootstrap resampling of persons.
#' Rows with any missing values are removed before estimation; a warning
#' reports the number of rows removed.
#'
#' @return A data frame with columns \code{level}, \code{n}, \code{coef} and,
#'   when \code{ci = TRUE}, \code{se}, \code{lwr.ci}, \code{upr.ci}. The
#'   \code{level} column contains \code{"Total"} followed by the group labels
#'   when \code{group} is supplied.
#'
#' @references
#' Angoff, W. H. (1953). Test reliability and effective test length.
#' \emph{Psychometrika, 18}(1), 1-14.
#'
#' Feldt, L. S. (1975). Estimation of the reliability of a test divided into
#' two parts of unequal length. \emph{Psychometrika, 40}(4), 557-561.
#'
#' Feldt, L. S., & Charter, R. A. (2003). Estimating the reliability of a test
#' split into two parts of equal or unequal length. \emph{Psychological
#' Methods, 8}(1), 102-109.
#'
#' @examples
#' \donttest{
#' set.seed(123)
#' N  <- 500
#' t  <- rnorm(N, mean = 0, sd = 1)
#' e1 <- rnorm(N, mean = 0, sd = 0.7)
#' e2 <- rnorm(N, mean = 0, sd = 0.5)
#' dat <- data.frame(part1 = t + e1, part2 = 0.8 * t + e2)
#'
#' AngoffFeldtRho(dat, B = 200)
#' group <- sample(c("A", "B"), size = N, replace = TRUE)
#' AngoffFeldtRho(dat, group = group, B = 200)
#' }
#'
#' @export
AngoffFeldtRho <- function(data, group = NULL,
                           ci = TRUE, conf.level = 0.95,
                           B = 1000,
                           type = c("perc", "bca"),
                           nd = 3) {

  type <- match.arg(type)
  data <- as.data.frame(data)

  # ---- Validaciones ----
  if (ncol(data) != 2L)
    stop("'data' must have exactly two numeric columns (two parts/items).")
  if (!all(vapply(data, is.numeric, logical(1))))
    stop("All columns in 'data' must be numeric.")
  if (!is.null(group) && length(group) != nrow(data))
    stop("'group' must have the same length as the number of rows in 'data'.")

  # ---- NA ----
  cc <- stats::complete.cases(data)
  if (!is.null(group)) {
    cc <- cc & stats::complete.cases(group)
  }

  if (any(!cc)) {
    warning(sum(!cc), " rows with missing values were removed.")
    data <- data[cc, , drop = FALSE]
    if (!is.null(group)) group <- group[cc]
  }

  if (nrow(data) < 3L)
    stop("Not enough complete cases (need at least 3).")

  if (ci && !requireNamespace("boot", quietly = TRUE))
    stop("Package 'boot' is required for confidence intervals.")

  # ---- Coeficiente ----
  af_coef <- function(d) {
    s1  <- stats::var(d[, 1])
    s2  <- stats::var(d[, 2])
    s12 <- stats::cov(d[, 1], d[, 2])
    sX2 <- s1 + s2 + 2 * s12

    if (is.na(s1) || is.na(s2) || is.na(s12) || sX2 <= .Machine$double.eps)
      return(NA_real_)

    denom <- sX2 - ((s1 - s2)^2 / sX2)
    if (denom <= .Machine$double.eps)
      return(NA_real_)

    4 * s12 / denom
  }

  # ---- Motor bootstrap ----
  boot_one <- function(d) {
    theta <- af_coef(d)
    if (!ci) return(list(theta = theta, se = NULL, ci = NULL))
    bt <- boot::boot(d,
                     function(dd, i) af_coef(dd[i, , drop = FALSE]),
                     R = B)
    se_val <- stats::sd(bt$t[, 1L])
    ci_obj <- boot::boot.ci(bt, conf = conf.level, type = type, index = 1)
    ci_val <- if (type == "perc") ci_obj$percent[4:5] else ci_obj$bca[4:5]
    list(theta = theta, se = se_val, ci = ci_val)
  }

  # ---- Generador de filas ----
  make_row <- function(res, level, n) {
    if (ci) {
      data.frame(level = level, n = n,
                 coef   = round(res$theta, nd),
                 se     = round(res$se, nd),
                 lwr.ci = round(res$ci[1], nd),
                 upr.ci = round(res$ci[2], nd),
                 stringsAsFactors = FALSE)
    } else {
      data.frame(level = level, n = n,
                 coef  = round(res$theta, nd),
                 stringsAsFactors = FALSE)
    }
  }

  # ---- Ensamblaje ----
  if (is.null(group)) {
    out <- make_row(boot_one(data), "Total", nrow(data))
  } else {
    group <- factor(group)
    levs  <- levels(group)
    rows <- list(make_row(boot_one(data), "Total", nrow(data)))
    for (lv in levs) {
      idx <- which(group == lv)
      rows[[length(rows) + 1L]] <- make_row(
        boot_one(data[idx, , drop = FALSE]),
        as.character(lv), length(idx))
    }
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
  }

  out
}
