#' Feldt's Classical Congeneric Reliability with Bootstrap Confidence Interval
#'
#' @description
#' Computes Feldt's classical congeneric reliability coefficient and, if
#' requested, a nonparametric bootstrap confidence interval and standard error.
#'
#' @param data A data frame or matrix of item responses (rows = persons,
#'   columns = items). At least two columns are required.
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
#' Feldt's coefficient is an early estimator of congeneric reliability.
#' Because its sampling distribution is analytically intractable, bootstrap
#' resampling is recommended for interval estimation (Cho, 2016, 2021, 2024).
#'
#' Rows with any missing values are removed before estimation; a warning
#' reports the number of rows removed.
#'
#' @return A data frame with columns \code{level}, \code{n}, \code{coef} and,
#'   when \code{ci = TRUE}, \code{se}, \code{lwr.ci}, \code{upr.ci}.
#'
#' @references
#' Feldt, L. S., & Brennan, R. L. (1989). Reliability. In R. L. Linn (Ed.),
#' \emph{Educational measurement} (3rd ed., pp. 105-146). Macmillan.
#'
#' Cho, E. (2016). Making reliability reliable: A systematic approach
#' to reliability coefficients. \emph{Organizational Research Methods, 19}(4), 651-682.
#'
#' @export
FeldtRho <- function(data, group = NULL,
                     ci = TRUE, conf.level = 0.95,
                     B = 1000,
                     type = c("perc", "bca"),
                     nd = 3) {

  type <- match.arg(type)
  data <- as.data.frame(data)

  if (ncol(data) < 2L)
    stop("At least two items (columns) are required.")
  if (!is.null(group) && length(group) != nrow(data))
    stop("'group' must have the same length as the number of rows in 'data'.")

  cc <- stats::complete.cases(data)
  if (any(!cc)) {
    warning(sum(!cc), " rows with missing values were removed.")
    data <- data[cc, , drop = FALSE]
    if (!is.null(group)) group <- group[cc]
  }
  if (nrow(data) < 2L)
    stop("Not enough complete cases (need at least 2).")

  if (ci && !requireNamespace("boot", quietly = TRUE))
    stop("Package 'boot' is required for confidence intervals.")

  feldt_coef <- function(d) {
    sigma <- stats::cov(as.matrix(d))
    total <- sum(sigma)
    sqrd_lambda <- sum((rowSums(sigma) / total)^2)
    (total - sum(diag(sigma))) / ((1 - sqrd_lambda) * total)
  }

  boot_one <- function(d) {
    theta <- feldt_coef(d)
    if (!ci) return(list(theta = theta, se = NULL, ci = NULL))
    bt <- boot::boot(d,
                     function(dd, i) feldt_coef(dd[i, , drop = FALSE]),
                     R = B)
    se_val <- stats::sd(bt$t[, 1L])
    ci_obj <- boot::boot.ci(bt, conf = conf.level, type = type, index = 1)
    ci_val <- if (type == "perc") ci_obj$percent[4:5] else ci_obj$bca[4:5]
    list(theta = theta, se = se_val, ci = ci_val)
  }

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
