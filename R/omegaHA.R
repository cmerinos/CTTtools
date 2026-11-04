#' Hancock & An's Closed-Form Omega with Bootstrap Confidence Interval
#'
#' @description
#' Computes a closed-form estimate of McDonald's omega reliability under
#' unidimensionality using the approach of Hancock and An (2020), and, if
#' requested, a bootstrap confidence interval and standard error.
#'
#' @param data A data frame or matrix of item responses (rows = persons,
#'   columns = items). At least three columns are required.
#' @param group Optional vector (factor, character, or numeric) of length
#'   \code{nrow(data)} indicating group membership.
#' @param ci Logical. If \code{TRUE} (default), a bootstrap confidence
#'   interval and standard error are computed.
#' @param conf.level Confidence level for the interval. Defaults to 0.95.
#' @param B Number of bootstrap replications. Defaults to 1000.
#' @param type Type of bootstrap interval: \code{"perc"} (percentile) or
#'   \code{"bca"} (bias-corrected and accelerated). Defaults to \code{"perc"}.
#' @param nd Number of decimal places used to round the output. Defaults to 3.
#' @param standardized Logical; if \code{TRUE}, omega is computed on the
#'   correlation matrix (standardized solution). Defaults to \code{FALSE}.
#' @param drop.problematic Logical; if \code{TRUE}, items whose squared
#'   loadings cannot be estimated are iteratively removed and omega is
#'   recomputed. Defaults to \code{FALSE}, returning \code{NA} for omega.
#'
#' @details
#' Hancock and An (2020) showed that under unidimensionality each item's
#' squared loading can be recovered from ratios of sample covariances.
#' The resulting omega is computed from the reconstructed loadings.
#'
#' \strong{Special note on output:} Unlike other reliability functions in this
#' package, \code{omegaHA} returns two auxiliary columns alongside the
#' standard output: \code{s2Y} (the total scale variance) and \code{lambda}
#' (a list-column containing the estimated factor loadings for each item).
#' These are included because they are essential for interpreting the
#' substantive meaning of the omega coefficient.
#'
#' Rows with any missing values are removed before estimation; a warning
#' reports the number of rows removed.
#'
#' @return A data frame with standard columns \code{level}, \code{n},
#'   \code{coef}, \code{se}, \code{lwr.ci}, \code{upr.ci}, plus the
#'   auxiliary columns \code{s2Y}, \code{lambda} (list-column), and
#'   \code{items.dropped} (list-column).
#'
#' @references
#' Hancock, G. R., & An, J. (2020). A closed-form alternative for
#' estimating omega reliability under unidimensionality.
#' \emph{Measurement: Interdisciplinary Research and Perspectives, 18}(1), 1-14.
#'
#' @export
omegaHA <- function(data, group = NULL,
                    ci = TRUE, conf.level = 0.95,
                    B = 1000,
                    type = c("perc", "bca"),
                    nd = 3,
                    standardized = FALSE,
                    drop.problematic = FALSE) {

  type <- match.arg(type)
  data <- as.data.frame(data)

  if (ncol(data) < 3L)
    stop("At least three items (columns) are required.")
  if (!is.null(group) && length(group) != nrow(data))
    stop("'group' must have the same length as the number of rows in 'data'.")

  cc <- stats::complete.cases(data)
  if (any(!cc)) {
    warning(sum(!cc), " rows with missing values were removed.")
    data <- data[cc, , drop = FALSE]
    if (!is.null(group)) group <- group[cc]
  }
  if (nrow(data) < 3L)
    stop("Not enough complete cases (need at least 3).")

  if (ci && !requireNamespace("boot", quietly = TRUE))
    stop("Package 'boot' is required for confidence intervals.")

  get_S <- function(d) {
    S <- stats::cov(as.matrix(d))
    if (standardized) {
      dg <- sqrt(diag(S))
      S <- S / outer(dg, dg)
    }
    S
  }

  get_lambda <- function(S) {
    k <- ncol(S)
    lambda <- rep(NA_real_, k)
    bad <- rep(FALSE, k)
    for (i in seq_len(k)) {
      others <- setdiff(seq_len(k), i)
      pairs <- utils::combn(others, 2L)
      nums <- S[i, pairs[1L, ]] * S[i, pairs[2L, ]]
      dens <- S[cbind(pairs[1L, ], pairs[2L, ])]
      num_sum <- sum(nums)
      den_sum <- sum(dens)
      if (!is.finite(num_sum) || !is.finite(den_sum) || den_sum <= 0 || num_sum < 0) {
        bad[i] <- TRUE
      } else {
        lambda[i] <- sqrt(num_sum / den_sum)
      }
    }
    list(lambda = lambda, bad = bad)
  }

  omega_point <- function(d) {
    S <- get_S(d)
    li <- get_lambda(S)
    lambda <- li$lambda
    names(lambda) <- colnames(d)
    list(S = S, lambda = lambda, bad = li$bad, s2Y = sum(S),
         omega = if (any(li$bad)) NA_real_ else sum(lambda)^2 / sum(S))
  }

  eval_omega <- function(d, current_dropped = character(0)) {
    pt <- omega_point(d)
    bad_idx <- which(pt$bad)

    if (length(bad_idx) > 0L) {
      dropped_names <- colnames(d)[bad_idx]
      if (!drop.problematic) {
        warning("Problematic items detected (", paste(dropped_names, collapse=", "),
                "). Returning NA. Set drop.problematic = TRUE to drop them.")
        return(list(theta = NA_real_, se = NA_real_, ci = c(NA_real_, NA_real_),
                    s2Y = pt$s2Y, lambda = pt$lambda,
                    dropped = c(current_dropped, dropped_names), n_used = nrow(d)))
      }
      keep <- setdiff(seq_len(ncol(d)), bad_idx)
      if (length(keep) < 3L) {
        warning("Fewer than three usable items remain. Returning NA.")
        return(list(theta = NA_real_, se = NA_real_, ci = c(NA_real_, NA_real_),
                    s2Y = pt$s2Y, lambda = pt$lambda,
                    dropped = c(current_dropped, dropped_names), n_used = nrow(d)))
      }
      warning("Dropped problematic items: ", paste(dropped_names, collapse = ", "))
      return(eval_omega(d[, keep, drop = FALSE], c(current_dropped, dropped_names)))
    }

    if (!ci) {
      return(list(theta = pt$omega, se = NULL, ci = NULL,
                  s2Y = pt$s2Y, lambda = pt$lambda,
                  dropped = current_dropped, n_used = nrow(d)))
    }

    stat_fun <- function(dd, idx) {
      tryCatch({
        S <- get_S(dd[idx, , drop = FALSE])
        lam <- get_lambda(S)$lambda
        if (anyNA(lam) || sum(S) <= 0) return(NA_real_)
        sum(lam)^2 / sum(S)
      }, error = function(e) NA_real_)
    }

    bt <- boot::boot(d, statistic = stat_fun, R = B)

    if (anyNA(bt$t[, 1L])) {
      na_count <- sum(is.na(bt$t[, 1L]))
      warning(na_count, " of ", B, " bootstrap replicates produced non-finite estimates; they were ignored.")
      valid_t <- bt$t[, 1L][!is.na(bt$t[, 1L])]
      if (length(valid_t) < 10) {
        return(list(theta = pt$omega, se = NA_real_, ci = c(NA_real_, NA_real_),
                    s2Y = pt$s2Y, lambda = pt$lambda,
                    dropped = current_dropped, n_used = nrow(d)))
      }
      bt$t[is.na(bt$t)] <- pt$omega
      se_val <- stats::sd(valid_t)
    } else {
      se_val <- stats::sd(bt$t[, 1L])
    }

    ci_obj <- tryCatch(boot::boot.ci(bt, conf = conf.level, type = type, index = 1), error = function(e) NULL)
    ci_val <- if (is.null(ci_obj)) c(NA_real_, NA_real_) else if (type == "perc") ci_obj$percent[4:5] else ci_obj$bca[4:5]

    list(theta = pt$omega, se = se_val, ci = ci_val,
         s2Y = pt$s2Y, lambda = pt$lambda,
         dropped = current_dropped, n_used = nrow(d))
  }

  make_row <- function(res, level, n) {
    df <- data.frame(level = level, n = n, stringsAsFactors = FALSE)
    if (ci) {
      df$coef   <- round(res$theta, nd)
      df$se     <- round(res$se, nd)
      df$lwr.ci <- round(res$ci[1], nd)
      df$upr.ci <- round(res$ci[2], nd)
    } else {
      df$coef <- round(res$theta, nd)
    }
    # Add auxiliary columns
    df$s2Y           <- round(res$s2Y, nd)
    df$lambda        <- I(list(round(res$lambda, nd)))
    df$items.dropped <- I(list(res$dropped))
    df
  }

  if (is.null(group)) {
    out <- make_row(eval_omega(data), "Total", nrow(data))
  } else {
    group <- factor(group)
    levs  <- levels(group)
    rows <- list(make_row(eval_omega(data), "Total", nrow(data)))
    for (lv in levs) {
      idx <- which(group == lv)
      rows[[length(rows) + 1L]] <- make_row(
        eval_omega(data[idx, , drop = FALSE]),
        as.character(lv), length(idx))
    }
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
  }

  out
}
