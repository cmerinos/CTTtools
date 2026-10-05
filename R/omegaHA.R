#' Bootstrap Confidence Intervals for Hancock & An's Closed-Form Omega
#'
#' @description
#' Computes a closed-form estimate of McDonald's omega reliability under
#' unidimensionality using the approach of Hancock and An (2020). This
#' estimator reconstructs each item's factor loading from ratios of sample
#' covariances (Eq. 8 in the paper), yielding an omega estimate that
#' closely tracks the CFA-based omega without requiring a factor analysis.
#'
#' Bootstrap confidence intervals are provided, mirroring the design of
#' \code{\link{CronbachAlpha}}.
#'
#' @usage
#' omegaHA(x, group = NULL, B = 2000, conf.level = 0.95,
#'         type = c("perc", "basic", "bca"), nd = 3,
#'         standardized = FALSE,
#'         use = "pairwise.complete.obs",
#'         drop.problematic = FALSE)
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
#' @param standardized Logical; if \code{TRUE}, omega is computed on the
#'   correlation matrix (standardized solution). Defaults to \code{FALSE}.
#' @param use Method for handling missing values when computing the
#'   covariance/correlation matrix, passed to \code{\link[stats]{cov}}.
#'   Defaults to \code{"pairwise.complete.obs"}.
#' @param drop.problematic Logical; if \code{TRUE}, items whose squared
#'   loadings cannot be estimated (negative numerator or nonpositive
#'   denominator in Eq. 8) are iteratively removed and omega is recomputed
#'   on the reduced item set. Defaults to \code{FALSE}, in which case
#'   omega is returned as \code{NA} together with the list of problematic
#'   items.
#'
#' @details
#' Hancock and An (2020) showed that under unidimensionality each item's
#' squared loading can be recovered from ratios of sample covariances:
#' \deqn{\hat{\lambda}_i^2 = \sum_{j<k} s_{ij} s_{ik} \Big/ \sum_{j<k} s_{jk},}
#' where \eqn{j,k \neq i}. The resulting omega is
#' \deqn{\hat{\omega} = \left(\sum_i \hat{\lambda}_i\right)^2 / \hat{\sigma}_Y^2,}
#' with \eqn{\hat{\sigma}_Y^2} equal to the sum of all elements of the
#' covariance matrix of the items.
#'
#' The output includes the vector of estimated loadings (\code{lambda}),
#' the total scale variance (\code{s2Y}), and the names of any items that
#' were dropped when \code{drop.problematic = TRUE}.
#'
#' @return
#' If \code{group} is \code{NULL}, a one-row data frame with columns
#' \code{N}, \code{coef}, \code{lwr.ci}, \code{upr.ci}, \code{s2Y},
#' \code{lambda} (list-column), and \code{items.dropped} (list-column).
#'
#' If \code{group} is supplied, a list with elements \code{Total} and
#' \code{by.group}, each following the same structure as above.
#'
#' @references
#' Hancock, G. R., & An, J. (2020). A closed-form alternative for
#' estimating omega reliability under unidimensionality.
#' \emph{Measurement: Interdisciplinary Research and Perspectives, 18}(1), 1-14.
#' \url{https://doi.org/10.1080/15366367.2019.1656049}
#'
#' The core closed-form estimator implemented here follows the
#' \code{hancockan} function in the \pkg{reliacoef} package; this
#' implementation extends it with bootstrap confidence intervals,
#' missing-data handling, and automatic detection of problematic items.
#'
#' @examples
#' \donttest{
#' set.seed(123)
#' dat <- matrix(rnorm(100 * 5), ncol = 5)
#' omegaHA(dat, B = 500)
#'
#' group <- rep(1:2, each = 50)
#' omegaHA(dat, group = group, B = 500)
#' }
#'
#' @export
omegaHA <- function(x,
                    group            = NULL,
                    B                = 2000,
                    conf.level       = 0.95,
                    type             = c("perc", "basic", "bca"),
                    nd               = 3,
                    standardized     = FALSE,
                    use              = "pairwise.complete.obs",
                    drop.problematic = FALSE) {

  type <- match.arg(type)
  x    <- as.data.frame(x)

  # ---- Basic checks ----------------------------------------------------------
  if (ncol(x) < 3L) {
    stop("At least three items (columns) are required to compute ",
         "Hancock & An's omega.")
  }
  if (!is.null(group) && length(group) != nrow(x)) {
    stop("'group' must have the same length as the number of rows in 'x'.")
  }

  # ---------------------------------------------------------------------------
  # Internal helpers
  # ---------------------------------------------------------------------------

  # Covariance (or correlation) matrix
  get_S <- function(d) {
    S <- stats::cov(as.matrix(d), use = use)
    if (standardized) {
      dg <- sqrt(diag(S))
      S  <- S / outer(dg, dg)
    }
    S
  }

  # Item loadings via Hancock & An (Eq. 8)
  get_lambda <- function(S) {
    k      <- ncol(S)
    lambda <- rep(NA_real_, k)
    bad    <- rep(FALSE, k)
    for (i in seq_len(k)) {
      others  <- setdiff(seq_len(k), i)
      pairs   <- utils::combn(others, 2L)
      nums    <- S[i, pairs[1L, ]] * S[i, pairs[2L, ]]
      dens    <- S[cbind(pairs[1L, ], pairs[2L, ])]
      num_sum <- sum(nums)
      den_sum <- sum(dens)
      if (!is.finite(num_sum) || !is.finite(den_sum) ||
          den_sum <= 0 || num_sum < 0) {
        bad[i] <- TRUE
      } else {
        lambda[i] <- sqrt(num_sum / den_sum)
      }
    }
    list(lambda = lambda, bad = bad)
  }

  # Point estimate from a data frame
  omega_point <- function(d) {
    S      <- get_S(d)
    li     <- get_lambda(S)
    lambda <- li$lambda
    names(lambda) <- colnames(d)
    list(S      = S,
         lambda = lambda,
         bad    = li$bad,
         s2Y    = sum(S),
         omega  = if (any(li$bad)) NA_real_ else sum(lambda)^2 / sum(S))
  }

  # Bootstrap engine (boot + boot.ci, same CI types as CronbachAlpha)
  boot_ci <- function(data, B, conf.level, type) {
    n <- nrow(data)

    stat_fun <- function(d, idx) {
      dd <- d[idx, , drop = FALSE]
      tryCatch({
        S   <- get_S(dd)
        lam <- get_lambda(S)$lambda
        if (anyNA(lam) || sum(S) <= 0) return(NA_real_)
        sum(lam)^2 / sum(S)
      }, error = function(e) NA_real_)
    }

    bt <- boot::boot(data = data, statistic = stat_fun, R = B)

    # Guard against rare NA replicates so boot.ci doesn't choke
    if (anyNA(bt$t)) {
      n_na <- sum(is.na(bt$t))
      warning(sprintf(
        "%d of %d bootstrap replicates produced non-finite estimates; ",
        n_na, B),
        "they were replaced by the point estimate for CI computation.",
        call. = FALSE)
      bt$t[is.na(bt$t)] <- bt$t0
      bt$t <- matrix(bt$t, ncol = 1L)
    }

    ci <- boot::boot.ci(bt, conf = conf.level, type = type)

    if (type == "perc") {
      lwr <- ci$percent[4L]; upr <- ci$percent[5L]
    } else if (type == "basic") {
      lwr <- ci$basic[4L];   upr <- ci$basic[5L]
    } else { # bca
      lwr <- ci$bca[4L];     upr <- ci$bca[5L]
    }

    list(theta = bt$t0, lwr = lwr, upr = upr)
  }

  # Full result for one group (with iterative dropping if requested)
  one_group <- function(data, labels, accumulated_dropped = character(0)) {
    pt      <- omega_point(data)
    bad_idx <- which(pt$bad)
    dropped <- labels[bad_idx]

    if (length(bad_idx) > 0L) {
      if (!drop.problematic) {
        warning("Problematic items detected (",
                paste(dropped, collapse = ", "),
                "). Returning NA for omega. ",
                "Set drop.problematic = TRUE to drop them and recompute.",
                call. = FALSE)
        return(list(N             = nrow(data),
                    coef          = NA_real_,
                    lwr.ci        = NA_real_,
                    upr.ci        = NA_real_,
                    s2Y           = pt$s2Y,
                    lambda        = pt$lambda,
                    items.dropped = dropped))
      }
      keep <- setdiff(seq_along(labels), bad_idx)
      if (length(keep) < 3L) {
        warning("Fewer than three usable items remain after dropping ",
                "problematic items (", paste(dropped, collapse = ", "),
                "). Returning NA for omega.", call. = FALSE)
        return(list(N             = nrow(data),
                    coef          = NA_real_,
                    lwr.ci        = NA_real_,
                    upr.ci        = NA_real_,
                    s2Y           = pt$s2Y,
                    lambda        = pt$lambda,
                    items.dropped = c(accumulated_dropped, dropped)))
      }
      # Recurse on reduced data
      return(one_group(data[, keep, drop = FALSE],
                       labels[keep],
                       accumulated_dropped = c(accumulated_dropped, dropped)))
    }

    bt <- boot_ci(data, B, conf.level, type)

    list(N             = nrow(data),
         coef          = bt$theta,
         lwr.ci        = bt$lwr,
         upr.ci        = bt$upr,
         s2Y           = pt$s2Y,
         lambda        = pt$lambda,
         items.dropped = accumulated_dropped)
  }

  # Format a single-group result as a one-row data frame
  format_row <- function(res) {
    data.frame(
      N             = res$N,
      coef          = round(res$coef,   nd),
      lwr.ci        = round(res$lwr.ci, nd),
      upr.ci        = round(res$upr.ci, nd),
      s2Y           = round(res$s2Y,    nd),
      lambda        = I(list(round(res$lambda, nd))),
      items.dropped = I(list(res$items.dropped)),
      row.names     = NULL,
      check.names   = FALSE
    )
  }

  # ---------------------------------------------------------------------------
  # Main
  # ---------------------------------------------------------------------------

  labels <- colnames(x)
  if (is.null(labels)) labels <- paste0("V", seq_len(ncol(x)))

  if (is.null(group)) {
    return(format_row(one_group(x, labels)))
  }

  group <- factor(group)
  levs  <- levels(group)

  Total <- format_row(one_group(x, labels))

  by.group <- do.call(rbind, lapply(seq_along(levs), function(i) {
    idx <- which(group == levs[i])
    df  <- format_row(one_group(x[idx, , drop = FALSE], labels))
    cbind(data.frame(group = levs[i], stringsAsFactors = FALSE), df)
  }))
  rownames(by.group) <- NULL

  list(Total = Total, by.group = by.group)
}
