#' Reliability of Pre-Post Difference Scores with item-level method (Gu et al., 2021)
#'
#' @description
#' Computes the reliability of pre-post difference scores using two approaches:
#' the traditional sum-score method and the item-level method proposed by Gu,
#' Emons, and Sijtsma (2021). The function estimates bootstrap confidence
#' intervals and standard errors for the reliability coefficient.
#'
#' @details
#' \strong{Traditional (Sum-Score) Method:}
#' The traditional method estimates the reliability of the difference between
#' total test scores at pretest and posttest using the classical formula
#' (Cronbach & Furby, 1970):
#' \deqn{
#'   \rho_{DD'} =
#'   \frac{
#'     \rho_{11'}\sigma^2_{1} +
#'     \rho_{22'}\sigma^2_{2} -
#'     2\rho_{12}\sigma_{1}\sigma_{2}
#'   }{
#'     \sigma^2_{1} + \sigma^2_{2} - 2\rho_{12}\sigma_{1}\sigma_{2}
#'   }
#' }
#' where \eqn{\rho_{11'}} and \eqn{\rho_{22'}} are the reliability coefficients
#' of the pretest and posttest total scores, \eqn{\sigma^2_1} and \eqn{\sigma^2_2}
#' are their variances, and \eqn{\rho_{12}} is the correlation between the
#' total scores. In practice, lower bounds (e.g., alpha, lambda-2) are used
#' in place of the true reliabilities.
#'
#' \strong{Item-Level Method:}
#' The item-level method calculates the difference for each item
#' (\eqn{D_j = X^{post}_j - X^{pre}_j}) and estimates the reliability of the
#' sum of these differences using an internal-consistency lower bound.
#'
#' \strong{Available Estimators:}
#' \itemize{
#'   \item \code{"alpha"}: Cronbach's alpha, assuming essentially tau-equivalence.
#'   \item \code{"lambda2"}: Guttman's lambda-2, a greater lower bound than alpha.
#'   \item \code{"GF"}: The Gilmer-Feldt coefficient. This is a congeneric
#'         estimator that assumes items measure the same construct but may
#'         have different factor loadings. It is often a tighter lower bound
#'         than alpha when items vary in difficulty or discrimination.
#'   \item \code{"omegaHA"}: Hancock and An's (2020) closed-form omega. This
#'         provides a congeneric estimate without requiring iterative factor
#'         analysis (e.g., \pkg{lavaan}), making it computationally fast.
#'         \strong{Note:} It requires at least 3 items.
#' }
#'
#' As Gu et al. (2021) demonstrated via simulation, the item-level method
#' generally yields less biased and more precise estimates than the traditional
#' method when item errors are correlated across pre-post administrations
#' (carry-over effects) or when the test is multidimensional. The traditional
#' method assumes that measurement errors are independent across time, an
#' assumption frequently violated in practice.
#'
#' \strong{The Difference Score Paradox:}
#' A critical caveat must be noted. The reliability of difference scores is
#' often substantially lower than the reliability of the individual test scores.
#' A test with excellent cross-sectional reliability (e.g., alpha = 0.90) can
#' yield highly unreliable change scores if the pre and post scores are highly
#' correlated. This function exposes this phenomenon so that researchers do
#' not mistakenly assume that a good test inherently measures change reliably.
#'
#' @param pre Data frame with pretest item scores (rows = persons, columns = items).
#' @param post Data frame with posttest item scores (same dimensions and column order as \code{pre}).
#' @param method Character. Either \code{"item"} for the item-level method (default)
#'   or \code{"sum"} for the traditional total-score method.
#' @param rel_estimator Character. Reliability estimator used as lower bound:
#'   one of \code{"alpha"}, \code{"lambda2"}, \code{"GF"}, or \code{"omegaHA"}.
#' @param ci Logical. If \code{TRUE} (default), computes bootstrap confidence
#'   intervals and standard errors.
#' @param conf.level Numeric. Confidence level for bootstrap intervals (default = 0.95).
#' @param B Integer. Number of bootstrap replications (default = 1000).
#' @param type Type of bootstrap interval: \code{"perc"} (percentile) or
#'   \code{"bca"} (bias-corrected accelerated). Defaults to \code{"perc"}.
#' @param nd Integer. Number of decimal places used to round the output (default = 3).
#'
#' @return A data frame with one row (named \code{"Difference"}) containing
#'   the standard \code{CTTtools} columns (\code{level}, \code{n}, \code{coef},
#'   \code{se}, \code{lwr.ci}, \code{upr.ci}) plus auxiliary columns specific
#'   to the chosen method:
#'   \itemize{
#'     \item If \code{method = "item"}: \code{varD} (variance of the difference scores).
#'     \item If \code{method = "sum"}: \code{r.pre}, \code{r.post} (reliabilities),
#'           \code{s2.pre}, \code{s2.post} (variances), and \code{r} (pre-post correlation).
#'   }
#'
#' @references
#' Gu, Z., Emons, W. H. M., & Sijtsma, K. (2021). Estimating difference-score
#' reliability in pretest-posttest settings. \emph{Journal of Educational and
#' Behavioral Statistics, 46}(5), 592--610. \doi{10.3102/1076998620986948}
#'
#' Cronbach, L. J., & Furby, L. (1970). How we should measure "change": Or should we?
#' \emph{Psychological Bulletin, 74}(1), 68--80.
#'
#' Hancock, G. R., & An, J. (2020). A closed-form alternative for estimating
#' omega reliability under unidimensionality. \emph{Measurement: Interdisciplinary
#' Research and Perspectives, 18}(1), 1--14.
#'
#' @examples
#' \donttest{
#' # Simulate toy data (5 items, 100 respondents)
#' set.seed(123)
#' data.PRE  <- as.data.frame(matrix(rnorm(100 * 5, 50, 10), ncol = 5))
#' data.POST <- data.PRE + matrix(rnorm(100 * 5, 2, 5), ncol = 5)  # small mean gain
#'
#' # Item-level approach with alpha (recommended by Gu et al., 2021)
#' rhoDifGUS(pre = data.PRE, post = data.POST,
#'           method = "item", rel_estimator = "alpha", B = 200)
#'
#' # Item-level approach with Gilmer-Feldt congeneric reliability
#' rhoDifGUS(pre = data.PRE, post = data.POST,
#'           method = "item", rel_estimator = "GF", B = 200)
#'
#' # Traditional sum-score method
#' rhoDifGUS(pre = data.PRE, post = data.POST,
#'           method = "sum", rel_estimator = "alpha", B = 200)
#' }
#'
#' @importFrom stats cov var cor quantile complete.cases
#'
#' @export
rhoDifGUS <- function(pre, post,
                      method = c("item", "sum"),
                      rel_estimator = c("alpha", "lambda2", "GF", "omegaHA"),
                      ci = TRUE,
                      conf.level = 0.95,
                      B = 1000,
                      type = c("perc", "bca"),
                      nd = 3) {

  method        <- match.arg(method)
  rel_estimator <- match.arg(rel_estimator)
  type          <- match.arg(type)

  if (!is.data.frame(pre))  pre  <- as.data.frame(pre)
  if (!is.data.frame(post)) post <- as.data.frame(post)

  if (!identical(dim(pre), dim(post))) {
    stop("'pre' and 'post' must have the same dimensions (rows and columns).")
  }

  nitems <- ncol(pre)
  if (nitems < 2L) {
    stop("At least 2 items are required to estimate internal-consistency reliability.")
  }

  if (rel_estimator == "omegaHA" && nitems < 3L) {
    stop("The 'omegaHA' estimator requires at least 3 items.")
  }

  # ---------- Missing values handling ----------
  # Remove cases with missing values in either pre or post to maintain paired data
  cc_pre  <- stats::complete.cases(pre)
  cc_post <- stats::complete.cases(post)
  cc      <- cc_pre & cc_post

  if (any(!cc)) {
    warning(sum(!cc), " cases with missing values were removed.")
    pre  <- pre[cc, , drop = FALSE]
    post <- post[cc, , drop = FALSE]
  }

  n <- nrow(pre)
  if (n < 3) stop("Not enough complete cases (need at least 3).")

  if (ci && !requireNamespace("boot", quietly = TRUE)) {
    stop("Package 'boot' is required for confidence intervals.")
  }

  # ---------- Internal Helper Functions ----------

  # Cronbach's alpha
  .alpha <- function(x) {
    x <- as.matrix(x)
    k <- ncol(x)
    if (k < 2L) return(NA_real_)
    S <- stats::cov(x)
    var_total <- sum(S)
    if (var_total <= 0) return(NA_real_)
    (k / (k - 1)) * (1 - sum(diag(S)) / var_total)
  }

  # Guttman's lambda-2
  .lambda2 <- function(x) {
    x <- as.matrix(x)
    k <- ncol(x)
    if (k < 2L) return(NA_real_)
    S <- stats::cov(x)
    var_total <- sum(S)
    if (var_total <= 0) return(NA_real_)
    2 * (1 - sum(diag(S)) / var_total)
  }

  # Gilmer-Feldt coefficient
  .GFcoef <- function(x) {
    x <- as.matrix(x)
    m <- stats::cov(x)
    k <- nrow(m)
    if (k < 2L) return(NA_real_)
    total   <- sum(m)
    nondiag <- rowSums(m) - diag(m)
    max_nd  <- max(nondiag)
    key_row <- m[order(nondiag)[k], ]

    D <- ifelse(
      nondiag == max_nd,
      1,
      (nondiag - key_row) / (max_nd - key_row)
    )
    W <- sum(D^2)
    Q <- (sum(D))^2
    (Q / (Q - W)) * (sum(nondiag) / total)
  }

  # Hancock & An closed-form omega
  .omegaHA <- function(x) {
    x <- as.matrix(x)
    S <- stats::cov(x)
    k <- ncol(S)
    if (k < 3L) return(NA_real_) # Requires at least 3 items

    lambda <- rep(NA_real_, k)
    for (i in seq_len(k)) {
      others <- setdiff(seq_len(k), i)
      pairs  <- utils::combn(others, 2L)
      nums   <- S[i, pairs[1L, ]] * S[i, pairs[2L, ]]
      dens   <- S[cbind(pairs[1L, ], pairs[2L, ])]
      ns <- sum(nums); ds <- sum(dens)
      if (!is.finite(ns) || !is.finite(ds) || ds <= 0 || ns < 0) {
        return(NA_real_)
      }
      lambda[i] <- sqrt(ns / ds)
    }
    sum(lambda)^2 / sum(S)
  }

  # Generic lower-bound estimator
  .rel_bound <- function(x, estimator) {
    x <- as.matrix(x)
    if (ncol(x) < 2L) return(NA_real_)

    if (estimator == "alpha")   return(.alpha(x))
    if (estimator == "lambda2") return(.lambda2(x))
    if (estimator == "GF")      return(.GFcoef(x))
    if (estimator == "omegaHA") return(.omegaHA(x))

    stop("Unknown rel_estimator: ", estimator)
  }

  # Core function to calculate rho (used for point estimate and bootstrap)
  .calc_rho <- function(pre_mat, post_mat, method, rel_estimator) {

    if (method == "item") {
      Dmat <- post_mat - pre_mat
      return(.rel_bound(Dmat, rel_estimator))
    }

    # method == "sum"
    pre_tot  <- rowSums(pre_mat)
    post_tot <- rowSums(post_mat)

    s2pre  <- stats::var(pre_tot)
    s2post <- stats::var(post_tot)
    cov_pp <- stats::cov(pre_tot, post_tot)

    r_pre  <- .rel_bound(pre_mat,  rel_estimator)
    r_post <- .rel_bound(post_mat, rel_estimator)

    denom <- s2pre + s2post - 2 * cov_pp
    if (denom <= 0) return(NA_real_)

    (r_pre * s2pre + r_post * s2post - 2 * cov_pp) / denom
  }

  # ---------- Point Estimate ----------
  rho <- .calc_rho(pre, post, method, rel_estimator)

  # ---------- Bootstrap ----------
  se_val <- NA_real_
  ci_val <- c(NA_real_, NA_real_)

  if (ci) {
    boot_stat <- function(dummy, indices) {
      pre_boot  <- pre[indices, , drop = FALSE]
      post_boot <- post[indices, , drop = FALSE]
      tryCatch({
        .calc_rho(pre_boot, post_boot, method, rel_estimator)
      }, error = function(e) NA_real_)
    }

    bt <- boot::boot(data = seq_len(n), statistic = boot_stat, R = B)

    valid_t <- bt$t[!is.na(bt$t) & is.finite(bt$t)]
    if (length(valid_t) > 1) {
      se_val <- stats::sd(valid_t)
    }

    if (length(valid_t) >= 10) {
      if (anyNA(bt$t)) {
        bt$t[is.na(bt$t)] <- rho
      }

      ci_obj <- tryCatch(
        boot::boot.ci(bt, conf = conf.level, type = type, index = 1),
        error = function(e) NULL
      )

      if (!is.null(ci_obj)) {
        if (type == "perc") {
          ci_val <- ci_obj$percent[4:5]
        } else {
          ci_val <- ci_obj$bca[4:5]
        }
      }
    }
  }

  # ---------- Assemble Output ----------
  out <- data.frame(
    level  = "Difference",
    n      = n,
    coef   = round(rho, nd),
    se     = round(se_val, nd),
    lwr.ci = round(ci_val[1], nd),
    upr.ci = round(ci_val[2], nd),
    stringsAsFactors = FALSE
  )

  # Add method-specific auxiliary columns
  if (method == "item") {
    Dtotal <- rowSums(post - pre)
    out$varD <- round(stats::var(Dtotal), nd)
  } else {
    pre_tot  <- rowSums(pre)
    post_tot <- rowSums(post)
    out$r.pre  <- round(.rel_bound(pre, rel_estimator), nd)
    out$r.post <- round(.rel_bound(post, rel_estimator), nd)
    out$s2.pre <- round(stats::var(pre_tot), nd)
    out$s2.post <- round(stats::var(post_tot), nd)
    out$r      <- round(stats::cor(pre_tot, post_tot), nd)
  }

  out
}
