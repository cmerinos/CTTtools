#' Composite Reliability and Validity According to Kane & Case (2004)
#'
#' @title Reliability and Validity of Weighted Composite Scores
#'
#' @description
#' Computes the reliability, validity, and standard error of measurement (SEM)
#' of a weighted composite score following the content-based model proposed by
#' Kane and Case (2004). The method evaluates how well an observed weighted
#' composite \eqn{X_c = \sum w_i X_i} approximates a \emph{target composite}
#' \eqn{T_c = \sum \alpha_i T_i}, where the target weights \eqn{\alpha_i}
#' are defined a priori, and the observed weights \eqn{w_i} correspond to the
#' composite actually used by the practitioner.
#'
#' @details
#' The method assumes a classical test theory model in which each observed
#' subtest score \eqn{X_i} decomposes as \eqn{X_i = T_i + e_i}, with
#' uncorrelated errors. Given the observed covariance matrix \eqn{\Sigma_X}
#' and the subtest reliabilities \eqn{r_i}, the true-score covariance matrix
#' is constructed as:
#' \deqn{\Sigma_T(i,i) = r_i\,\Sigma_X(i,i), \qquad \Sigma_T(i,j) = \Sigma_X(i,j) \ (i \neq j).}
#'
#' The reliability of the observed composite \eqn{X_c = \sum w_i X_i} is:
#' \deqn{\text{Rel}(X_c) = \frac{w^\top \Sigma_T w}{w^\top \Sigma_X w}.}
#'
#' The validity of the composite (correlation with the target composite) is:
#' \deqn{\rho_{T_c X_c} = \frac{\alpha^\top \Sigma_T w}{\sqrt{(\alpha^\top \Sigma_T \alpha)(w^\top \Sigma_X w)}}.}
#'
#' In addition, the function reports the **Standard Error of Measurement (SEM)**
#' for the composite, computed as \eqn{SEM = \sqrt{w^\top \Sigma_X w} \sqrt{1 - \text{Rel}(X_c)}}.
#'
#' A contrast set of weights \code{contrast.w} is provided (default: equal
#' weights), so the method also reports the improvement (difference) in
#' composite reliability and validity when using the user-specified
#' \code{observed.w} instead of \code{contrast.w}.
#'
#' Finally, the function computes "subtest-deleted" versions of the composite,
#' analogous to "alpha if item deleted": recomputing the metrics after removing
#' each subtest and renormalizing the weights.
#'
#' @param data A numeric data frame or matrix, where each column is a subtest.
#' @param rel A numeric vector of length \eqn{k} containing the reliability of
#'   each subtest.
#' @param target.w A numeric vector of target-composite weights (length \eqn{k}).
#'   They will be normalized to sum to 1. If \code{NULL}, equal weights are used.
#' @param observed.w A numeric vector of observed-composite weights (length \eqn{k}).
#'   They will be normalized to sum to 1. If \code{NULL}, defaults to \code{target.w}.
#' @param contrast.w A numeric vector of contrast weights (length \eqn{k}).
#'   They will be normalized to sum to 1. Defaults to equal weights \eqn{1/k}.
#' @param ci Logical. If \code{TRUE} (default), computes bootstrap confidence
#'   intervals and standard errors.
#' @param conf.level Confidence level for the intervals. Defaults to 0.95.
#' @param B Number of bootstrap replications. Defaults to 1000.
#' @param type Type of bootstrap interval: \code{"perc"} (percentile) or
#'   \code{"bca"} (bias-corrected and accelerated). Defaults to \code{"perc"}.
#' @param nd Number of decimal places used to round the output. Defaults to 3.
#'
#' @return A list with three elements:
#' \itemize{
#'   \item \code{estimates}: A data frame with columns \code{level},
#'         \code{n}, \code{coef}, \code{se}, \code{lwr.ci}, \code{upr.ci}.
#'         The levels are \code{relC}, \code{valC}, \code{w0.relC},
#'         \code{w0.valC}, and \code{semC}.
#'   \item \code{subtest.deleted}: A data frame showing the metrics
#'         (\code{relC}, \code{valC}, \code{semC}) after deleting each subtest.
#'   \item \code{auxiliary}: A list with the observed covariance matrix
#'         (\code{SigmaX}) and the true-score covariance matrix (\code{SigmaT}).
#' }
#'
#' @references
#' Kane, M., & Case, S. M. (2004). The reliability and validity of weighted
#'   composite scores. \emph{Applied Measurement in Education, 17}(3), 221-240.
#'
#' @examples
#' # Example: A test composed of 3 subtests (Verbal, Quantitative, Spatial).
#' set.seed(123)
#' data <- data.frame(
#'   Verbal = rnorm(200),
#'   Quant  = rnorm(200),
#'   Spatial = rnorm(200)
#' )
#' # Creating correlations between subtests
#' data$Quant <- data$Verbal * 0.5 + data$Quant * 0.86
#' data$Spatial <- data$Verbal * 0.3 + data$Spatial * 0.95
#'
#' # Scenario: The test blueprint (target weights) requires 50% Verbal,
#' # 30% Quantitative, and 20% Spatial. However, the test form actually
#' # used 40% Verbal, 40% Quantitative, and 20% Spatial.
#' res <- KCcomposite(
#'   data = data,
#'   rel = c(0.85, 0.78, 0.80),         # Subtest reliabilities
#'   target.w = c(0.50, 0.30, 0.20),    # Theoretical blueprint weights
#'   observed.w = c(0.40, 0.40, 0.20),  # Weights actually used
#'   B = 500
#' )
#'
#' # The 'estimates' table shows:
#' # relC: reliability of the used composite
#' # valC: validity of the used composite (vs the theoretical target)
#' # w0.relC: How much reliability was lost/gained vs equal weights
#' # w0.valC: How much validity was lost/gained vs equal weights
#' # semC: Standard Error of Measurement of the composite
#' print(res$estimates)
#'
#' # The 'subtest.deleted' table shows what happens if we drop a subtest
#' print(res$subtest.deleted)
#'
#' @export
KCcomposite <- function(data,
                        rel,
                        target.w = NULL,
                        observed.w = NULL,
                        contrast.w = NULL,
                        ci = TRUE,
                        conf.level = 0.95,
                        B = 1000,
                        type = c("perc", "bca"),
                        nd = 3) {

  type <- match.arg(type)
  data <- as.data.frame(data)

  # ---- 1. Data preparation ----
  cc <- stats::complete.cases(data)
  if (any(!cc)) {
    warning(sum(!cc), " rows with missing values were removed.")
    data <- data[cc, , drop = FALSE]
  }

  data <- as.matrix(data)
  if (!is.numeric(data)) stop("'data' must be a numeric matrix or data.frame.")

  n <- nrow(data)
  k <- ncol(data)
  if (k < 2) stop("At least two subtests (columns) are required.")
  if (n < 3) stop("Not enough complete cases (need at least 3).")

  if (length(rel) != k) stop("'rel' must have length equal to the number of subtests.")
  if (any(rel < 0 | rel > 1)) stop("'rel' must be between 0 and 1.")

  # ---- 2. Weights normalization ----
  if (is.null(target.w)) target.w <- rep(1 / k, k) else target.w <- target.w / sum(target.w)
  if (is.null(observed.w)) observed.w <- target.w else observed.w <- observed.w / sum(observed.w)
  if (is.null(contrast.w)) contrast.w <- rep(1 / k, k) else contrast.w <- contrast.w / sum(contrast.w)

  if (ci && !requireNamespace("boot", quietly = TRUE)) {
    stop("Package 'boot' is required for confidence intervals.")
  }

  # ---- 3. Core calculation function ----
  calc_metrics <- function(d, rel_vec, tw, ow, cw) {
    SX <- stats::cov(d)
    ST <- SX
    diag(ST) <- rel_vec * diag(SX)

    # Composite with observed.w
    var_Xc <- as.numeric(t(ow) %*% SX %*% ow)
    var_Tc <- as.numeric(t(tw) %*% ST %*% tw)
    cov_TX <- as.numeric(t(tw) %*% ST %*% ow)

    relC <- as.numeric(t(ow) %*% ST %*% ow) / var_Xc
    valC <- cov_TX / sqrt(var_Tc * var_Xc)
    semC <- sqrt(var_Xc) * sqrt(1 - relC)

    # Composite with contrast.w
    var_Xc0 <- as.numeric(t(cw) %*% SX %*% cw)
    relC0 <- as.numeric(t(cw) %*% ST %*% cw) / var_Xc0
    cov_TX0 <- as.numeric(t(tw) %*% ST %*% cw)
    valC0 <- cov_TX0 / sqrt(var_Tc * var_Xc0)

    c(relC = relC, valC = valC,
      w0.relC = relC - relC0,
      w0.valC = valC - valC0,
      semC = semC)
  }

  # ---- 4. Point estimates ----
  point_est <- calc_metrics(data, rel, target.w, observed.w, contrast.w)

  se_val <- rep(NA_real_, 5)
  ci_val <- matrix(NA_real_, nrow = 5, ncol = 2)

  # ---- 5. Bootstrap ----
  if (ci) {
    boot_stat <- function(d, indices) {
      d_boot <- d[indices, , drop = FALSE]
      tryCatch({
        calc_metrics(d_boot, rel, target.w, observed.w, contrast.w)
      }, error = function(e) rep(NA_real_, 5))
    }

    bt <- boot::boot(data = data, statistic = boot_stat, R = B)

    # Standard Errors
    se_val <- apply(bt$t, 2, stats::sd, na.rm = TRUE)

    # Confidence Intervals
    get_ci <- function(idx) {
      vals <- bt$t[, idx]
      valid <- !is.na(vals) & is.finite(vals)
      if (sum(valid) < 10) return(c(NA_real_, NA_real_))

      if (type == "perc") {
        return(as.numeric(stats::quantile(vals[valid],
                                          probs = c((1 - conf.level)/2, 1 - (1 - conf.level)/2),
                                          na.rm = TRUE)))
      } else {
        bt_sub <- bt
        bt_sub$t <- matrix(vals[valid], ncol = 1)
        bt_sub$t0 <- bt$t0[idx]
        bt_sub$R <- sum(valid)
        ci_obj <- tryCatch(boot::boot.ci(bt_sub, conf = conf.level, type = "bca", index = 1), error = function(e) NULL)
        if (is.null(ci_obj) || is.null(ci_obj$bca)) return(c(NA_real_, NA_real_))
        return(ci_obj$bca[4:5])
      }
    }

    for (i in 1:5) {
      ci_val[i, ] <- get_ci(i)
    }
  }

  # ---- 6. Assemble estimates dataframe ----
  estimates <- data.frame(
    level  = c("relC", "valC", "w0.relC", "w0.valC", "semC"),
    n      = n,
    coef   = round(point_est, nd),
    se     = round(se_val, nd),
    lwr.ci = round(ci_val[, 1], nd),
    upr.ci = round(ci_val[, 2], nd),
    stringsAsFactors = FALSE
  )

  # ---- 7. Subtest deleted ----
  subtest_names <- colnames(data)
  if (is.null(subtest_names)) subtest_names <- paste0("Subtest", seq_len(k))

  subtest_deleted <- data.frame(
    subtest = subtest_names,
    relC = NA_real_,
    valC = NA_real_,
    semC = NA_real_,
    stringsAsFactors = FALSE
  )

  for (j in seq_len(k)) {
    idx_j <- setdiff(seq_len(k), j)
    data_j <- data[, idx_j, drop = FALSE]
    rel_j <- rel[idx_j]
    tw_j <- target.w[idx_j] / sum(target.w[idx_j])
    ow_j <- observed.w[idx_j] / sum(observed.w[idx_j])
    cw_j <- contrast.w[idx_j] / sum(contrast.w[idx_j])

    res_j <- calc_metrics(data_j, rel_j, tw_j, ow_j, cw_j)
    subtest_deleted$relC[j] <- round(res_j["relC"], nd)
    subtest_deleted$valC[j] <- round(res_j["valC"], nd)
    subtest_deleted$semC[j] <- round(res_j["semC"], nd)
  }

  # ---- 8. Auxiliary matrices ----
  SigmaX <- stats::cov(data)
  SigmaT <- SigmaX
  diag(SigmaT) <- rel * diag(SigmaX)

  aux <- list(
    SigmaX = round(SigmaX, nd),
    SigmaT = round(SigmaT, nd)
  )

  # ---- 9. Final Output ----
  list(
    estimates = estimates,
    subtest.deleted = subtest_deleted,
    auxiliary = aux
  )
}
