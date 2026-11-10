#' Stratified Cronbach's Alpha with Bootstrap Confidence Interval
#'
#' @description
#' Computes a stratified version of Cronbach's alpha for a test composed of
#' several subscales (strata). The overall reliability is obtained using the
#' classical stratified reliability formula, where each stratum's reliability
#' is estimated by Cronbach's alpha.
#'
#' Nonparametric case-resampling bootstrap can be used to obtain confidence
#' intervals and standard errors for the overall stratified coefficient as
#' well as for each subscale's alpha.
#'
#' @param data Data frame or matrix of item responses (rows = persons,
#'   columns = items).
#' @param subscales A named list where each element is a character vector of
#'   column names (or numeric indices) belonging to that subscale.
#'   Every column in \code{data} must appear exactly in one subscale.
#'   Each subscale must contain at least 2 items.
#' @param ci Logical. If \code{TRUE} (default), a bootstrap confidence
#'   interval and standard error are computed. If \code{FALSE}, only point
#'   estimates are returned.
#' @param conf.level Confidence level for the intervals. Defaults to 0.95.
#' @param B Number of bootstrap replications. Defaults to 1000.
#' @param type Type of bootstrap interval: \code{"perc"} (percentile) or
#'   \code{"bca"} (bias-corrected and accelerated). Defaults to \code{"perc"}.
#' @param nd Number of decimal places used to round the output. Defaults to 3.
#'
#' @details
#' \strong{Cronbach's alpha (within a subscale)}:
#' For a set of \eqn{k} items, the coefficient is:
#' \deqn{\alpha = \frac{k}{k-1} \left(1 - \frac{\sum_{i=1}^k \sigma_{x_i}^2}{\sigma_X^2}\right),}
#' where \eqn{\sigma_{x_i}^2} is the variance of item \eqn{i} and
#' \eqn{\sigma_X^2} is the variance of the subscale total score.
#'
#' \strong{Stratified Cronbach's alpha}:
#' Assume the test is divided into \eqn{B} subscales (strata). Let
#' \eqn{\sigma_I^2} be the variance of the sum of items in stratum \eqn{I},
#' \eqn{\alpha_I} the alpha reliability of stratum \eqn{I},
#' and \eqn{\sigma_{total}^2} the variance of the total test score.
#' Then the stratified reliability is:
#' \deqn{\alpha_{strat} = 1 - \frac{\sum_{I=1}^B \sigma_I^2 (1 - \alpha_I)}{\sigma_{total}^2}.}
#'
#' \strong{Relationship with other stratified coefficients}:
#' While the Angoff-Feldt coefficient is restricted to tests composed of exactly
#' two congeneric parts, the stratified alpha and the stratified Gilmer-Feldt
#' coefficients extend this logic to \eqn{k} parts. If the subscales are
#' essentially tau-equivalent, stratified alpha is the appropriate choice.
#' If the subscales are congeneric (differing in true score variances),
#' stratified Gilmer-Feldt coefficient is preferred because alpha is negatively
#' biased in that case.
#'
#' Rows with any missing values are removed before estimation; a warning
#' reports the number of rows removed.
#'
#' @return A list with two elements:
#' \itemize{
#'   \item \code{estimates}: A data frame with columns \code{level}
#'         ("Overall" and subscale names), \code{n}, \code{n_items},
#'         \code{coef}, \code{se}, \code{lwr.ci}, and \code{upr.ci}.
#'   \item \code{auxiliary}: A list containing \code{var_total},
#'         \code{cov_scales}, and \code{scale_variances}.
#' }
#'
#' @references
#' Cronbach, L. J., Schönemann, P., & McKie, D. (1965). Alpha coefficients for
#' Stratified-Parallel Tests. \emph{Educational and Psychological Measurement, 25}(2),
#' 291–312. \doi{10.1177/001316446502500201}

#'Rajaratnam, N., Cronbach, L.J. & Gleser, G.C. (1965) Generalizability of
#'stratified-parallel tests. \emph{Psychometrika, 30}, 39-56. \doi{10.1007/BF02289746}
#'
#' @examples
#' \donttest{
#' set.seed(123)
#' data <- data.frame(
#'   i1 = rnorm(100), i2 = rnorm(100), i3 = rnorm(100),
#'   i4 = rnorm(100), i5 = rnorm(100), i6 = rnorm(100)
#' )
#' scales <- list(
#'   Verbal = c("i1","i2","i3"),
#'   Math   = c("i4","i5","i6")
#' )
#' StratifiedAlpha(data, scales, B = 200)
#' }
#'
#' @export
StratifiedAlpha <- function(data,
                            subscales,
                            ci = TRUE,
                            conf.level = 0.95,
                            B = 1000,
                            type = c("perc", "bca"),
                            nd = 3) {

  type <- match.arg(type)
  data <- as.data.frame(data)

  # ---- 1. Missing values ----
  cc <- stats::complete.cases(data)
  if (any(!cc)) {
    warning(sum(!cc), " rows with missing values were removed.")
    data <- data[cc, , drop = FALSE]
  }
  if (nrow(data) < 2) stop("Not enough complete cases (need at least 2).")

  # ---- 2. Validate subscales ----
  if (!is.list(subscales) || length(subscales) < 2) {
    stop("'subscales' must be a list with at least two subscales.")
  }

  subscales <- lapply(subscales, function(idx) {
    if (is.numeric(idx)) {
      if (any(idx < 1 | idx > ncol(data))) stop("Invalid numeric index in subscales.")
      return(colnames(data)[idx])
    } else if (is.character(idx)) {
      return(idx)
    } else {
      stop("Each element of 'subscales' must be numeric indices or column names.")
    }
  })

  all_items <- unlist(subscales)
  if (any(duplicated(all_items))) stop("Items appear in more than one subscale.")
  if (!all(all_items %in% colnames(data))) {
    missing_items <- setdiff(all_items, colnames(data))
    stop("The following items are not in data: ", paste(missing_items, collapse = ", "))
  }
  if (!setequal(all_items, colnames(data))) {
    extra_items <- setdiff(colnames(data), all_items)
    stop("The following columns in data are not assigned to any subscale: ",
         paste(extra_items, collapse = ", "))
  }

  n_items_per_scale <- sapply(subscales, length)
  if (any(n_items_per_scale < 2)) {
    bad <- names(subscales)[n_items_per_scale < 2]
    stop("Each subscale must have at least 2 items. Problematic: ", paste(bad, collapse = ", "))
  }

  scale_names <- names(subscales)
  if (is.null(scale_names)) scale_names <- paste0("Scale", seq_along(subscales))

  if (ci && !requireNamespace("boot", quietly = TRUE)) {
    stop("Package 'boot' is required for confidence intervals.")
  }

  # ---- 3. Core functions ----
  alpha_coef <- function(mat) {
    mat <- as.matrix(mat)
    k <- ncol(mat)
    vars <- apply(mat, 2L, stats::var)
    tot  <- stats::var(rowSums(mat))
    (k / (k - 1)) * (1 - sum(vars) / tot)
  }

  stratified_rho <- function(scale_scores, alpha_per_scale) {
    sigma2_I <- apply(scale_scores, 2, stats::var)
    total_score <- rowSums(scale_scores)
    sigma2_total <- stats::var(total_score)
    1 - sum(sigma2_I * (1 - alpha_per_scale)) / sigma2_total
  }

  # ---- 4. Point estimates ----
  n <- nrow(data)
  scale_scores_point <- matrix(NA, nrow = n, ncol = length(subscales))
  alpha_point <- numeric(length(subscales))

  for (i in seq_along(subscales)) {
    subdata <- data[, subscales[[i]], drop = FALSE]
    alpha_point[i] <- alpha_coef(subdata)
    scale_scores_point[, i] <- rowSums(subdata)
  }
  colnames(scale_scores_point) <- scale_names

  rho_strat_point <- stratified_rho(scale_scores_point, alpha_point)

  # Auxiliar calculations
  aux <- list(
    var_total = round(stats::var(rowSums(scale_scores_point)), nd),
    cov_scales = round(stats::cov(scale_scores_point), nd),
    scale_variances = round(apply(scale_scores_point, 2, stats::var), nd)
  )

  # ---- 5. Bootstrap ----
  se_strat <- NA_real_
  ci_strat_val <- c(NA_real_, NA_real_)
  se_alpha <- rep(NA_real_, length(subscales))
  ci_alpha_val <- matrix(NA_real_, nrow = length(subscales), ncol = 2)

  if (ci) {
    boot_stat <- function(d, indices) {
      d_boot <- d[indices, , drop = FALSE]
      alpha_boot <- numeric(length(subscales))
      scores_boot <- matrix(NA, nrow = n, ncol = length(subscales))
      for (i in seq_along(subscales)) {
        subdata <- d_boot[, subscales[[i]], drop = FALSE]
        alpha_boot[i] <- alpha_coef(subdata)
        scores_boot[, i] <- rowSums(subdata)
      }
      rho_strat_boot <- stratified_rho(scores_boot, alpha_boot)
      c(rho_strat_boot, alpha_boot)
    }

    boot_out <- boot::boot(data = data, statistic = boot_stat, R = B)

    # Standard errors
    se_all <- apply(boot_out$t, 2, stats::sd, na.rm = TRUE)
    se_strat <- se_all[1]
    se_alpha <- se_all[2:(length(subscales) + 1)]

    # CIs
    extract_ci <- function(bt, idx) {
      tryCatch({
        ci_obj <- boot::boot.ci(bt, conf = conf.level, type = type, index = idx)
        if (type == "perc") ci_obj$percent[4:5] else ci_obj$bca[4:5]
      }, error = function(e) c(NA_real_, NA_real_))
    }

    ci_strat_val <- extract_ci(boot_out, 1)
    for (i in seq_along(subscales)) {
      ci_alpha_val[i, ] <- extract_ci(boot_out, 1 + i)
    }
  }

  # ---- 6. Assemble estimates ----
  df_overall <- data.frame(
    level = "Overall",
    n = n,
    n_items = NA_integer_,
    coef = round(rho_strat_point, nd),
    se = round(se_strat, nd),
    lwr.ci = round(ci_strat_val[1], nd),
    upr.ci = round(ci_strat_val[2], nd),
    stringsAsFactors = FALSE
  )

  df_scales <- data.frame(
    level = scale_names,
    n = n,
    n_items = n_items_per_scale,
    coef = round(alpha_point, nd),
    se = round(se_alpha, nd),
    lwr.ci = round(ci_alpha_val[, 1], nd),
    upr.ci = round(ci_alpha_val[, 2], nd),
    stringsAsFactors = FALSE
  )

  estimates <- rbind(df_overall, df_scales)
  rownames(estimates) <- NULL

  # ---- 7. Final Output ----
  list(
    estimates = estimates,
    auxiliary = aux
  )
}
