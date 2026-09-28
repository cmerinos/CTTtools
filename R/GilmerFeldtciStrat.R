#' Gilmer–Feldt Stratified Congeneric Reliability Coefficient with Bootstrap CI
#'
#' @description
#' Computes a stratified version of the Gilmer–Feldt reliability coefficient
#' for a test composed of several congeneric subscales (strata). The overall
#' reliability is obtained using the stratified reliability formula (2.1) from
#' Ogasawara (2009), where each stratum's reliability is estimated by the
#' Gilmer–Feldt coefficient.
#'
#' Nonparametric case-resampling bootstrap can be used to obtain confidence
#' intervals for the overall stratified coefficient as well as for each
#' subscale's Gilmer–Feldt coefficient.
#'
#' @param x Data frame or matrix of item responses (rows = persons, columns = items).
#' @param items.Scale A named list where each element is a character vector of
#'        column names (or numeric indices) belonging to that subscale.
#'        Every column in `x` must appear exactly in one subscale.
#'        Each subscale must contain at least 2 items.
#' @param B Number of bootstrap resamples (default = 2000). Ignored if `ci = FALSE`.
#' @param conf.level Confidence level for the intervals (default = 0.95). Ignored if `ci = FALSE`.
#' @param type Type of bootstrap confidence interval: `"perc"`, `"basic"`, or `"bca"`.
#'        Ignored if `ci = FALSE`.
#' @param nd Number of decimal places for rounding the output (default = 3).
#' @param ci Logical: if `TRUE`, compute bootstrap confidence intervals;
#'        if `FALSE` (default), return only point estimates (no bootstrap).
#'
#' @details
#' \strong{Gilmer–Feldt coefficient (within a subscale)}:
#' For a set of \eqn{k} congeneric items, let \eqn{\mathbf{S}} be the sample
#' covariance matrix. Define the total sum of all elements \eqn{T = \mathbf{1}'\mathbf{S}\mathbf{1}},
#' and the vector of row sums off the diagonal \eqn{r_i = \sum_{j \neq i} s_{ij}}.
#' Let \eqn{r_{(k)}} be the largest of these row sums. Then the Gilmer–Feldt
#' reliability is:
#' \deqn{\rho_{GF} = \frac{Q}{Q-W} \cdot \frac{\sum_{i=1}^k r_i}{T},}
#' where \eqn{D_i = 1} if \eqn{r_i = r_{(k)}}, else
#' \eqn{D_i = (r_i - r_{\text{key}})/(r_{(k)}-r_{\text{key}})} with
#' \eqn{r_{\text{key}}} being the row sum of the item having the smallest
#' off‑diagonal sum among those with non‑maximum \eqn{r_i}. Then
#' \eqn{W = \sum D_i^2} and \eqn{Q = (\sum D_i)^2}.
#'
#' \strong{Stratified Gilmer–Feldt coefficient}:
#' Assume the test is divided into \eqn{B} subscales (strata). Let
#' \eqn{\sigma_I^2} be the variance of the sum of items in stratum \eqn{I},
#' \eqn{\rho_{GF(I)}} the Gilmer–Feldt reliability of stratum \eqn{I},
#' and \eqn{\sigma_{total}^2} the variance of the total test score
#' (sum of all items). Then the stratified reliability is:
#' \deqn{\rho_{GF\_strat} = 1 - \frac{\sum_{I=1}^B \sigma_I^2 (1 - \rho_{GF(I)})}{\sigma_{total}^2}.}
#' This formula follows the logic of stratified alpha (Cronbach et al., 1965;
#' Rajaratnam et al., 1965; Feldt & Brennan, 1989) but substitutes the
#' Gilmer–Feldt coefficient for alpha within each stratum.
#'
#' \strong{Bootstrap procedure (when `ci = TRUE`)}:
#' A nonparametric case‑resampling bootstrap is performed with \eqn{B}
#' replications. In each replication, a simple random sample with replacement
#' of the same size as the original data is drawn from the rows of \code{x}.
#' For that resampled dataset, the Gilmer–Feldt coefficient is computed for
#' every subscale, and the stratified coefficient is calculated using the
#' formula above. This yields a bootstrap distribution for the overall
#' stratified reliability and for each subscale’s reliability.
#' Confidence intervals are obtained using the \code{boot.ci} function with
#' the chosen \code{type} (`"perc"`, `"basic"` or `"bca"`).
#'
#' All rows with missing values are removed before analysis
#' (via \code{complete.cases}).
#'
#' @return A list with three components:
#' \item{GFrho.strat}{Data frame with the overall stratified reliability estimate
#'        and (if `ci = TRUE`) its bootstrap confidence interval.}
#' \item{GFrho.scales}{Data frame with each subscale's name, number of items,
#'        Gilmer–Feldt reliability estimate, and (if `ci = TRUE`) its CI.}
#' \item{Auxiliar}{List containing intermediate results (rounded to `nd` decimals):
#'        - \code{var_total}: variance of the total score
#'        - \code{cov_scales}: covariance matrix of subscale total scores
#'        - \code{scale_variances}: variances of subscale total scores}
#'
#' @references
#' Cronbach, L. J., Schönemann, P., & McKie, D. (1965). Alpha coefficients for
#' stratified-parallel tests. *Educational and Psychological Measurement*, 25(2), 291–312.
#'
#' Feldt, L. S., & Brennan, R. L. (1989). Reliability. In R. L. Linn (Ed.),
#' *Educational measurement* (3rd ed., pp. 105–146). New York: Macmillan.
#'
#' Gilmer, J. S., & Feldt, L. S. (1983). Reliability estimation for a test with
#' parts of unknown lengths. *Psychometrika*, 48(1), 99–111.
#'
#' Ogasawara, H. (2009). Stratified coefficients of reliability and their sampling
#' behavior under nonnormality. *Behaviormetrika*, 36(1), 49–73.
#' \doi{10.2333/bhmk.36.49}
#'
#' Rajaratnam, N., Cronbach, L. J., & Gleser, G. C. (1965). Generalizability of
#' stratified-parallel tests. *Psychometrika*, 30(1), 39–56.
#'
#' @examples
#' \donttest{
#' # Create a small dataset with 6 items, two subscales of 3 items each
#' set.seed(123)
#' data <- data.frame(
#'   i1 = rnorm(100), i2 = rnorm(100), i3 = rnorm(100),
#'   i4 = rnorm(100), i5 = rnorm(100), i6 = rnorm(100)
#' )
#' scales <- list(
#'   Verbal = c("i1","i2","i3"),
#'   Math   = c("i4","i5","i6")
#' )
#' # Point estimates only (fast)
#' result <- GilmerFeldtciStrat(data, scales, ci = FALSE)
#' print(result)
#'
#' # With bootstrap CIs
#' \dontrun{
#' result_ci <- GilmerFeldtciStrat(data, scales, ci = TRUE, B = 500)
#' print(result_ci)
#' }
#' }
#'
#'@importFrom stats approx var
#'
#' @export
GilmerFeldtciStrat <- function(x,
                               items.Scale,
                               B = 2000,
                               conf.level = 0.95,
                               type = c("perc", "basic", "bca"),
                               nd = 3,
                               ci = FALSE) {

  type <- match.arg(type)

  # ---------- 1. Data preparation and validation ----------
  x <- as.data.frame(x)
  complete <- stats::complete.cases(x)
  if (any(!complete)) {
    warning(sum(!complete), " rows with missing values were removed.")
    x <- x[complete, , drop = FALSE]
  }
  if (nrow(x) < 2) stop("Not enough complete cases (need at least 2).")

  if (!is.list(items.Scale) || length(items.Scale) < 2) {
    stop("items.Scale must be a list with at least two subscales.")
  }

  # Convert numeric indices to column names
  items.Scale <- lapply(items.Scale, function(idx) {
    if (is.numeric(idx)) {
      if (any(idx < 1 | idx > ncol(x))) stop("Invalid numeric index in items.Scale.")
      return(colnames(x)[idx])
    } else if (is.character(idx)) {
      return(idx)
    } else {
      stop("Each element of items.Scale must be numeric indices or column names.")
    }
  })

  all_items <- unlist(items.Scale)
  if (any(duplicated(all_items))) {
    stop("Items appear in more than one subscale. No overlap allowed.")
  }
  if (!all(all_items %in% colnames(x))) {
    missing_items <- setdiff(all_items, colnames(x))
    stop("The following items are not in x: ", paste(missing_items, collapse = ", "))
  }
  if (!setequal(all_items, colnames(x))) {
    extra_items <- setdiff(colnames(x), all_items)
    stop("The following columns in x are not assigned to any subscale: ",
         paste(extra_items, collapse = ", "))
  }

  n_items_per_scale <- sapply(items.Scale, length)
  if (any(n_items_per_scale < 2)) {
    bad <- names(items.Scale)[n_items_per_scale < 2]
    stop("Each subscale must have at least 2 items. Problematic: ",
         paste(bad, collapse = ", "))
  }

  scale_names <- names(items.Scale)
  if (is.null(scale_names)) scale_names <- paste0("Scale", seq_along(items.Scale))

  # ---------- 2. Core functions ----------
  GFcoef <- function(mat) {
    mat <- as.matrix(mat)
    if (ncol(mat) < 2) return(NA_real_)
    m <- stats::cov(mat, use = "pairwise.complete.obs")
    k <- nrow(m)
    total <- sum(m)
    nondiag <- rowSums(m) - diag(m)
    key_row <- m[order(nondiag)[k], ]
    max_nd  <- max(nondiag)
    D <- ifelse(nondiag == max_nd, 1, (nondiag - key_row) / (max_nd - key_row))
    W <- sum(D^2)
    Q <- (sum(D))^2
    (Q / (Q - W)) * (sum(nondiag) / total)
  }

  stratified_rho <- function(scale_scores, gf_per_scale) {
    sigma2_I <- apply(scale_scores, 2, stats::var, na.rm = TRUE)
    total_score <- rowSums(scale_scores)
    sigma2_total <- stats::var(total_score, na.rm = TRUE)
    1 - sum(sigma2_I * (1 - gf_per_scale)) / sigma2_total
  }

  # ---------- 3. Point estimates ----------
  data_mat <- as.matrix(x)
  n <- nrow(data_mat)

  scale_scores_point <- matrix(NA, nrow = n, ncol = length(items.Scale))
  gf_point <- numeric(length(items.Scale))
  for (i in seq_along(items.Scale)) {
    items_this <- items.Scale[[i]]
    subdata <- data_mat[, items_this, drop = FALSE]
    gf_point[i] <- GFcoef(subdata)
    scale_scores_point[, i] <- rowSums(subdata)
  }
  colnames(scale_scores_point) <- scale_names

  rho_strat_point <- stratified_rho(scale_scores_point, gf_point)

  # Auxiliar calculations (without temporal large matrix)
  aux <- list(
    var_total = stats::var(rowSums(scale_scores_point)),
    cov_scales = stats::cov(scale_scores_point),
    scale_variances = apply(scale_scores_point, 2, stats::var)
  )

  # Round aux elements to nd
  aux$var_total <- round(aux$var_total, nd)
  aux$cov_scales <- round(aux$cov_scales, nd)
  aux$scale_variances <- round(aux$scale_variances, nd)

  # ---------- 4. Bootstrap (if requested) ----------
  if (ci) {
    if (!requireNamespace("boot", quietly = TRUE)) {
      stop("Package 'boot' is required for confidence intervals. Please install it.")
    }

    boot_stat <- function(d, indices) {
      d_boot <- d[indices, , drop = FALSE]
      gf_boot <- numeric(length(items.Scale))
      scores_boot <- matrix(NA, nrow = n, ncol = length(items.Scale))
      for (i in seq_along(items.Scale)) {
        items_this <- items.Scale[[i]]
        subdata <- d_boot[, items_this, drop = FALSE]
        gf_boot[i] <- GFcoef(subdata)
        scores_boot[, i] <- rowSums(subdata)
      }
      colnames(scores_boot) <- scale_names
      rho_strat_boot <- stratified_rho(scores_boot, gf_boot)
      c(rho_strat_boot, gf_boot)
    }

    boot_out <- boot::boot(data = data_mat, statistic = boot_stat, R = B)

    # Overall stratified CI
    ci_strat <- boot::boot.ci(boot_out, conf = conf.level, type = type, index = 1)
    if (type == "perc") {
      lwr_strat <- ci_strat$percent[4]
      upr_strat <- ci_strat$percent[5]
    } else if (type == "basic") {
      lwr_strat <- ci_strat$basic[4]
      upr_strat <- ci_strat$basic[5]
    } else {
      lwr_strat <- ci_strat$bca[4]
      upr_strat <- ci_strat$bca[5]
    }

    # CIs for each subscale
    gf_lwr <- numeric(length(items.Scale))
    gf_upr <- numeric(length(items.Scale))
    for (i in 1:length(items.Scale)) {
      ci_i <- boot::boot.ci(boot_out, conf = conf.level, type = type, index = 1 + i)
      if (type == "perc") {
        gf_lwr[i] <- ci_i$percent[4]
        gf_upr[i] <- ci_i$percent[5]
      } else if (type == "basic") {
        gf_lwr[i] <- ci_i$basic[4]
        gf_upr[i] <- ci_i$basic[5]
      } else {
        gf_lwr[i] <- ci_i$bca[4]
        gf_upr[i] <- ci_i$bca[5]
      }
    }

    # Build output data frames with CIs
    df_strat <- data.frame(
      N = n,
      coef = round(rho_strat_point, nd),
      lwr.ci = round(lwr_strat, nd),
      upr.ci = round(upr_strat, nd)
    )
    df_scales <- data.frame(
      scale = scale_names,
      n_items = n_items_per_scale,
      coef = round(gf_point, nd),
      lwr.ci = round(gf_lwr, nd),
      upr.ci = round(gf_upr, nd)
    )

  } else {
    # No bootstrap: point estimates only, no CI columns
    df_strat <- data.frame(
      N = n,
      coef = round(rho_strat_point, nd)
    )
    df_scales <- data.frame(
      scale = scale_names,
      n_items = n_items_per_scale,
      coef = round(gf_point, nd)
    )
  }

  list(
    GFrho.strat = df_strat,
    GFrho.scales = df_scales,
    Auxiliar = aux
  )
}
