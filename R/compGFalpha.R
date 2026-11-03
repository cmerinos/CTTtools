#' Bootstrap Comparison of Gilmer-Feldt vs alpha Reliability Coefficients (Difference or Ratio)
#'
#' @description
#' Computes and statistically compares two reliability coefficients (e.g., 
#' Gilmer-Feldt congeneric vs. Cronbach's alpha tau-equivalent) calculated on 
#' the exact same sample. Because classical tests (like Fisher's Z) assume 
#' independence and cannot be used for dependent coefficients derived from the 
#' same variance-covariance matrix, this function uses nonparametric 
#' case-resampling bootstrap to estimate the sampling distribution of either 
#' the raw difference (\code{rho1 - rho2}) or the ratio (\code{rho1 / rho2}).
#'
#' @usage
#' compGFalpha(data, 
#'                     rho1 = c("GF", "alpha"), 
#'                     rho2 = c("GF", "alpha"), 
#'                     comparison = c("dif", "ratio"), 
#'                     ci = FALSE, 
#'                     conf.level = 0.95, 
#'                     B = 2000, 
#'                     typeCI = c("perc", "norm", "bca"),
#'                     nullVal = NULL)
#'
#' @param data A data frame or matrix of item responses (persons x items).
#' @param rho1 Character string specifying the larger/theoretical coefficient. 
#'   Options: \code{"GF"} (Gilmer-Feldt) or \code{"alpha"}.
#' @param rho2 Character string specifying the smaller/baseline coefficient. 
#'   Options: \code{"GF"} or \code{"alpha"}. Must be different from \code{rho1}.
#' @param comparison Character string specifying the comparison metric. 
#'   \code{"dif"} for raw difference (\code{rho1 - rho2}), 
#'   \code{"ratio"} for proportion (\code{rho1 / rho2}).
#' @param ci Logical. If \code{TRUE}, calculates bootstrap confidence intervals, 
#'   standard error, and p-value. Defaults to \code{FALSE}.
#' @param conf.level Confidence level for the interval. Defaults to \code{0.95}.
#' @param B Number of bootstrap resamples. Defaults to \code{2000}.
#' @param typeCI Type of bootstrap confidence interval if \code{ci = TRUE}. 
#'   Options: \code{"perc"} (percentile), \code{"norm"} (normal), 
#'   or \code{"bca"} (bias-corrected and accelerated). Defaults to \code{"perc"}.
#' @param nullVal The null hypothesis value for the comparison. If \code{NULL} 
#'   (default), it automatically sets \code{0} for \code{"dif"} and \code{1} 
#'   for \code{"ratio"}. The user can override this (e.g., set \code{nullVal = 1.05} 
#'   to test if the ratio is significantly greater than a 5% increase).
#'
#' @details
#' \strong{Statistical Logic regarding SE and p-value:}
#' 
#' To avoid the "inference inconsistency" problem in bootstrapping, the 
#' standard error (\code{s.e.}) and \code{p.value} are decoupled from the 
#' construction of non-parametric Confidence Intervals.
#' \itemize{
#'   \item \strong{Standard Error (s.e.):} Reported purely as a descriptive 
#'     measure of sampling variability (the standard deviation of the 
#'     \code{B} bootstrap estimates). It is \emph{not} used to construct the 
#'     CIs or calculate the p-value, thus avoiding inappropriate normality 
#'     assumptions for skewed distributions (like the ratio).
#'   \item \strong{p-value:} Calculated empirically directly from the bootstrap 
#'     distribution (percentile method) by counting the proportion of 
#'     bootstrap estimates that fall beyond the \code{nullVal}. This ensures 
#'     conceptual consistency even when the user requests a \code{"bca"} 
#'     interval (as true BCa p-values are mathematically complex and not 
#'     natively supported by standard bootstrap algorithms).
#'   \item \strong{Sig:} A logical indicator of significance based on whether 
#'     the calculated CI crosses the \code{nullVal}.
#' }
#'
#' @return A data frame with the following columns:
#' \describe{
#'   \item{Coef1}{Name of the first coefficient (e.g., "GF").}
#'   \item{Est1}{Point estimate of the first coefficient.}
#'   \item{Coef2}{Name of the second coefficient (e.g., "alpha").}
#'   \item{Est2}{Point estimate of the second coefficient.}
#'   \item{Comparison}{Type of comparison performed ("Difference" or "Ratio").}
#'   \item{Point.Est}{The point estimate of the difference or ratio.}
#'   \item{s.e.}{Bootstrap standard error (descriptive). Only if \code{ci = TRUE}.}
#'   \item{p.value}{Empirical bootstrap p-value. Only if \code{ci = TRUE}.}
#'   \item{lwr.ci}{Lower bound of the confidence interval. Only if \code{ci = TRUE}.}
#'   \item{upr.ci}{Upper bound of the confidence interval. Only if \code{ci = TRUE}.}
#'   \item{null.val}{The null hypothesis value used for testing.}
#'   \item{Sig}{Logical. \code{TRUE} if the CI does not contain the null value. 
#'     Only if \code{ci = TRUE}.}
#' }
#'
#' @references
#' Efron, B., & Tibshirani, R. J. (1993). \emph{An introduction to the bootstrap}. 
#'   Chapman and Hall/CRC.
#'
#' Gilmer, J. S., & Feldt, L. S. (1983). Reliability estimation for a test 
#'   with parts of unknown lengths. \emph{Psychometrika, 48}(1), 99–111.
#'
#' Cho, E. (2016). Making reliability reliable: A systematic approach to 
#'   reliability coefficients. \emph{Organizational Research Methods, 19}(4), 651–682.
#'
#' @examples
#' \donttest{
#' # Simulate congeneric data
#' set.seed(123)
#' 
#' library(MASS)
#' sigma <- matrix(c(1, 0.5, 0.4, 
#'                   0.5, 1, 0.3, 
#'                   0.4, 0.3, 1), nrow = 3)
#'                   
#' dat <- as.data.frame(MASS::mvrnorm(n = 150, mu = c(0,0,0), Sigma = sigma))
#'
#' # Simple point estimate comparison (Ratio)
#' compGFalpha(data = dat, rho1 = "GF", rho2 = "alpha", comparison = "ratio")
#'
#' # Full inferential comparison (Difference) with BCa intervals
#' compGFalpha(data = dat, rho1 = "GF", rho2 = "alpha", 
#'                     comparison = "dif", ci = TRUE, typeCI = "bca", B = 1000)
#' }
#'
#' @export
compGFalpha <- function(data, 
                                rho1 = c("GF", "alpha"), 
                                rho2 = c("GF", "alpha"), 
                                comparison = c("dif", "ratio"), 
                                ci = FALSE, 
                                conf.level = 0.95, 
                                B = 2000, 
                                typeCI = c("perc", "norm", "bca"),
                                nullVal = NULL) {
  
  # --- Argument matching and validation ---
  rho1 <- match.arg(rho1)
  rho2 <- match.arg(rho2)
  comparison <- match.arg(comparison)
  typeCI <- match.arg(typeCI)
  
  if (rho1 == rho2) stop("rho1 and rho2 must be different coefficients.")
  data <- as.data.frame(data)
  if (ncol(data) < 2) stop("Data must have at least 2 items (columns).")
  
  # --- Internal calculation functions ---
  calc_GF <- function(x) {
    x <- as.matrix(x)
    m <- stats::cov(x, use = "pairwise.complete.obs")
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
  
  calc_alpha <- function(x) {
    x <- as.matrix(x)
    vars <- apply(x, 2L, var, na.rm = TRUE)
    total_var <- stats::var(rowSums(x, na.rm = TRUE), na.rm = TRUE)
    k <- ncol(x)
    (k / (k - 1L)) * (1 - sum(vars) / total_var)
  }
  
  get_coef <- function(d, type) {
    if (type == "GF") return(calc_GF(d))
    if (type == "alpha") return(calc_alpha(d))
  }
  
  # --- Point estimates on the original sample ---
  est_rho1 <- get_coef(data, rho1)
  est_rho2 <- get_coef(data, rho2)
  
  if (comparison == "dif") {
    point_est <- est_rho1 - est_rho2
    comp_label <- "Difference"
    if (is.null(nullVal)) nullVal <- 0
  } else {
    point_est <- est_rho1 / est_rho2
    comp_label <- "Ratio"
    if (is.null(nullVal)) nullVal <- 1
  }
  
  # --- Case without Confidence Interval ---
  if (!ci) {
    out <- data.frame(
      Coef1 = rho1,
      Est1 = est_rho1,
      Coef2 = rho2,
      Est2 = est_rho2,
      Comparison = comp_label,
      Point.Est = point_est,
      null.val = nullVal
    )
    return(out)
  }
  
  # --- Case with Bootstrap CI, SE, and Empirical p-value ---
  boot_stat <- function(d, indices, r1, r2, comp) {
    d_boot <- d[indices, , drop = FALSE]
    v1 <- get_coef(d_boot, r1)
    v2 <- get_coef(d_boot, r2)
    if (comp == "dif") return(v1 - v2)
    if (comp == "ratio") return(v1 / v2)
  }
  
  bt <- boot::boot(data = data, statistic = boot_stat, R = B, 
                   r1 = rho1, r2 = rho2, comp = comparison)
  
  # Standard Error (Descriptive, assumes no distributional shape)
  se <- stats::sd(bt$t, na.rm = TRUE)
  
  # Empirical p-value (Count method, consistent with percentile logic)
  prop_leq <- mean(bt$t <= nullVal, na.rm = TRUE)
  prop_geq <- mean(bt$t >= nullVal, na.rm = TRUE)
  p_val <- 2 * min(prop_leq, prop_geq)
  p_val <- min(p_val, 1) # Cap at 1 to avoid floating point artifacts
  
  # Extract Confidence Interval
  ci_obj <- boot::boot.ci(bt, conf = conf.level, type = typeCI)
  
  if (typeCI == "perc") {
    lwr <- ci_obj$percent[4]
    upr <- ci_obj$percent[5]
  } else if (typeCI == "norm") {
    lwr <- ci_obj$norm[2]
    upr <- ci_obj$norm[3]
  } else if (typeCI == "bca") {
    lwr <- ci_obj$bca[4]
    upr <- ci_obj$bca[5]
  }
  
  # Significance evaluation
  significant <- !(lwr <= nullVal & upr >= nullVal)
  
  # --- Format output with exact requested labels ---
  out <- data.frame(
    Coef1 = rho1,
    Est1 = est_rho1,
    Coef2 = rho2,
    Est2 = est_rho2,
    Comparison = comp_label,
    Point.Est = point_est,
    s.e. = se,
    p.value = p_val,
    lwr.ci = lwr,
    upr.ci = upr,
    null.val = nullVal,
    Sig = significant
  )
  
  return(out)
}