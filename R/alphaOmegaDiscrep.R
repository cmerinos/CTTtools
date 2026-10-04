#' Alpha-Omega Discrepancy and Related Statistics
#'
#' @description
#' Computes the population discrepancy between Cronbach's alpha and
#' McDonald's omega (composite reliability) for unidimensional congeneric
#' measures, along with the Raykov upper bound, mean loading, loading
#' dispersion, and correction factors for standardized effect sizes
#' (correlations, Cohen's d, and standardized regression coefficients).
#' The function automatically detects the type of input: a fitted
#' \code{lavaan} object, a vector of loadings and residual variances, or
#' a vector of loadings only.
#'
#' @param x Either a fitted \code{lavaan} object from a unidimensional
#'   confirmatory factor analysis, or a numeric vector of factor loadings
#'   (with the factor variance fixed to 1). If a \code{lavaan} object is
#'   supplied, the model must contain a single latent factor.
#' @param psi Optional numeric vector of residual variances (same length as
#'   \code{x}) when \code{x} is a numeric vector of loadings. If provided,
#'   the function computes exact alpha, omega, and discrepancy. If missing
#'   and \code{x} is numeric, only the Raykov upper bound, mean loading,
#'   and loading dispersion are returned.
#' @param r.sim Optional numeric value. A hypothetical true (population)
#'   correlation between the latent factor and an external variable.
#'   If provided, the function returns the correlation that would be
#'   obtained after attenuation correction using alpha instead of omega,
#'   along with the absolute and percentage bias.
#' @param d.sim Optional numeric value. A hypothetical true (population)
#'   standardized mean difference (Cohen's d). If provided, the function
#'   returns the value that would be obtained after attenuation correction
#'   using alpha instead of omega, along with the absolute and percentage
#'   bias.
#' @param b.sim Optional numeric value. A hypothetical true (population)
#'   standardized regression coefficient. If provided, the function returns
#'   the value that would be obtained after attenuation correction using
#'   alpha instead of omega, along with the absolute and percentage bias.
#'
#' @return A named list with up to three components:
#' \describe{
#'   \item{\code{$Basic}}{Always present. Contains \code{k},
#'     \code{lambda.mean}, and \code{lambda.dispersion}. If residual
#'     variances are available, also contains \code{alpha} and
#'     \code{omega}.}
#'   \item{\code{$Discrepancy}}{Always present. Contains
#'     \code{raykov.upper.bound}. If residual variances are available,
#'     also contains \code{discrepancy}, \code{ratio.omega.alpha},
#'     \code{ratio.alpha.omega}, and \code{relative.bias}.}
#'   \item{\code{$Impact}}{Present only if at least one of \code{r.sim},
#'     \code{d.sim}, or \code{b.sim} is provided and residual variances
#'     are available. Contains one or more sublists (\code{$Impact.r},
#'     \code{$Impact.d}, \code{$Impact.beta}), each with the simulated
#'     true effect, its alpha-corrected and omega-corrected values, and
#'     the absolute and percentage bias.}
#' }
#'
#' @details
#' \strong{Model and notation.}
#' Let \eqn{\lambda_i} denote the factor loading of item \eqn{i}
#' (\eqn{i = 1, \ldots, k}) under the parameterization in which the
#' factor variance equals 1, and let \eqn{\psi_i} denote its residual
#' variance. The sum score is \eqn{S = \sum_i X_i}. The following
#' quantities are computed under the unidimensional congeneric model:
#'
#' \itemize{
#'   \item \strong{Omega} (McDonald, 1999, eq. 4; Lucke, 2005, eq. 5;
#'     Robitzsch, 2026, eq. 4):
#'     \deqn{\omega = \frac{(\sum_i \lambda_i)^2}{(\sum_i \lambda_i)^2
#'       + \sum_i \psi_i}.}
#'   \item \strong{Alpha} (Cronbach, 1951; Robitzsch, 2026, eq. 5):
#'     \deqn{\alpha = \frac{k}{k-1}\left(1 -
#'       \frac{\sum_i (\lambda_i^2 + \psi_i)}{\mathrm{Var}(S)}\right),
#'       \quad \mathrm{Var}(S) = (\textstyle\sum_i \lambda_i)^2
#'       + \sum_i \psi_i.}
#'   \item \strong{Discrepancy} (Raykov, 1997, eq. 9; Lucke, 2005, eq.
#'     18; Robitzsch, 2026, eq. 7):
#'     \deqn{\delta = \omega - \alpha
#'       = \frac{k \sum_i \psi_i (\lambda_i - \bar{\lambda})^2}
#'       {(k-1)\,\mathrm{Var}(S)}.}
#'   \item \strong{Raykov upper bound} (Raykov, 1997, eq. 31): a
#'     conservative upper limit on \eqn{\delta} that requires only the
#'     loadings,
#'     \deqn{\mathrm{UB} = \frac{m}{(k-1)\bar{\lambda}^2}, \quad
#'       m = \frac{1}{k}\sum_i (\lambda_i - \bar{\lambda})^2.}
#'     A small value (e.g., \eqn{< 0.05}) suggests that alpha is
#'     unlikely to underestimate reliability severely. A large value
#'     indicates that the exact discrepancy should be examined when
#'     residual variances are available.
#'   \item \strong{Correction ratios}: \eqn{\sqrt{\omega/\alpha}} is the
#'     factor by which an attenuated standardized effect must be
#'     multiplied when correcting with alpha; \eqn{\sqrt{\alpha/\omega}}
#'     is its reciprocal.
#' }
#'
#' \strong{Impact of using alpha instead of omega on standardized
#' effects.}
#' Under the congeneric model, any standardized effect
#' (correlation, Cohen's \eqn{d}, or standardized regression
#' coefficient) involving the scale as \emph{predictor} is attenuated
#' by the factor \eqn{\sqrt{\omega}} when the outcome is measured
#' without error (Spearman, 1904; Lord & Novick, 1968). Correcting
#' with alpha instead of omega therefore yields a value inflated by
#' \eqn{\sqrt{\omega/\alpha}}:
#' \deqn{\text{effect}_{\alpha} = \text{effect}_{\text{true}}
#'   \sqrt{\omega/\alpha}, \quad
#'   \text{effect}_{\omega} = \text{effect}_{\text{true}}.}
#' The absolute bias is \eqn{\text{effect}_{\text{true}}
#' (\sqrt{\omega/\alpha} - 1)}, and the percentage bias is
#' \eqn{100(\sqrt{\omega/\alpha} - 1)}, which is identical for all
#' effect-size measures. The argument \code{b.sim} refers specifically
#' to a standardized regression coefficient in which the scale is the
#' predictor and the outcome is assumed to be measured reliably;
#' the correction reported is \eqn{b_{\text{true}}\sqrt{\omega/\alpha}}.
#' The approximation is first-order (Robitzsch, 2026, eq. 12).
#'
#' @note
#' A bootstrap-based extension for the Gilmer-Feldt coefficient
#' (Gilmer & Feldt, 1983; Feldt & Charter, 2003; Feldt, 2004) is
#' planned as a separate implementation. Under the congeneric model
#' in the population, the Gilmer-Feldt coefficient equals omega; the
#' bootstrap version will quantify sampling variability of that
#' equivalence.
#'
#' @references
#' Cronbach, L. J. (1951). Coefficient alpha and the internal structure
#' of tests. \emph{Psychometrika, 16}(3), 297--334.
#'
#' Feldt, L. S. (2004). Estimating the reliability of a test battery
#' composite or a test score based on weighted item scoring.
#' \emph{Measurement and Evaluation in Counseling and Development,
#' 37}(3), 184--190.
#'
#' Feldt, L. S., & Charter, R. A. (2003). Estimation of internal
#' consistency reliability when test parts vary in effective length.
#' \emph{Measurement and Evaluation in Counseling and Development,
#' 36}(1), 23--27.
#'
#' Gilmer, J. S., & Feldt, L. S. (1983). Reliability estimation for a
#' test with parts of unknown lengths. \emph{Psychometrika, 48}(1),
#' 99--111.
#'
#' Lord, F. M., & Novick, M. R. (1968). \emph{Statistical theories of
#' mental test scores}. Addison-Wesley.
#'
#' Lucke, J. F. (2005). The alpha and the omega of congeneric test
#' theory: An extension of reliability and internal consistency to
#' heterogeneous tests. \emph{Applied Psychological Measurement,
#' 29}(1), 65--81.
#'
#' McDonald, R. P. (1999). \emph{Test theory: A unified treatment}.
#' Lawrence Erlbaum.
#'
#' Raykov, T. (1997). Scale reliability, Cronbach's coefficient alpha,
#' and violations of essential tau-equivalence with fixed congeneric
#' components. \emph{Multivariate Behavioral Research, 32}(4),
#' 329--353.
#'
#' Robitzsch, A. (2026). Sum scores and reliability-adjusted
#' regression: A commentary on Raykov and Zhang (2025).
#' \emph{Psychology International, 8}(1), 8.
#'
#' Spearman, C. (1904). The proof and measurement of association
#' between two things. \emph{American Journal of Psychology, 15}(1),
#' 72--101.
#'
#' @examples
#' \donttest{
#' # --- Simulate a small dataset: n = 100, k = 4 items ---
#' set.seed(123)
#' n <- 100
#' lambda_true <- c(0.80, 0.90, 1.00, 0.70)
#' psi_true    <- c(0.36, 0.19, 0.00, 0.51)
#' F           <- rnorm(n, 0, 1)
#' X <- sapply(seq_along(lambda_true), function(i) {
#'   lambda_true[i] * F + rnorm(n, 0, sqrt(psi_true[i]))
#' })
#' colnames(X) <- paste0("X", 1:4)
#' dat <- as.data.frame(X)
#'
#' # --- Example 1: fitted lavaan object ---
#' if (requireNamespace("lavaan", quietly = TRUE)) {
#'   fit <- lavaan::sem("F =~ X1 + X2 + X3 + X4",
#'                      data = dat, std.lv = TRUE)
#'   res1 <- alphaOmegaDiscrep(fit,
#'                                   r.sim = 0.40,
#'                                   d.sim = 0.50,
#'                                   b.sim = 0.30)
#'   str(res1)
#' }
#'
#' # --- Example 2: loadings and residual variances ---
#' lambda_est <- c(0.79, 0.88, 0.98, 0.72)
#' psi_est    <- c(0.38, 0.22, 0.04, 0.48)
#' res2 <- alphaOmegaDiscrep(lambda_est, psi = psi_est,
#'                                 r.sim = 0.40)
#' str(res2)
#'
#' # --- Example 3: only loadings (upper bound and dispersion) ---
#' res3 <- alphaOmegaDiscrep(lambda_est)
#' str(res3)
#' }
#'
#' @export
alphaOmegaDiscrep <- function(x, psi = NULL,
                                    r.sim = NULL, d.sim = NULL, b.sim = NULL) {

  # ===========================================================================
  # 1. INPUT DETECTION AND PARAMETER EXTRACTION
  # ===========================================================================

  if (inherits(x, "lavaan")) {
    # --- Mode 1: fitted lavaan object ---
    par <- lavaan::parameterEstimates(x)

    # Extract loadings (op = "=~"); lhs = latent variable, rhs = indicator
    load_rows <- par[par$op == "=~", , drop = FALSE]
    if (nrow(load_rows) == 0L) {
      stop("No factor loadings found in the 'lavaan' object.")
    }
    latents <- unique(load_rows$lhs)
    if (length(latents) > 1L) {
      stop("Only unidimensional models (a single latent factor) are supported.")
    }
    indicators <- load_rows$rhs
    lambda_raw <- load_rows$est
    names(lambda_raw) <- indicators

    # Extract residual variances (op = "~~", lhs == rhs, indicator)
    res_rows <- par[par$op == "~~" & par$lhs == par$rhs &
                      par$lhs %in% indicators, , drop = FALSE]
    if (nrow(res_rows) == 0L) {
      stop("Residual variances for the indicators could not be extracted.")
    }
    psi_vec <- res_rows$est
    names(psi_vec) <- res_rows$lhs
    psi_vec <- psi_vec[indicators]  # align with loadings

    # Extract factor variance (may be absent if std.lv = TRUE)
    phi_rows <- par[par$op == "~~" & par$lhs == latents &
                      par$rhs == latents, , drop = FALSE]
    phi <- if (nrow(phi_rows) > 0L) phi_rows$est[1L] else 1

    # Rescale loadings so that Var(F) = 1 (required by the discrepancy
    # formulas that assume lambda_i are "construct loadings" with factor
    # variance equal to 1). Residual variances are unaffected.
    lambda <- lambda_raw * sqrt(phi)

  } else if (is.numeric(x)) {
    # --- Mode 2 or 3: numeric vector of loadings ---
    lambda <- x
    if (is.null(names(lambda))) {
      names(lambda) <- paste0("X", seq_along(lambda))
    }
    if (!is.null(psi)) {
      if (!is.numeric(psi) || length(psi) != length(lambda)) {
        stop("'psi' must be a numeric vector of the same length as 'x'.")
      }
      if (is.null(names(psi))) names(psi) <- names(lambda)
      psi_vec <- psi[names(lambda)]
    } else {
      psi_vec <- NULL
    }

  } else {
    stop("'x' must be a 'lavaan' object or a numeric vector of loadings.")
  }

  # Minimum of two items is required (k - 1 appears in denominators)
  k <- length(lambda)
  if (k < 2L) stop("At least two items are required.")

  # ===========================================================================
  # 2. BASIC STATISTICS: k, mean loading, loading dispersion
  # ===========================================================================

  lambda_mean <- mean(lambda)
  # Dispersion m = (1/k) * sum((lambda_i - lambda_mean)^2); see Raykov (1997,
  # eq. 31) and Robitzsch (2026, eq. 7, term inside the sum).
  lambda_dispersion <- mean((lambda - lambda_mean)^2)

  out <- list()
  out$Basic <- list(
    k                 = k,
    lambda.mean       = lambda_mean,
    lambda.dispersion = lambda_dispersion
  )

  # ===========================================================================
  # 3. DISCREPANCY STATISTICS
  # ===========================================================================

  # Raykov's upper bound (Raykov, 1997, eq. 31):
  # UB = m / ((k - 1) * lambda_mean^2). Always computable from loadings.
  raykov_ub <- lambda_dispersion / ((k - 1) * lambda_mean^2)
  out$Discrepancy <- list(raykov.upper.bound = raykov_ub)

  # Exact discrepancy requires residual variances
  if (!is.null(psi_vec)) {

    # Var(S) = (sum lambda)^2 + sum psi  (model-implied variance of the sum)
    sum_lambda <- sum(lambda)
    sum_psi    <- sum(psi_vec)
    var_S      <- sum_lambda^2 + sum_psi

    # Omega (McDonald, 1999; Lucke, 2005, eq. 5; Robitzsch, 2026, eq. 4)
    omega_val <- sum_lambda^2 / var_S

    # Alpha (Cronbach, 1951; Robitzsch, 2026, eq. 5):
    # alpha = k/(k-1) * (1 - sum(diag(Sigma)) / sum(Sigma))
    alpha_val <- (k / (k - 1)) * (1 - sum(lambda^2 + psi_vec) / var_S)

    # Discrepancy delta = omega - alpha
    discrepancy_val <- omega_val - alpha_val

    # Ratios of interest
    ratio_oa <- sqrt(omega_val / alpha_val)   # sqrt(omega / alpha)
    ratio_ao <- sqrt(alpha_val / omega_val)   # sqrt(alpha / omega)

    # Relative bias (%): using alpha instead of omega inflates standardized
    # effects by (sqrt(omega/alpha) - 1) * 100.
    relative_bias <- 100 * (ratio_oa - 1)

    # Store into output
    out$Basic$alpha <- alpha_val
    out$Basic$omega <- omega_val
    out$Discrepancy$discrepancy       <- discrepancy_val
    out$Discrepancy$ratio.omega.alpha <- ratio_oa
    out$Discrepancy$ratio.alpha.omega <- ratio_ao
    out$Discrepancy$relative.bias     <- relative_bias
  }

  # ===========================================================================
  # 4. IMPACT BLOCKS (only if correction ratios and simulated effects exist)
  # ===========================================================================

  if (!is.null(out$Discrepancy$ratio.omega.alpha)) {

    ratio_oa <- out$Discrepancy$ratio.omega.alpha
    impact   <- list()

    # Common helper: given a true standardized effect, compute the
    # alpha-corrected value, the omega-corrected value (identical to the
    # true effect), and the absolute/percentage bias.
    make_impact <- function(effect, label) {
      list(
        value    = effect,
        adj.alpha = effect * ratio_oa,
        adj.omega = effect,
        bias      = effect * (ratio_oa - 1),
        bias.pct  = 100 * (ratio_oa - 1)
      )
    }

    if (!is.null(r.sim)) {
      imp <- make_impact(r.sim, "r")
      names(imp) <- c("r.sim", "r.adj.alpha", "r.adj.omega",
                      "bias.r", "bias.r.percent")
      impact$Impact.r <- imp
    }

    if (!is.null(d.sim)) {
      imp <- make_impact(d.sim, "d")
      names(imp) <- c("d.sim", "d.adj.alpha", "d.adj.omega",
                      "bias.d", "bias.d.percent")
      impact$Impact.d <- imp
    }

    if (!is.null(b.sim)) {
      imp <- make_impact(b.sim, "b")
      names(imp) <- c("b.sim", "b.adj.alpha", "b.adj.omega",
                      "bias.beta", "bias.beta.percent")
      impact$Impact.beta <- imp
    }

    if (length(impact) > 0L) out$Impact <- impact
  }

  out
}
