#' Alpha-Omega Discrepancy and Attenuation Impact
#'
#' @description
#' Computes the population discrepancy between Cronbach's alpha and
#' McDonald's omega for unidimensional congeneric measures, along with the
#' Raykov upper bound, mean loading, and loading dispersion. If hypothetical
#' true effect sizes are provided, it quantifies the bias introduced when
#' correcting for attenuation using alpha instead of omega.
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
#' @param d.sim Optional numeric value. A hypothetical true (population)
#'   standardized mean difference (Cohen's d).
#' @param b.sim Optional numeric value. A hypothetical true (population)
#'   standardized regression coefficient.
#' @param nd Number of decimal places used to round the output. Defaults to 3.
#'
#' @details
#' \strong{Why do alpha and omega differ?}
#' Alpha assumes essentially tau-equivalent items (equal true-score variances).
#' When items are congeneric (loadings differ), alpha systematically
#' underestimates reliability. The discrepancy is driven by the dispersion
#' of the loadings around their mean.
#'
#' \strong{Raykov Upper Bound}: If residual variances are not available, the
#' function returns Raykov's (1997) upper bound for the discrepancy. A small
#' value (< 0.05) suggests alpha is a safe approximation. A large value
#' indicates you should estimate the exact discrepancy using residual variances.
#'
#' \strong{Impact on Standardized Effects}:
#' Any standardized effect (correlation, Cohen's \eqn{d}, or standardized
#' regression coefficient) involving the scale as a predictor is attenuated
#' by \eqn{\sqrt{\omega}} when the outcome is measured without error.
#' Correcting with alpha instead of omega inflates the effect by
#' \eqn{\sqrt{\omega/\alpha}}. The \code{impact} table quantifies this bias.
#'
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

#' @return A list with two elements:
#' \itemize{
#'   \item \code{estimates}: A one-row data frame with the main coefficients:
#'         \code{k}, \code{lambda.mean}, \code{lambda.dispersion}, \code{alpha},
#'         \code{omega}, \code{discrepancy}, \code{raykov.upper.bound},
#'         \code{ratio.omega.alpha}, and \code{relative.bias}.
#'   \item \code{impact}: A data frame (if any \code{*.sim} is provided)
#'         with the impact of using alpha on simulated effect sizes.
#' }
#'
#' @references
#' Cronbach, L. J. (1951). Coefficient alpha and the internal structure of
#' tests. \emph{Psychometrika, 16}(3), 297--334.
#'
#' Lucke, J. F. (2005b). The α and the ω of congeneric test theory: An
#' extension of reliability and internal consistency to heterogeneous tests.
#' \emph{Applied Psychological Measurement, 29}(1), 65-81.
#'
#' Raykov, T. (1997). Scale reliability, Cronbach's coefficient alpha,
#' and violations of essential tau-equivalence with fixed congeneric
#' components. \emph{Multivariate Behavioral Research, 32}(4), 329-353.
#'
#' Raykov, T., Anthony, J. C., & Menold, N. (2023). On the importance of
#' coefficient alpha for measurement research: Loading equality is not necessary
#' for alpha’s utility as a scale reliability index. \emph{Educational Psychological
#' Measurement, 83}(4), 766-781.
#'
#' Robitzsch, A. (2026). A Note on Using Scale Sum Scores in Path Analysis.
#' \emph{Psychology International, 8}(1), 8. \doi{10.3390/psycholint8010008}
#'
#' @examples
#' \donttest{
#' # --- Example 1: Using loadings and residual variances ---
#' # Items with very different loadings (highly congeneric)
#' lambda <- c(0.90, 0.70, 0.50, 0.30)
#' psi    <- c(0.19, 0.51, 0.75, 0.91)
#'
#' # We simulate a true correlation of 0.40
#' res <- alphaOmegaDiscrep(lambda, psi = psi, r.sim = 0.40)
#'
#' print(res$estimates)
#' # Notice the large discrepancy and relative bias.
#'
#' print(res$impact)
#' # The alpha-corrected correlation is artificially inflated.
#'
#' # --- Example 2: Using a fitted lavaan model ---
#' if (requireNamespace("lavaan", quietly = TRUE)) {
#'   set.seed(123)
#'   n <- 300
#'   F <- rnorm(n)
#'   dat <- data.frame(
#'     X1 = 0.9 * F + rnorm(n, 0, sqrt(0.19)),
#'     X2 = 0.7 * F + rnorm(n, 0, sqrt(0.51)),
#'     X3 = 0.5 * F + rnorm(n, 0, sqrt(0.75))
#'   )
#'   fit <- lavaan::sem("F =~ X1 + X2 + X3", data = dat, std.lv = TRUE)
#'   res2 <- alphaOmegaDiscrep(fit)
#'   print(res2$estimates)
#' }
#' }
#'
#' @export
alphaOmegaDiscrep <- function(x, psi = NULL,
                              r.sim = NULL, d.sim = NULL, b.sim = NULL,
                              nd = 3) {

  # ===========================================================================
  # 1. Input detection and parameter extraction
  # ===========================================================================

  if (inherits(x, "lavaan")) {
    if (!requireNamespace("lavaan", quietly = TRUE)) {
      stop("Package 'lavaan' is required to process a lavaan object.")
    }
    par <- lavaan::parameterEstimates(x)
    load_rows <- par[par$op == "=~", , drop = FALSE]
    if (nrow(load_rows) == 0L) stop("No factor loadings found in the 'lavaan' object.")
    latents <- unique(load_rows$lhs)
    if (length(latents) > 1L) stop("Only unidimensional models are supported.")

    indicators <- load_rows$rhs
    lambda_raw <- load_rows$est
    names(lambda_raw) <- indicators

    res_rows <- par[par$op == "~~" & par$lhs == par$rhs & par$lhs %in% indicators, , drop = FALSE]
    if (nrow(res_rows) == 0L) stop("Residual variances could not be extracted.")
    psi_vec <- res_rows$est
    names(psi_vec) <- res_rows$lhs
    psi_vec <- psi_vec[indicators]

    phi_rows <- par[par$op == "~~" & par$lhs == latents & par$rhs == latents, , drop = FALSE]
    phi <- if (nrow(phi_rows) > 0L) phi_rows$est[1L] else 1

    lambda <- lambda_raw * sqrt(phi)

  } else if (is.numeric(x)) {
    lambda <- x
    if (is.null(names(lambda))) names(lambda) <- paste0("X", seq_along(lambda))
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

  k <- length(lambda)
  if (k < 2L) stop("At least two items are required.")

  # ===========================================================================
  # 2. Basic statistics
  # ===========================================================================
  lambda_mean <- mean(lambda)
  lambda_dispersion <- mean((lambda - lambda_mean)^2)

  est_list <- list(
    k = k,
    lambda.mean = lambda_mean,
    lambda.dispersion = lambda_dispersion
  )

  # ===========================================================================
  # 3. Discrepancy statistics
  # ===========================================================================
  raykov_ub <- lambda_dispersion / ((k - 1) * lambda_mean^2)
  est_list$raykov.upper.bound <- raykov_ub

  if (!is.null(psi_vec)) {
    sum_lambda <- sum(lambda)
    sum_psi    <- sum(psi_vec)
    var_S      <- sum_lambda^2 + sum_psi

    omega_val <- sum_lambda^2 / var_S
    alpha_val <- (k / (k - 1)) * (1 - sum(lambda^2 + psi_vec) / var_S)
    discrepancy_val <- omega_val - alpha_val

    ratio_oa <- sqrt(omega_val / alpha_val)
    ratio_ao <- sqrt(alpha_val / omega_val)
    relative_bias <- 100 * (ratio_oa - 1)

    est_list$alpha <- alpha_val
    est_list$omega <- omega_val
    est_list$discrepancy <- discrepancy_val
    est_list$ratio.omega.alpha <- ratio_oa
    est_list$ratio.alpha.omega <- ratio_ao
    est_list$relative.bias <- relative_bias
  }

  # Convert to data.frame
  estimates <- as.data.frame(lapply(est_list, function(v) round(v, nd)))
  estimates$k <- as.integer(est_list$k) # Keep k as integer

  # ===========================================================================
  # 4. Impact block (simulation)
  # ===========================================================================
  impact <- NULL

  if (!is.null(est_list$ratio.omega.alpha)) {
    ratio_oa <- est_list$ratio.omega.alpha
    impact_list <- list()

    make_impact <- function(effect, label) {
      data.frame(
        effect.type    = label,
        true.value     = round(effect, nd),
        alpha.corrected = round(effect * ratio_oa, nd),
        omega.corrected = round(effect, nd),
        bias           = round(effect * (ratio_oa - 1), nd),
        bias.percent   = round(100 * (ratio_oa - 1), nd)
      )
    }

    if (!is.null(r.sim)) impact_list$r <- make_impact(r.sim, "Correlation (r)")
    if (!is.null(d.sim)) impact_list$d <- make_impact(d.sim, "Cohen's d")
    if (!is.null(b.sim)) impact_list$b <- make_impact(b.sim, "Std. Regression (beta)")

    if (length(impact_list) > 0) {
      impact <- do.call(rbind, impact_list)
      rownames(impact) <- NULL
    }
  }

  # ===========================================================================
  # 5. Output
  # ===========================================================================
  out <- list(estimates = estimates)
  if (!is.null(impact)) out$impact <- impact
  out
}
