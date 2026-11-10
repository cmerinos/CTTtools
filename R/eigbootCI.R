# En compareReliability.R y eigbootCI.R
utils::globalVariables(c("rel", "sem", "density", "component", "eigenvalue", "lwr.ci", "upr.ci"))

#' Bootstrap Confidence Intervals for Eigenvalues
#'
#' @description
#' Computes the eigenvalues of a correlation matrix (Pearson or polychoric),
#' constructs percentile bootstrap confidence intervals for each eigenvalue,
#' and optionally renders a scree plot with error bars. This serves as a
#' robust diagnostic for assessing the dimensionality of a test or scale,
#' which is a fundamental prerequisite for Classical Test Theory (CTT)
#' coefficients like Cronbach's alpha or McDonald's omega.
#'
#' @param data A data frame or matrix of item responses (rows = subjects,
#'   columns = items).
#' @param B Integer. Number of bootstrap resamples. Defaults to 1000.
#' @param cor_type Character. Type of correlation matrix: \code{"pearson"}
#'   (default) or \code{"polychoric"}. Use \code{"polychoric"} for ordinal
#'   or Likert-type data.
#' @param conf.level Numeric. Confidence level for the percentile intervals.
#'   Defaults to 0.95.
#' @param parallel Logical. If \code{TRUE}, runs the bootstrap in parallel
#'   using the \pkg{parallel} package. Defaults to \code{FALSE}.
#' @param n_cores Integer or \code{NULL}. Number of cores when
#'   \code{parallel = TRUE}. Defaults to \code{detectCores() - 1}.
#' @param plot Logical. If \code{TRUE} (default), prints the scree plot.
#' @param nd Number of decimal places used to round the output. Defaults to 3.
#'
#' @details
#' \strong{Interpretation for Dimensionality Assessment}:
#' A scale is essentially unidimensional if the first eigenvalue is
#' substantially larger than the rest, and the subsequent eigenvalues
#' are small or indistinguishable from random noise.
#'
#' This function enhances the standard scree plot by:
#' \itemize{
#'   \item Providing bootstrap confidence intervals. If the upper bound of
#'         the second eigenvalue's CI falls below 1.0, there is strong
#'         evidence of unidimensionality. If the CI widely crosses 1.0,
#'         the evidence for a distinct second factor is weak.
#'   \item Reporting the percentage of variance explained by each component.
#' }
#'
#' The function automatically removes rows with missing values and issues a
#' warning. For polychoric correlations, the \pkg{psych} package is required.
#'
#' @return A list with two elements:
#' \itemize{
#'   \item \code{estimates}: A data frame with columns \code{component},
#'         \code{eigenvalue}, \code{variance.explained}, \code{cumulative.variance},
#'         \code{lwr.ci}, and \code{upr.ci}.
#'   \item \code{plots}: A list containing the \code{ggplot2} scree plot object
#'         (if \code{plot = TRUE}).
#' }
#'
#' @references
#' Humphris G. M., Watson E., Sharpe M., Ozakinci G. (2018). Unidimensional
#' scales for fears of cancer recurrence and their psychometric properties:
#' The FCR4 and FCR7. \emph{Health and Quality of Life Outcomes, 16}(1), 30.
#'
#' Schoenmakers, M., Tijmstra, J., Vermunt, J. K., & Bolsinova, M. (2026).
#' How Extreme Is It Anyways? An Empirical Investigation Into the Prevalence
#' and Strength of Extreme Response Style. \emph{Educational and Psychological
#' Measurement, 86}(6), 1101-1129.
#'
#' @examples
#' \donttest{
#' set.seed(123)
#'
#' # --- Example 1: Unidimensional data (should have 1 dominant factor) ---
#' n <- 300
#' F <- rnorm(n)
#' dat_uni <- data.frame(
#'   X1 = 0.8 * F + rnorm(n, 0, 0.6),
#'   X2 = 0.7 * F + rnorm(n, 0, 0.7),
#'   X3 = 0.9 * F + rnorm(n, 0, 0.4),
#'   X4 = 0.6 * F + rnorm(n, 0, 0.8)
#' )
#' res_uni <- eigbootCI(dat_uni, B = 200, plot = FALSE)
#' print(res_uni$estimates)
#'
#' # The second eigenvalue's upper CI is below 1.0, confirming unidimensionality.
#'
#' # --- Example 2: Two-dimensional data (should have 2 factors) ---
#' F1 <- rnorm(n); F2 <- rnorm(n)
#' dat_bi <- data.frame(
#'   X1 = 0.8 * F1 + rnorm(n, 0, 0.6),
#'   X2 = 0.7 * F1 + rnorm(n, 0, 0.7),
#'   X3 = 0.9 * F2 + rnorm(n, 0, 0.4),
#'   X4 = 0.6 * F2 + rnorm(n, 0, 0.8)
#' )
#' res_bi <- eigbootCI(dat_bi, B = 200, plot = TRUE)
#' # You can edit the returned plot:
#' # res_bi$plots$scree + ggplot2::theme_classic()
#' }
#'
#' @importFrom stats cor complete.cases quantile
#' @importFrom utils globalVariables
#'
#' @export
eigbootCI <- function(data,
                      B = 1000,
                      cor_type = c("pearson", "polychoric"),
                      conf.level = 0.95,
                      parallel = FALSE,
                      n_cores = NULL,
                      plot = TRUE,
                      nd = 3) {

  cor_type <- match.arg(cor_type)

  # --- 1. Data preparation ---
  data <- as.data.frame(data)
  cc <- stats::complete.cases(data)
  if (any(!cc)) {
    warning(sum(!cc), " rows with missing values were removed.")
    data <- data[cc, , drop = FALSE]
  }

  n <- nrow(data)
  p <- ncol(data)

  if (n < 3) stop("Not enough complete cases to compute correlations.")
  if (p < 2) stop("At least two items are required.")

  if (cor_type == "polychoric" && !requireNamespace("psych", quietly = TRUE)) {
    stop("Package 'psych' is required for polychoric correlations.")
  }
  if (plot && !requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.")
  }

  # --- 2. Internal function for eigenvalues ---
  compute_eigs <- function(d) {
    R <- tryCatch({
      if (cor_type == "pearson") {
        stats::cor(d, use = "everything")
      } else {
        psych::polychoric(d, correct = 0)$rho
      }
    }, error = function(e) NULL)

    if (is.null(R) || anyNA(R)) return(rep(NA_real_, p))
    sort(eigen(R, symmetric = TRUE, only.values = TRUE)$values, decreasing = TRUE)
  }

  # Observed eigenvalues
  obs_eigs <- compute_eigs(data)
  if (anyNA(obs_eigs)) stop("Could not compute eigenvalues. Check for zero-variance items.")

  # --- 3. Bootstrap ---
  cl <- NULL
  if (isTRUE(parallel)) {
    if (!requireNamespace("pbapply", quietly = TRUE)) {
      stop("Package 'pbapply' is required for parallel processing.")
    }
    if (is.null(n_cores)) n_cores <- max(1L, parallel::detectCores() - 1L)
    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
  }

  boot_list <- lapply(seq_len(B), function(i) {
    idx <- sample.int(n, n, replace = TRUE)
    compute_eigs(data[idx, , drop = FALSE])
  })
  boot_eigs <- do.call(rbind, boot_list)

  # --- 4. Percentile CIs ---
  alpha <- 1 - conf.level
  lower <- apply(boot_eigs, 2, stats::quantile, probs = alpha / 2, na.rm = TRUE)
  upper <- apply(boot_eigs, 2, stats::quantile, probs = 1 - alpha / 2, na.rm = TRUE)

  # --- 5. Assemble estimates ---
  var_exp <- (obs_eigs / p) * 100
  cum_var <- cumsum(var_exp)

  estimates <- data.frame(
    component           = seq_len(p),
    eigenvalue          = round(obs_eigs, nd),
    variance.explained  = round(var_exp, nd),
    cumulative.variance = round(cum_var, nd),
    lwr.ci              = round(lower, nd),
    upr.ci              = round(upper, nd),
    stringsAsFactors    = FALSE
  )

  # --- 6. Plot ---
  plots <- NULL
  if (isTRUE(plot)) {
    plot_df <- estimates
    plot_df$component <- factor(plot_df$component, levels = plot_df$component)

    p_out <- ggplot2::ggplot(
      plot_df,
      ggplot2::aes(x = component, y = eigenvalue, group = 1)
    ) +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = lwr.ci, ymax = upr.ci),
        width = 0.15, color = "steelblue", linewidth = 0.6
      ) +
      ggplot2::geom_line(color = "steelblue", linetype = "dashed", alpha = 0.6) +
      ggplot2::geom_point(size = 3, color = "steelblue") +
      ggplot2::geom_hline(yintercept = 1, linetype = "dotted", color = "firebrick") +
      ggplot2::labs(
        x = "Component",
        y = "Eigenvalue",
        title = "Scree plot with bootstrap confidence intervals",
        subtitle = sprintf(
          "Correlation: %s | Bootstrap iterations: %d | CI level: %d%%",
          cor_type, B, round(100 * conf.level)
        )
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

    print(p_out)
    plots <- list(scree = p_out)
  }

  # --- 7. Output ---
  out <- list(estimates = estimates)
  if (!is.null(plots)) out$plots <- plots

  invisible(out)
}
