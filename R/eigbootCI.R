#' Bootstrap Confidence Intervals for Eigenvalues
#'
#' Computes eigenvalues of a correlation matrix (Pearson or polychoric),
#' builds percentile bootstrap confidence intervals for each eigenvalue, and
#' optionally renders a scree plot with error bars. Intended as a quick
#' dimensionality check for a set of questionnaire items.
#' The procedure is a simple check for approximate unidimensionality
#' (Humphris et al., 2018; Schoenmakers et al., 2026).
#'
#' @param data     Data frame or matrix of item responses
#'                 (rows = subjects, columns = items).
#' @param n_iter   Integer. Number of bootstrap resamples. Default 500.
#' @param cor_type Character. Either "pearson" or "polychoric".
#' @param ci_level Numeric. Confidence level for percentile intervals.
#'                 Default 0.95.
#' @param parallel Logical. If TRUE, runs the bootstrap in parallel.
#' @param n_cores  Integer or NULL. Number of cores when parallel = TRUE.
#'                 Defaults to detectCores() - 1.
#' @param plot     Logical. If TRUE (default), prints the scree plot.
#' @param seed     Integer. Random seed for reproducibility.
#'
#' @return Invisibly, an object of class "eig_boot": a data.frame with
#'   columns \code{component}, \code{eigenvalue}, \code{lower}, \code{upper}.
#'   Attributes: \code{boot_eigs}, \code{cor_type}, \code{n_iter},
#'   \code{ci_level}, and \code{plot} (a ggplot object that can be
#'   retrieved and re-rendered later).
#' @references
#' Humphris G. M., Watson E., Sharpe M., Ozakinci G. (2018). Unidimensional scales
#' for fears of cancer recurrence and their psychometric properties: The FCR4 and FCR7.
#' \emph{Health and Quality of Life Outcomes, 16}(1), 30. \doi{10.1186/s12955-018-0850-x}
#'
#' Schoenmakers, M., Tijmstra, J., Vermunt, J. K., & Bolsinova, M. (2026). How Extreme
#' Is It Anyways? An Empirical Investigation Into the Prevalence and Strength of Extreme
#' Response Style. \emph{Educational and Psychological Measurement, 86}(6), 1101-1129. \doi{10.1177/00131644261435119}
#'
#' @importFrom rlang .data
#'
#' @export
eigbootCI <- function(data,
                        n_iter   = 500,
                        cor_type = c("pearson", "polychoric"),
                        ci_level = 0.95,
                        parallel = FALSE,
                        n_cores  = NULL,
                        plot     = TRUE,
                        seed     = 123) {

  cor_type <- match.arg(cor_type)

  # Preserve the caller's RNG state so the function has no global side
  # effects (CRAN-friendly).
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv),
            add = TRUE)
  }
  set.seed(seed)

  data <- as.data.frame(data)
  n <- nrow(data)
  p <- ncol(data)

  # Internal helper: descending eigenvalues of the chosen correlation
  # matrix; returns a vector of NAs on failure so iterations can be
  # dropped by the CI step.
  compute_eigs <- function(d) {
    R <- tryCatch(
      if (cor_type == "pearson") {
        stats::cor(d, use = "pairwise.complete.obs")
      } else {
        psych::polychoric(d, correct = 0)$rho
      },
      error = function(e) NULL
    )
    if (is.null(R)) return(rep(NA_real_, p))
    sort(eigen(R, symmetric = TRUE, only.values = TRUE)$values,
         decreasing = TRUE)
  }

  # Observed eigenvalues.
  obs_eigs <- compute_eigs(data)

  # Bootstrap resampling with progress bar.
  cl <- NULL
  if (isTRUE(parallel)) {
    if (is.null(n_cores)) {
      n_cores <- max(1L, parallel::detectCores() - 1L)
    }
    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
  }

  boot_list <- pbapply::pblapply(
    seq_len(n_iter),
    function(i) {
      idx <- sample.int(n, n, replace = TRUE)
      compute_eigs(data[idx, , drop = FALSE])
    },
    cl = cl
  )
  boot_eigs <- do.call(rbind, boot_list)

  # Percentile CIs.
  alpha <- 1 - ci_level
  lower <- apply(boot_eigs, 2, stats::quantile,
                 probs = alpha / 2,     na.rm = TRUE)
  upper <- apply(boot_eigs, 2, stats::quantile,
                 probs = 1 - alpha / 2, na.rm = TRUE)

  out <- data.frame(
    component  = seq_len(p),
    eigenvalue = obs_eigs,
    lower      = as.numeric(lower),
    upper      = as.numeric(upper)
  )
  attr(out, "boot_eigs") <- boot_eigs
  attr(out, "cor_type")  <- cor_type
  attr(out, "n_iter")    <- n_iter
  attr(out, "ci_level")  <- ci_level
  class(out) <- c("eig_boot", class(out))

  # Build the scree plot and attach it to the result. Storing it as an
  # attribute avoids creating any object in the caller's environment
  # while still letting users re-render it later via attr(x, "plot").
  plot_df <- out
  plot_df$component <- factor(plot_df$component, levels = plot_df$component)

  p_out <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = .data$component, y = .data$eigenvalue, group = 1)
  ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
      width = 0.15, color = "steelblue", linewidth = 0.6
    ) +
    ggplot2::geom_line(color = "steelblue",
                       linetype = "dashed", alpha = 0.6) +
    ggplot2::geom_point(size = 3, color = "steelblue") +
    ggplot2::geom_hline(yintercept = 1,
                        linetype = "dotted", color = "firebrick") +
    ggplot2::labs(
      x = "Component",
      y = "Eigenvalue",
      title = "Scree plot with bootstrap confidence intervals",
      subtitle = sprintf(
        "Correlation: %s | Bootstrap iterations: %d | CI level: %d%%",
        cor_type, n_iter, round(100 * ci_level)
      )
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

  attr(out, "plot") <- p_out

  if (isTRUE(plot)) print(p_out)

  invisible(out)
}
