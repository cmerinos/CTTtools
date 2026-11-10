# En compareReliability.R y eigbootCI.R
utils::globalVariables(c("rel", "sem", "density", "component", "eigenvalue", "lwr.ci", "upr.ci"))

#' Bootstrap Comparison of Two Reliability Coefficients (Dependent Samples)
#'
#' @description
#' Computes and statistically compares two reliability coefficients calculated
#' on the exact same sample. Because the coefficients are dependent, classical
#' tests cannot be used. This function uses nonparametric case-resampling
#' bootstrap to estimate the sampling distribution of either the raw difference
#' (\code{coef1 - coef2}) or the ratio (\code{coef1 / coef2}), as well as the
#' difference in standard error of measurement (SEM). Optionally, it quantifies
#' the bias introduced when correcting standardized effect sizes using an
#' attenuated coefficient (e.g., alpha) instead of a more accurate one (e.g., omega).
#'
#' @param data A data frame or matrix of item responses (persons x items).
#' @param coef1 Character string: \code{"GF"}, \code{"alpha"}, or \code{"omegaHA"}.
#' @param coef2 Same options as \code{coef1}. Must differ from \code{coef1}.
#' @param comparison \code{"dif"} (default) or \code{"ratio"}.
#' @param r.sim Optional numeric value. A hypothetical true (population)
#'   correlation between the latent factor and an external variable. Used to
#'   quantify the impact of using \code{coef1} instead of \code{coef2} for
#'   attenuation correction.
#' @param d.sim Optional numeric value. A hypothetical true (population)
#'   standardized mean difference (Cohen's d).
#' @param b.sim Optional numeric value. A hypothetical true (population)
#'   standardized regression coefficient.
#' @param ci Logical. If \code{TRUE} (default), computes bootstrap CI, SE, p-value.
#' @param conf.level Confidence level. Defaults to 0.95.
#' @param B Number of bootstrap replications. Defaults to 1000.
#' @param type Type of bootstrap interval: \code{"perc"} (percentile),
#'   \code{"bca"} (bias-corrected accelerated), or \code{"norm"}
#'   (normal approximation). See Details for guidance on choosing.
#' @param nd Number of decimal places. Defaults to 3.
#' @param nullVal Null hypothesis value. Defaults to 0 (dif) or 1 (ratio).
#' @param keep_boot Logical. If \code{TRUE}, includes the bootstrap
#'   distribution (a data frame with the \code{B} replicas) in \code{$bootstrap}.
#' @param plot_boot Logical. If \code{TRUE}, produces two diagnostic plots
#'   (using \code{ggplot2}) showing the bootstrap distribution of the
#'   reliability difference and of the SEM difference.
#'
#' @details
#' \strong{Choosing \code{type}}:
#' \itemize{
#'   \item \code{"perc"} / \code{"bca"}: use the empirical percentiles. No
#'         normality assumption. \strong{Caveat}: when the bootstrap distribution
#'         is truncated or heavily skewed, the empirical p-value can be
#'         spuriously 0, \emph{inflating the Type I error rate}.
#'   \item \code{"norm"}: uses the normal approximation. \strong{This method
#'         protects against Type I error} because it does not rely on the tails
#'         of a truncated empirical distribution. Recommended for inference.
#' }
#'
#' \strong{Visualizing the truncation}: When \code{plot_boot = TRUE}, the
#' function returns \code{ggplot2} objects in the \code{$plots} element. This
#' allows the user to edit them (e.g., adjust the x-axis limits, change colors)
#' to better display cases where the normal interval extends into a region
#' where the empirical distribution never goes.
#'
#' \strong{Impact of using an attenuated coefficient (Raykov, 1997):}
#' When \code{r.sim}, \code{d.sim}, or \code{b.sim} are provided, the function
#' computes the bias introduced when correcting for attenuation using
#' \code{coef1} instead of \code{coef2}. The empirical inflation factor is
#' \eqn{\sqrt{\text{Est}_2 / \text{Est}_1}}. If \code{coef1} is an attenuated
#' coefficient (e.g., alpha) and \code{coef2} is a more accurate one (e.g., omega),
#' this factor is greater than 1, meaning that the corrected effect will be
#' artificially inflated. The \code{$impact} table reports the true effect,
#' the effect obtained using \code{coef1}, the effect using \code{coef2}, and
#' the absolute and percentage bias.
#'
#' @return A list with:
#' \itemize{
#'   \item \code{estimates}: data frame with the reliability comparison.
#'   \item \code{precision}: data frame with the SEM comparison.
#'   \item \code{impact}: (only if \code{r.sim}, \code{d.sim}, or \code{b.sim} is provided)
#'         data frame with the effect size bias.
#'   \item \code{bootstrap}: (only if \code{keep_boot = TRUE}) data frame
#'         with the bootstrap replicates.
#'   \item \code{plots}: (only if \code{plot_boot = TRUE}) a list with two
#'         \code{ggplot} objects: \code{diff} (reliability) and \code{sem}.
#' }
#'
#' @references
#' Raykov, T. (1997). Scale reliability, Cronbach's coefficient alpha,
#' and violations of essential tau-equivalence with fixed congeneric
#' components. \emph{Multivariate Behavioral Research, 32}(4), 329--353.
#'
#' @export
compareReliability <- function(data,
                               coef1 = c("GF", "alpha", "omegaHA"),
                               coef2,
                               comparison = c("dif", "ratio"),
                               r.sim = NULL, d.sim = NULL, b.sim = NULL,
                               ci = TRUE,
                               conf.level = 0.95,
                               B = 1000,
                               type = c("perc", "bca", "norm"),
                               nd = 3,
                               nullVal = NULL,
                               keep_boot = FALSE,
                               plot_boot = FALSE) {

  coef1 <- match.arg(coef1)
  if (missing(coef2)) stop("'coef2' must be supplied.")
  coef2 <- match.arg(coef2, c("GF", "alpha", "omegaHA"))
  comparison <- match.arg(comparison)
  type <- match.arg(type)

  if (coef1 == coef2) stop("'coef1' and 'coef2' must be different.")

  data <- as.data.frame(data)
  if (ncol(data) < 2) stop("Data must have at least 2 items.")

  min_items <- 2L
  if ("omegaHA" %in% c(coef1, coef2)) min_items <- 3L
  if (ncol(data) < min_items) {
    stop("The selected coefficient(s) require at least ", min_items, " items.")
  }

  cc <- stats::complete.cases(data)
  if (any(!cc)) {
    warning(sum(!cc), " rows with missing values were removed.")
    data <- data[cc, , drop = FALSE]
  }
  if (nrow(data) < 3) stop("Not enough complete cases (need at least 3).")

  if (ci && !requireNamespace("boot", quietly = TRUE)) {
    stop("Package 'boot' is required for confidence intervals.")
  }

  # ---- Internal coefficient functions ----
  calc_GF <- function(d) {
    m <- stats::cov(as.matrix(d))
    k <- nrow(m); total <- sum(m)
    nondiag <- rowSums(m) - diag(m)
    key_row <- m[order(nondiag)[k], ]
    max_nd  <- max(nondiag)
    D <- ifelse(nondiag == max_nd, 1,
                (nondiag - key_row) / (max_nd - key_row))
    W <- sum(D^2); Q <- (sum(D))^2
    (Q / (Q - W)) * (sum(nondiag) / total)
  }

  calc_alpha <- function(d) {
    d <- as.matrix(d); k <- ncol(d)
    vars <- apply(d, 2L, stats::var)
    tot  <- stats::var(rowSums(d))
    (k / (k - 1)) * (1 - sum(vars) / tot)
  }

  calc_omegaHA <- function(d) {
    d <- as.matrix(d); S <- stats::cov(d); k <- ncol(S)
    lambda <- rep(NA_real_, k)
    for (i in seq_len(k)) {
      others <- setdiff(seq_len(k), i)
      pairs  <- utils::combn(others, 2L)
      nums   <- S[i, pairs[1L, ]] * S[i, pairs[2L, ]]
      dens   <- S[cbind(pairs[1L, ], pairs[2L, ])]
      ns <- sum(nums); ds <- sum(dens)
      if (!is.finite(ns) || !is.finite(ds) || ds <= 0 || ns < 0) return(NA_real_)
      lambda[i] <- sqrt(ns / ds)
    }
    sum(lambda)^2 / sum(S)
  }

  get_coef <- function(d, type) {
    switch(type, "GF" = calc_GF(d), "alpha" = calc_alpha(d), "omegaHA" = calc_omegaHA(d))
  }

  calc_sem <- function(d, rel) {
    if (is.na(rel) || rel > 1) return(NA_real_)
    stats::sd(rowSums(as.matrix(d))) * sqrt(1 - rel)
  }

  # ---- CI extraction ----
  get_ci <- function(bt, idx, conf.level, type, point_est) {
    vals <- bt$t[, idx]; valid <- !is.na(vals) & is.finite(vals)
    if (sum(valid) < 10) return(c(NA_real_, NA_real_))
    if (type == "norm") {
      se <- stats::sd(vals[valid]); z <- stats::qnorm(1 - (1 - conf.level) / 2)
      return(c(point_est - z * se, point_est + z * se))
    } else if (type == "perc") {
      return(as.numeric(stats::quantile(vals[valid], probs = c((1 - conf.level) / 2, 1 - (1 - conf.level) / 2), na.rm = TRUE)))
    } else {
      bt_sub <- bt; bt_sub$t <- matrix(vals[valid], ncol = 1); bt_sub$t0 <- bt$t0[idx]; bt_sub$R <- sum(valid)
      ci_obj <- tryCatch(boot::boot.ci(bt_sub, conf = conf.level, type = "bca", index = 1), error = function(e) NULL)
      if (is.null(ci_obj) || is.null(ci_obj$bca)) return(c(NA_real_, NA_real_))
      return(ci_obj$bca[4:5])
    }
  }

  # ---- Point estimates ----
  est1 <- get_coef(data, coef1)
  est2 <- get_coef(data, coef2)
  if (is.na(est1) || is.na(est2)) stop("One or both coefficients could not be estimated.")

  sem1 <- calc_sem(data, est1); sem2 <- calc_sem(data, est2); sem_diff <- sem1 - sem2

  if (comparison == "dif") {
    point_est  <- est1 - est2; comp_label <- "Difference"
    if (is.null(nullVal)) nullVal <- 0
  } else {
    point_est  <- est1 / est2; comp_label <- "Ratio"
    if (is.null(nullVal)) nullVal <- 1
  }

  # =========================================================================
  # NEW: Effect Size Impact Block
  # =========================================================================
  impact <- NULL
  if (!is.null(r.sim) || !is.null(d.sim) || !is.null(b.sim)) {
    # Empirical inflation factor based on sample estimates.
    # If est2 (e.g., omega) > est1 (e.g., alpha), the factor is > 1.
    ratio_impact <- sqrt(est2 / est1)

    impact_list <- list()

    make_impact <- function(effect, label) {
      data.frame(
        effect.type     = label,
        true.value      = round(effect, nd),
        effect.est1     = round(effect * ratio_impact, nd),
        effect.est2     = round(effect, nd),
        bias            = round(effect * (ratio_impact - 1), nd),
        bias.percent    = round(100 * (ratio_impact - 1), nd),
        stringsAsFactors = FALSE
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

  # ---- Bootstrap ----
  if (!ci) {
    estimates <- data.frame(
      Coef1 = coef1, Est1 = round(est1, nd),
      Coef2 = coef2, Est2 = round(est2, nd),
      Comparison = comp_label, Point.Est = round(point_est, nd),
      null.val = nullVal, stringsAsFactors = FALSE)
    precision <- data.frame(
      SEM1 = round(sem1, nd), SEM2 = round(sem2, nd),
      SEM.diff = round(sem_diff, nd), stringsAsFactors = FALSE)

    out <- list(estimates = estimates, precision = precision)
    if (!is.null(impact)) out$impact <- impact
    return(out)
  }

  boot_stat <- function(d, indices) {
    d_boot <- d[indices, , drop = FALSE]
    v1 <- get_coef(d_boot, coef1); v2 <- get_coef(d_boot, coef2)
    if (is.na(v1) || is.na(v2)) return(c(NA_real_, NA_real_))
    rel_comp <- if (comparison == "dif") v1 - v2 else v1 / v2
    c(rel_comp, calc_sem(d_boot, v1) - calc_sem(d_boot, v2))
  }

  bt <- boot::boot(data = data, statistic = boot_stat, R = B)

  valid_rel <- !is.na(bt$t[, 1]) & is.finite(bt$t[, 1])
  valid_sem <- !is.na(bt$t[, 2]) & is.finite(bt$t[, 2])

  se_rel <- if (sum(valid_rel) > 1) stats::sd(bt$t[valid_rel, 1]) else NA_real_
  se_sem <- if (sum(valid_sem) > 1) stats::sd(bt$t[valid_sem, 2]) else NA_real_

  ci_rel <- get_ci(bt, 1, conf.level, type, point_est)
  ci_sem <- get_ci(bt, 2, conf.level, type, sem_diff)

  # P-values
  if (sum(valid_rel) > 0) {
    if (type == "norm") {
      p_rel <- 2 * (1 - stats::pnorm(abs(point_est - nullVal) / se_rel))
    } else {
      p_rel <- min(1, 2 * min(mean(bt$t[valid_rel, 1] <= nullVal, na.rm = TRUE), mean(bt$t[valid_rel, 1] >= nullVal, na.rm = TRUE)))
    }
  } else p_rel <- NA_real_

  if (sum(valid_sem) > 0) {
    if (type == "norm") {
      p_sem <- 2 * (1 - stats::pnorm(abs(sem_diff) / se_sem))
    } else {
      p_sem <- min(1, 2 * min(mean(bt$t[valid_sem, 2] <= 0, na.rm = TRUE), mean(bt$t[valid_sem, 2] >= 0, na.rm = TRUE)))
    }
  } else p_sem <- NA_real_

  # Warning
  if (type %in% c("perc", "bca") && !is.na(se_rel) && se_rel > 0) {
    z_emp <- abs(point_est - nullVal) / se_rel
    if (z_emp < 1.96 && !is.na(p_rel) && p_rel < 0.05) {
      warning("Percentile p-value (", round(p_rel, nd), ") is < 0.05 but |z| = ", round(z_emp, nd),
              " < 1.96. Truncated bootstrap distribution detected. Consider type = 'norm'.", call. = FALSE)
    }
  }

  tol <- 1e-5
  sig_rel <- (ci_rel[1] > nullVal + tol) | (ci_rel[2] < nullVal - tol)
  sig_sem <- (!is.na(ci_sem[1]) && !is.na(ci_sem[2])) && ((ci_sem[1] > tol) | (ci_sem[2] < -tol))

  estimates <- data.frame(
    Coef1 = coef1, Est1 = round(est1, nd), Coef2 = coef2, Est2 = round(est2, nd),
    Comparison = comp_label, Point.Est = round(point_est, nd),
    s.e. = round(se_rel, nd), p.value = round(p_rel, nd),
    lwr.ci = round(ci_rel[1], nd), upr.ci = round(ci_rel[2], nd),
    null.val = nullVal, Sig = sig_rel, stringsAsFactors = FALSE)

  precision <- data.frame(
    SEM1 = round(sem1, nd), SEM2 = round(sem2, nd), SEM.diff = round(sem_diff, nd),
    SEM.se = round(se_sem, nd), SEM.p.value = round(p_sem, nd),
    SEM.lwr.ci = round(ci_sem[1], nd), SEM.upr.ci = round(ci_sem[2], nd),
    SEM.Sig = sig_sem, stringsAsFactors = FALSE)

  # ---- Bootstrap distribution ----
  boot_df <- NULL
  if (keep_boot) {
    boot_df <- data.frame(rel_diff = bt$t[, 1], sem_diff = bt$t[, 2])
    attr(boot_df, "coef1") <- coef1; attr(boot_df, "coef2") <- coef2
    attr(boot_df, "comparison") <- comparison; attr(boot_df, "B") <- B
    attr(boot_df, "conf.level") <- conf.level; attr(boot_df, "type") <- type
    attr(boot_df, "point_est") <- point_est; attr(boot_df, "ci_rel") <- ci_rel
    attr(boot_df, "sem_diff") <- sem_diff; attr(boot_df, "ci_sem") <- ci_sem
    attr(boot_df, "nullVal") <- nullVal
  }

  # ---- ggplot2 Diagnostic Plots ----
  plot_list <- NULL
  if (plot_boot) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      stop("Package 'ggplot2' is required for plotting (plot_boot = TRUE).")
    }

    df_boot <- data.frame(rel = bt$t[valid_rel, 1], sem = bt$t[valid_sem, 2])

    p1 <- ggplot2::ggplot(df_boot, ggplot2::aes(x = rel)) +
      ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
                              bins = 30, fill = "grey85", colour = "grey50") +
      ggplot2::geom_density(colour = "steelblue", linewidth = 1) +
      ggplot2::geom_vline(xintercept = point_est, colour = "darkgreen", linewidth = 1) +
      ggplot2::geom_vline(xintercept = nullVal, colour = "red", linetype = "dashed", linewidth = 1) +
      ggplot2::labs(
        title = sprintf("%s: %s vs %s", comp_label, coef1, coef2),
        x = if (comparison == "dif") "Difference in reliability" else "Ratio of reliabilities",
        y = "Density"
      ) +
      ggplot2::theme_minimal()

    if (!is.na(ci_rel[1]) && !is.na(ci_rel[2])) {
      p1 <- p1 + ggplot2::geom_vline(xintercept = ci_rel, colour = "darkgreen", linetype = "dashed", linewidth = 1)
    }

    p2 <- ggplot2::ggplot(df_boot, ggplot2::aes(x = sem)) +
      ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
                              bins = 30, fill = "grey85", colour = "grey50") +
      ggplot2::geom_density(colour = "steelblue", linewidth = 1) +
      ggplot2::geom_vline(xintercept = sem_diff, colour = "darkgreen", linewidth = 1) +
      ggplot2::geom_vline(xintercept = 0, colour = "red", linetype = "dashed", linewidth = 1) +
      ggplot2::labs(
        title = "SEM difference",
        x = expression(SEM[1] - SEM[2]),
        y = "Density"
      ) +
      ggplot2::theme_minimal()

    if (!is.na(ci_sem[1]) && !is.na(ci_sem[2])) {
      p2 <- p2 + ggplot2::geom_vline(xintercept = ci_sem, colour = "darkgreen", linetype = "dashed", linewidth = 1)
    }

    print(p1)
    print(p2)
    plot_list <- list(diff = p1, sem = p2)
  }

  # ---- Output ----
  out <- list(estimates = estimates, precision = precision)
  if (!is.null(impact)) out$impact <- impact
  if (keep_boot) out$bootstrap <- boot_df
  if (plot_boot) out$plots <- plot_list
  out
}
