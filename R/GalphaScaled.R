#' Generalized Coefficient Alpha for Scale Scores (\eqn{G\alpha_S})
#'
#' Implements the generalized coefficient alpha proposed by Almehrizi (2013) to
#' estimate internal consistency reliability of scale scores (linear or nonlinear
#' transformations of raw scores) under classical test theory.
#'
#' @param data A matrix or data.frame of item responses (rows = individuals, columns = items).
#'        Items can be dichotomous or polytomous. Missing values are not allowed.
#' @param transformation Character: "linear" or "nonlinear". Defines the type of
#'        raw-to-scale transformation.
#' @param scale.type Character: type of scale score. Ignored if transformation = "linear".
#'        Options: "percentile", "stanine", "T", "IQ1", "IQ2", "custom".
#' @param target.mean Numeric: desired mean for linear transformation or for normalized
#'        scales (T, IQ1, IQ2, custom). Required for "linear" or when scale.type = "custom".
#' @param target.sd Numeric: desired standard deviation for linear transformation or
#'        for normalized scales. Required for "linear" or when scale.type = "custom".
#' @param reference.dist Character: reference distribution for nonlinear transformations.
#'        Currently ignored (reserved for future). If not "empirical", a warning is issued.
#' @param target.skew Numeric: reserved for future extensions (skewness of reference distribution).
#'        Currently ignored.
#' @param target.kurtosis Numeric: reserved for future extensions (kurtosis). Currently ignored.
#' @param ci Logical: if TRUE, bootstrap confidence intervals for \eqn{G\\alpha_S} are computed.
#' @param ci.method Character: bootstrap method. One of "perc", "bca", or "norm".
#' @param B Integer: number of bootstrap replicates (ignored if ci = FALSE).
#' @param round.scale Logical: if TRUE, scale scores are rounded to the nearest integer
#'        (e.g., RSS or RNSS as in the article).
#' @param truncate Logical: if TRUE, forces \eqn{G\\alpha_S} to the 0 to 1 interval when the estimated
#'        error variance falls outside the admissible range \eqn{0 \\leq \\sigma^2(s)}.
#' @param verbose Logical: if TRUE, prints progress messages during bootstrap.
#'
#' @return A list with the following components (each a data.frame or vector):
#' \item{proportions}{Data frame with columns: item, score.point, proportion (p_i(c_k)).}
#' \item{lord.wingersky}{Data frame: raw.score, g.prob (probability under independence), g.cumprob.}
#' \item{variances}{Data frame: var.type (obs.raw, obs.scaled, g.raw, g.scaled), variance, n.eff.}
#' \item{ratios}{Data frame: ratio (a1, a2, a2.over.a1), value.}
#' \item{se.measurement}{Data frame: scale, sem (standard error of measurement for scale scores).}
#' \item{raw.to.scale}{Data frame: raw.score, scale.score, obs.freq, g.freq (probability mass under independence).}
#' \item{GalphaS}{Data frame: estimate, ci.lower, ci.upper, ci.method, B (if ci=TRUE).}
#'
#' @references
#' Almehrizi, R. S. (2013). Coefficient alpha and reliability of scale scores.
#' Applied Psychological Measurement, 37(6), 438-459. doi:10.1177/0146621613484983
#'
#' @examples
#' \dontrun{
#' # Generate dichotomous data (10 items, 500 persons)
#' set.seed(123)
#' resp <- matrix(rbinom(5000, 1, 0.6), ncol=10)
#' # Linear transformation to T-scores (mean=50, SD=10)
#' out1 <- GalphaScaled(resp, transformation="linear", target.mean=50, target.sd=10)
#' # Nonlinear: percentile ranks (empirical)
#' out2 <- GalphaScaled(resp, transformation="nonlinear", scale.type="percentile",
#'                     reference.dist="empirical")
#' }
#'
#'
#' @importFrom stats approx var
#'
#' @export
GalphaScaled <- function(data,
                        transformation = "linear",
                        scale.type = NULL,
                        target.mean = NULL,
                        target.sd = NULL,
                        reference.dist = "empirical",
                        target.skew = NULL,
                        target.kurtosis = NULL,
                        ci = FALSE,
                        ci.method = "perc",
                        B = 1000,
                        round.scale = FALSE,
                        truncate = TRUE,
                        verbose = FALSE) {

  # ---- Preliminary checks ----
  if (!is.matrix(data) && !is.data.frame(data)) {
    stop("data must be a matrix or data.frame with rows = individuals, columns = items.")
  }
  data <- as.matrix(data)
  if (any(is.na(data))) stop("Missing values are not allowed.")
  n_items <- ncol(data)
  n_persons <- nrow(data)

  # Check transformation argument
  transformation <- match.arg(transformation, c("linear", "nonlinear"))
  if (transformation == "linear") {
    if (is.null(target.mean) || is.null(target.sd)) {
      stop("For linear transformation, target.mean and target.sd must be provided.")
    }
    if (target.sd <= 0) stop("target.sd must be positive.")
    scale.type <- NULL  # not needed
  } else { # nonlinear
    if (is.null(scale.type)) {
      stop("For nonlinear transformation, scale.type must be specified.")
    }
    scale.type <- match.arg(scale.type, c("percentile", "stanine", "T", "IQ1", "IQ2", "custom"))
    if (scale.type == "custom" && (is.null(target.mean) || is.null(target.sd))) {
      stop("For custom nonlinear scale, target.mean and target.sd must be provided.")
    }
    # reference.dist: only "empirical" is implemented; warn otherwise
    if (!identical(reference.dist, "empirical")) {
      warning("reference.dist other than 'empirical' is not implemented yet. Using empirical distribution.")
      reference.dist <- "empirical"
    }
    if (!is.null(target.skew) || !is.null(target.kurtosis)) {
      warning("target.skew and target.kurtosis are reserved for future extensions and are currently ignored.")
    }
  }

  # ---- Step 1: compute proportions p_i(c_k) ----
  item_props <- vector("list", n_items)
  for (i in 1:n_items) {
    scores <- sort(unique(data[, i]))
    props <- table(data[, i]) / n_persons
    item_props[[i]] <- data.frame(item = i, score.point = as.numeric(names(props)), proportion = as.numeric(props))
  }
  props_df <- do.call(rbind, item_props)

  # ---- Step 2: Lord-Wingersky recursion to obtain g(x|pi) (Eqs. 16-17, p.8-9) ----
  first_item <- item_props[[1]]
  raw_vals <- first_item$score.point
  g_prob <- first_item$proportion
  for (i in 2:n_items) {
    curr_item <- item_props[[i]]
    new_vals <- outer(raw_vals, curr_item$score.point, "+")
    new_prob <- outer(g_prob, curr_item$proportion, "*")
    uniq_vals <- sort(unique(as.vector(new_vals)))
    prob_collapsed <- sapply(uniq_vals, function(v) sum(new_prob[new_vals == v]))
    raw_vals <- uniq_vals
    g_prob <- prob_collapsed
  }
  g_prob <- g_prob / sum(g_prob)
  g_dist <- data.frame(raw.score = raw_vals, g.prob = g_prob, g.cumprob = cumsum(g_prob))

  # ---- Step 3: observed raw score distribution f(x) ----
  raw_scores <- rowSums(data)
  obs_freq <- table(raw_scores)
  obs_raw_vals <- as.numeric(names(obs_freq))
  obs_prob <- as.numeric(obs_freq) / n_persons
  f_dist <- data.frame(raw.score = obs_raw_vals, obs.prob = obs_prob, obs.cumprob = cumsum(obs_prob))

  # ---- Step 4: raw-to-scale transformation function s(x) ----
  all_raw <- sort(unique(c(g_dist$raw.score, f_dist$raw.score)))
  s_x <- numeric(length(all_raw))

  if (transformation == "linear") {
    mean_raw <- mean(raw_scores)
    sd_raw <- stats::sd(raw_scores)
    s_x <- target.mean + (all_raw - mean_raw) / sd_raw * target.sd
    if (round.scale) s_x <- round(s_x)
  } else { # nonlinear
    if (scale.type == "percentile") {
      cum_lower <- stats::approx(f_dist$raw.score, f_dist$obs.cumprob, xout = all_raw, rule = 2, method = "constant", f = 0)$y
      cum_upper <- stats::approx(f_dist$raw.score, f_dist$obs.cumprob, xout = all_raw, rule = 2, method = "constant", f = 1)$y
      pr <- 100 * (cum_lower + 0.5 * (cum_upper - cum_lower))
      pr <- pmax(1, pmin(99, pr))
      s_x <- pr
    } else if (scale.type == "stanine") {
      if (reference.dist == "empirical") {
        percentiles <- stats::approx(f_dist$raw.score, f_dist$obs.cumprob, xout = all_raw, rule = 2, method = "linear")$y
        stanine_breaks <- c(0, 0.04, 0.11, 0.23, 0.40, 0.60, 0.77, 0.89, 0.96, 1)
        s_x <- findInterval(percentiles, stanine_breaks, rightmost.closed = TRUE)
        s_x <- pmin(9, pmax(1, s_x))
      } else {
        percentiles <- stats::approx(f_dist$raw.score, f_dist$obs.cumprob, xout = all_raw, rule = 2, method = "linear")$y
        z <- stats::qnorm(percentiles)
        stanine <- 5 + 2 * z
        s_x <- round(stanine)
        s_x <- pmax(1, pmin(9, s_x))
      }
    } else if (scale.type %in% c("T", "IQ1", "IQ2", "custom")) {
      if (scale.type == "T") {
        target.mean <- 50; target.sd <- 10
      } else if (scale.type == "IQ1") {
        target.mean <- 100; target.sd <- 15
      } else if (scale.type == "IQ2") {
        target.mean <- 100; target.sd <- 16
      } else if (scale.type == "custom") {
        if (is.null(target.mean) || is.null(target.sd)) stop("For custom scale, target.mean and target.sd required.")
      }
      cum_lower <- stats::approx(f_dist$raw.score, f_dist$obs.cumprob, xout = all_raw, rule = 2, method = "constant", f = 0)$y
      cum_upper <- stats::approx(f_dist$raw.score, f_dist$obs.cumprob, xout = all_raw, rule = 2, method = "constant", f = 1)$y
      pr_mid <- cum_lower + 0.5 * (cum_upper - cum_lower)
      pr_mid <- pmax(1e-6, pmin(1 - 1e-6, pr_mid))
      z <- stats::qnorm(pr_mid)
      s_x <- target.mean + z * target.sd
      if (round.scale) s_x <- round(s_x)
    } else {
      stop("Unimplemented scale.type for nonlinear transformation.")
    }
  }

  raw2scale <- data.frame(raw.score = all_raw, scale.score = s_x)

  # ---- Step 5: observed scale score variance sigma^2(s) ----
  person_raw <- rowSums(data)
  scale_vals <- raw2scale$scale.score[match(person_raw, raw2scale$raw.score)]
  if (any(is.na(scale_vals))) {
    scale_vals <- stats::approx(raw2scale$raw.score, raw2scale$scale.score, xout = person_raw, rule = 2)$y
  }
  E_s <- mean(scale_vals)
  sigma2_obs_s <- mean((scale_vals - E_s)^2)

  # ---- Step 6: g-distribution scale score variance sigma_g^2(s) ----
  g_raw <- g_dist$raw.score
  g_probs <- g_dist$g.prob
  g_scale <- raw2scale$scale.score[match(g_raw, raw2scale$raw.score)]
  if (any(is.na(g_scale))) {
    g_scale <- stats::approx(raw2scale$raw.score, raw2scale$scale.score, xout = g_raw, rule = 2)$y
  }
  E_g_s <- sum(g_scale * g_probs)
  sigma2_g_s <- sum(g_probs * (g_scale - E_g_s)^2)

  # ---- Raw variances for ratios ----
  sigma2_obs_x <- mean((raw_scores - mean(raw_scores))^2)
  E_g_x <- sum(g_dist$g.prob * g_dist$raw.score)
  sigma2_g_x <- sum(g_dist$g.prob * (g_dist$raw.score - E_g_x)^2)

  # ---- Step 7: compute Galpha_S (version with warning) ----
  n <- n_items
  error_var <- (n / (n - 1)) * (sigma2_g_s - (1/n) * sigma2_obs_s)

  if (error_var < 0) {
    if (truncate) {
      warning("Estimated error variance is negative (", round(error_var, 4),
              "). Truncating to 0 (Galpha_S set to 1).")
      error_var <- 0
    } else {
      warning("Estimated error variance is negative (", round(error_var, 4),
              "). Galpha_S > 1 is theoretically impossible; consider setting truncate=TRUE.")
    }
  }
  Galpha <- 1 - error_var / sigma2_obs_s
  if (truncate) Galpha <- pmax(0, pmin(1, Galpha))

  # ---- Step 8: SEM (con NA si error_var negativo) ----
  if (error_var >= 0) {
    sem <- sqrt(error_var)
  } else {
    sem <- NA
  }

    # ---- Step 9: Ratios a1, a2 ----
  a1 <- sigma2_obs_s / sigma2_obs_x
  a2 <- sigma2_g_s / sigma2_g_x
  ratio_a2_a1 <- a2 / a1

  # ---- Step 10: Bootstrap (if ci = TRUE) ----
  ci_lower <- ci_upper <- NA
  if (ci) {
    # Internal bootstrap function (no recursion to GalphaScaled)
    boot_one <- function(indices) {
      boot_data <- data[indices, ]
      n_boot <- ncol(boot_data)
      N_boot <- nrow(boot_data)
      # Proportions
      boot_props <- vector("list", n_boot)
      for (i in 1:n_boot) {
        tab <- table(boot_data[, i]) / N_boot
        boot_props[[i]] <- data.frame(score = as.numeric(names(tab)), prob = as.numeric(tab))
      }
      # g distribution
      g_raw_boot <- boot_props[[1]]$score
      g_p_boot <- boot_props[[1]]$prob
      for (i in 2:n_boot) {
        new_vals <- outer(g_raw_boot, boot_props[[i]]$score, "+")
        new_prob <- outer(g_p_boot, boot_props[[i]]$prob, "*")
        uniq <- sort(unique(as.vector(new_vals)))
        p_uniq <- numeric(length(uniq))
        for (j in seq_along(uniq)) p_uniq[j] <- sum(new_prob[new_vals == uniq[j]])
        g_raw_boot <- uniq
        g_p_boot <- p_uniq
      }
      g_p_boot <- g_p_boot / sum(g_p_boot)
      # observed raw scores
      boot_raw <- rowSums(boot_data)
      obs_freq_boot <- table(boot_raw)
      obs_vals_boot <- as.numeric(names(obs_freq_boot))
      obs_p_boot <- as.numeric(obs_freq_boot) / N_boot
      all_raw_boot <- sort(unique(c(g_raw_boot, obs_vals_boot)))
      # transformation mapping on bootstrap sample
      if (transformation == "linear") {
        m_raw <- mean(boot_raw)
        sd_raw <- stats::sd(boot_raw)
        s_x_boot <- target.mean + (all_raw_boot - m_raw) / sd_raw * target.sd
        if (round.scale) s_x_boot <- round(s_x_boot)
      } else {
        cum_obs_boot <- cumsum(obs_p_boot)
        if (scale.type == "percentile") {
          cum_lower <- stats::approx(obs_vals_boot, cum_obs_boot, xout = all_raw_boot, method = "constant", f = 0, rule = 2)$y
          cum_upper <- stats::approx(obs_vals_boot, cum_obs_boot, xout = all_raw_boot, method = "constant", f = 1, rule = 2)$y
          pr <- 100 * (cum_lower + 0.5 * (cum_upper - cum_lower))
          pr <- pmax(1, pmin(99, pr))
          s_x_boot <- pr
        } else if (scale.type == "stanine") {
          percentiles <- stats::approx(obs_vals_boot, cum_obs_boot, xout = all_raw_boot, rule = 2, method = "linear")$y
          stanine_breaks <- c(0, 0.04, 0.11, 0.23, 0.40, 0.60, 0.77, 0.89, 0.96, 1)
          s_x_boot <- findInterval(percentiles, stanine_breaks, rightmost.closed = TRUE)
          s_x_boot <- pmax(1, pmin(9, s_x_boot))
        } else if (scale.type %in% c("T", "IQ1", "IQ2", "custom")) {
          if (scale.type == "T") { tmean <- 50; tsd <- 10 }
          else if (scale.type == "IQ1") { tmean <- 100; tsd <- 15 }
          else if (scale.type == "IQ2") { tmean <- 100; tsd <- 16 }
          else { tmean <- target.mean; tsd <- target.sd }
          cum_lower <- stats::approx(obs_vals_boot, cum_obs_boot, xout = all_raw_boot, method = "constant", f = 0, rule = 2)$y
          cum_upper <- stats::approx(obs_vals_boot, cum_obs_boot, xout = all_raw_boot, method = "constant", f = 1, rule = 2)$y
          pr_mid <- cum_lower + 0.5 * (cum_upper - cum_lower)
          pr_mid <- pmax(1e-6, pmin(1 - 1e-6, pr_mid))
          z <- stats::qnorm(pr_mid)
          s_x_boot <- tmean + z * tsd
          if (round.scale) s_x_boot <- round(s_x_boot)
        }
      }
      # observed scale variance
      boot_scale <- stats::approx(all_raw_boot, s_x_boot, xout = boot_raw, rule = 2)$y
      sigma2_obs_s_boot <- mean((boot_scale - mean(boot_scale))^2)
      # g scale variance
      g_scale_boot <- stats::approx(all_raw_boot, s_x_boot, xout = g_raw_boot, rule = 2)$y
      E_g_s_boot <- sum(g_scale_boot * g_p_boot)
      sigma2_g_s_boot <- sum(g_p_boot * (g_scale_boot - E_g_s_boot)^2)
      n_b <- n_boot
      error_var_boot <- (n_b / (n_b - 1)) * (sigma2_g_s_boot - (1/n_b) * sigma2_obs_s_boot)
      if (truncate && error_var_boot < 0) error_var_boot <- 0
      G <- 1 - error_var_boot / sigma2_obs_s_boot
      if (truncate) G <- max(0, min(1, G))
      return(G)
    }

    boot_reps <- numeric(B)
    if (verbose) cat("Bootstrapping", B, "replicates...\n")
    for (b in 1:B) {
      indices <- sample(1:n_persons, size = n_persons, replace = TRUE)
      boot_reps[b] <- boot_one(indices)
      if (verbose && b %% 100 == 0) cat("  Finished", b, "replicates\n")
    }
    ci_method <- match.arg(ci.method, c("perc", "bca", "norm"))
    if (ci_method == "perc") {
      ci_lower <- stats::quantile(boot_reps, 0.025, na.rm = TRUE)
      ci_upper <- stats::quantile(boot_reps, 0.975, na.rm = TRUE)
    } else if (ci_method == "norm") {
      se_boot <- stats::sd(boot_reps, na.rm = TRUE)
      ci_lower <- Galpha - stats::qnorm(0.975) * se_boot
      ci_upper <- Galpha + stats::qnorm(0.975) * se_boot
    } else {
      warning("BCa not fully implemented; using percentile method.")
      ci_lower <- stats::quantile(boot_reps, 0.025, na.rm = TRUE)
      ci_upper <- stats::quantile(boot_reps, 0.975, na.rm = TRUE)
    }
  }

  # ---- Step 11: Build output list ----
  props_out <- props_df
  lord_out <- data.frame(raw.score = g_dist$raw.score, g.prob = g_dist$g.prob, g.cumprob = g_dist$g.cumprob)
  var_df <- data.frame(var.type = c("obs.raw", "obs.scaled", "g.raw", "g.scaled"),
                       variance = c(sigma2_obs_x, sigma2_obs_s, sigma2_g_x, sigma2_g_s),
                       n.eff = c(n_persons, n_persons, NA, NA))
  ratio_df <- data.frame(ratio = c("a1", "a2", "a2.over.a1"), value = c(a1, a2, ratio_a2_a1))
  sem_df <- data.frame(scale = "scaled", sem = sem)
  raw2scale_out <- data.frame(raw.score = all_raw, scale.score = s_x)
  obs_freq_all <- table(factor(raw_scores, levels = all_raw))
  raw2scale_out$obs.freq <- as.vector(obs_freq_all)
  raw2scale_out$g.freq <- g_dist$g.prob[match(all_raw, g_dist$raw.score)]
  raw2scale_out$g.freq[is.na(raw2scale_out$g.freq)] <- 0
  if (ci) {
    galpha_out <- data.frame(estimate = Galpha, ci.lower = ci_lower, ci.upper = ci_upper,
                             ci.method = ci_method, B = B)
  } else {
    galpha_out <- data.frame(estimate = Galpha, ci.lower = NA, ci.upper = NA,
                             ci.method = NA, B = NA)
  }

  result <- list(proportions = props_out,
                 lord.wingersky = lord_out,
                 variances = var_df,
                 ratios = ratio_df,
                 se.measurement = sem_df,
                 raw.to.scale = raw2scale_out,
                 GalphaS = galpha_out)
  class(result) <- c("GalphaScaled", "list")
  return(result)
}

#' Print method for GalphaScaled objects
#' @param x An object of class "GalphaScaled"
#' @param ... Additional arguments (unused)
#' @export
print.GalphaScaled <- function(x, ...) {
  cat("Generalized Coefficient Alpha for Scale Scores (Almehrizi, 2013)\n")
  cat("Galpha_S estimate:", x$GalphaS$estimate, "\n")
  if (!is.na(x$GalphaS$ci.lower)) {
    cat("Bootstrap", x$GalphaS$ci.method, "CI: [", x$GalphaS$ci.lower, ", ", x$GalphaS$ci.upper, "]\n")
  }
  cat("\nVariances:\n")
  print(x$variances)
  cat("\nRatios a1, a2, a2/a1:\n")
  print(x$ratios)
  cat("\nStandard error of measurement (scale scores):", x$se.measurement$sem, "\n")
  invisible(x)
}
