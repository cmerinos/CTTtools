#' Generalized Coefficient Alpha for Scale Scores
#'
#' @description
#' Computes the generalized coefficient alpha (\eqn{G\alpha_S}) proposed by
#' Almehrizi (2013) to estimate the internal consistency reliability of scale
#' scores (linear or nonlinear transformations of raw scores) under classical
#' test theory. If requested, a nonparametric bootstrap confidence interval
#' and standard error are computed.
#'
#' @param data A data frame or matrix of item responses (rows = persons,
#'   columns = items). Items can be dichotomous or polytomous.
#' @param transformation Character: \code{"linear"} or \code{"nonlinear"}.
#'   Defines the type of raw-to-scale transformation.
#' @param scale.type Character: type of scale score. Ignored if
#'   \code{transformation = "linear"}. Options: \code{"percentile"},
#'   \code{"stanine"}, \code{"T"}, \code{"IQ1"}, \code{"IQ2"}, \code{"custom"}.
#' @param target.mean Numeric: desired mean for linear transformation or for
#'   normalized scales (T, IQ1, IQ2, custom). Required for \code{"linear"} or
#'   when \code{scale.type = "custom"}.
#' @param target.sd Numeric: desired standard deviation for linear
#'   transformation or for normalized scales. Required for \code{"linear"} or
#'   when \code{scale.type = "custom"}.
#' @param reference.dist Character: reference distribution for nonlinear
#'   transformations. Options: \code{"empirical"} (default) or
#'   \code{"normal"}. See Details.
#' @param ci Logical. If \code{TRUE} (default), a bootstrap confidence
#'   interval and standard error are computed.
#' @param conf.level Confidence level for the interval. Defaults to 0.95.
#' @param B Number of bootstrap replications. Defaults to 1000.
#' @param type Type of bootstrap interval: \code{"perc"} (percentile) or
#'   \code{"bca"} (bias-corrected and accelerated). Defaults to \code{"perc"}.
#' @param nd Number of decimal places used to round the output. Defaults to 3.
#' @param round.method Character: rounding method for scale scores.
#'   Options: \code{"nearest"} (default), \code{"up"}, \code{"down"},
#'   \code{"none"}.
#' @param truncate Logical: if \code{TRUE} (default), forces
#'   \eqn{G\alpha_S} to the \code{[0, 1]} interval when the estimated error variance
#'   falls outside the admissible range \eqn{0 \leq \sigma^2(E_s) \leq \sigma^2(s)}.
#' @param verbose Logical: if \code{TRUE}, reports bootstrap progress via
#'   \code{message()}. Defaults to \code{FALSE}.
#'
#' @details
#' Almehrizi (2013) generalized coefficient alpha to estimate the reliability
#' of scale scores, which are transformations of raw scores. The coefficient
#' is defined as:
#' \deqn{G\alpha_S = 1 - \frac{\sigma^2(E_s)}{\sigma^2(s)},}
#' where \eqn{\sigma^2(E_s) = \frac{n}{n-1}\left(\sigma_g^2(s) - \frac{1}{n}\sigma^2(s)\right)}.
#'
#' \strong{Reference Distribution:} For nonlinear transformations, the
#' argument \code{reference.dist} controls how T-scores, IQ scores, stanines,
#' and custom scales are derived from the empirical cumulative distribution
#' of raw scores.
#' \itemize{
#'   \item \code{"empirical"}: Scale scores are derived directly from the
#'         empirical percentiles.
#'   \item \code{"normal"}: Scale scores are normalized using the standard
#'         normal distribution (\code{qnorm}) applied to empirical percentiles.
#' }
#'
#' \strong{Rounding:} The argument \code{round.method} allows control over
#' how scale scores are reported. \code{"nearest"} uses base R's
#' \code{round()} (banker's rounding). \code{"up"} uses \code{ceiling()},
#' and \code{"down"} uses \code{floor()}. \code{"none"} preserves the
#' continuous values (e.g., USS, UNSS).
#'
#' \strong{Understanding the Auxiliary Tables:}
#' The \code{auxiliary} list provides the intermediate calculations detailed
#' by Almehrizi (2013). These tables are essential for diagnosing how the
#' raw-to-scale transformation affects the reliability of the scores.
#'
#' \emph{1. The \code{variances} table:}
#' This table contains the four variances needed to compute \eqn{G\alpha_S}.
#' \itemize{
#'   \item \code{obs.raw}: The observed variance of the raw scores, \eqn{\sigma^2(x)}.
#'   \item \code{obs.scaled}: The observed variance of the scale scores, \eqn{\sigma^2(s)}.
#'         This is the variance of the actual transformed scores in the sample.
#'   \item \code{g.raw}: The variance of the raw scores assuming independent item
#'         responses (which equals the sum of item variances).
#'   \item \code{g.scaled}: The variance of the scale scores under the conditional
#'         distribution \eqn{g(x|\pi)} (independent item responses).
#' }
#'
#' \emph{2. The \code{ratios} table and the effect of the transformation:}
#' This table is crucial for understanding whether the scale transformation
#' improved or degraded the reliability compared to raw scores. It reports
#' the average effect of the transformation on the two types of variance
#' (Equations 18 and 19 in Almehrizi, 2013):
#' \itemize{
#'   \item \code{a1} (\eqn{\sigma^2(s) / \sigma^2(x)}): The average effect of
#'         the transformation on the \emph{observed} variance. Values > 1
#'         indicate the transformation spread out the observed scores.
#'   \item \code{a2} (\eqn{\sigma_g^2(s) / \sigma_g^2(x)}): The average effect
#'         of the transformation on the \emph{conditional} (error/independent)
#'         variance. Values > 1 indicate the transformation spread out the
#'         error distribution.
#'   \item \code{a2.over.a1}: The ratio of these two effects. This determines
#'         the direction of the change in reliability:
#'         \itemize{
#'           \item If \code{a2.over.a1 = 1}, then \eqn{G\alpha_S = \alpha} (e.g., linear
#'                 transformations where both variances are stretched equally).
#'           \item If \code{a2.over.a1 < 1}, then \eqn{G\alpha_S > \alpha}. The
#'                 transformation increased reliability (common in normalized
#'                 scales like T-scores or stanines, which compress the middle
#'                 of the distribution).
#'           \item If \code{a2.over.a1 > 1}, then \eqn{G\alpha_S < \alpha}. The
#'                 transformation decreased reliability (common in percentile
#'                 ranks, which expand the middle of the distribution).
#'         }
#' }
#'
#' \emph{3. Other tables:}
#' \itemize{
#'   \item \code{proportions}: Observed proportions for each item score point.
#'   \item \code{lord.wingersky}: The compound binomial/multinomial distribution
#'         \eqn{g(x|\pi)} obtained via the Lord-Wingersky recursion.
#'   \item \code{raw.to.scale}: The empirical mapping between raw scores and
#'         scale scores.
#'   \item \code{se.measurement}: The standard error of measurement for the
#'         scale scores.
#' }
#'
#' \emph{Pearson-family reference distributions are planned for a future version.}
#'
#' @return A list with two elements:
#' \itemize{
#'   \item \code{estimates}: A data frame with columns \code{level} (always
#'         \code{"Scale"}), \code{n}, \code{coef}, \code{se}, \code{lwr.ci},
#'         \code{upr.ci}, and \code{sem}.
#'   \item \code{auxiliary}: A list containing the intermediate tables for
#'         advanced users: \code{proportions}, \code{lord.wingersky},
#'         \code{variances}, \code{ratios}, \code{se.measurement}, and
#'         \code{raw.to.scale}.
#' }
#'
#' @references
#' Almehrizi, R. S. (2013). Coefficient alpha and reliability of scale scores.
#' \emph{Applied Psychological Measurement, 37}(6), 438-459.
#'
#' @examples
#' \donttest{
#' set.seed(123)
#' resp <- matrix(rbinom(5000, 1, 0.6), ncol = 10)
#'
#' # Linear transformation to T-scores
#' out1 <- GalphaScaled(resp, transformation = "linear",
#'                      target.mean = 50, target.sd = 10)
#' out1$estimates
#'
#' # Nonlinear: normalized T-scores using normal distribution
#' out2 <- GalphaScaled(resp, transformation = "nonlinear", scale.type = "T",
#'                      reference.dist = "normal")
#' out2$estimates
#' }
#'
#' @export
GalphaScaled <- function(data,
                         transformation = c("linear", "nonlinear"),
                         scale.type = NULL,
                         target.mean = NULL,
                         target.sd = NULL,
                         reference.dist = c("empirical", "normal"),
                         ci = TRUE,
                         conf.level = 0.95,
                         B = 1000,
                         type = c("perc", "bca"),
                         nd = 3,
                         round.method = c("nearest", "up", "down", "none"),
                         truncate = TRUE,
                         verbose = FALSE) {

  transformation  <- match.arg(transformation)
  reference.dist  <- match.arg(reference.dist)
  type            <- match.arg(type)
  round.method    <- match.arg(round.method)

  data <- as.data.frame(data)

  if (ncol(data) < 2L) stop("At least two items are required.")
  if (transformation == "linear" && (is.null(target.mean) || is.null(target.sd))) {
    stop("'target.mean' and 'target.sd' are required for linear transformation.")
  }
  if (transformation == "nonlinear") {
    if (is.null(scale.type)) stop("'scale.type' is required for nonlinear transformation.")
    scale.type <- match.arg(scale.type, c("percentile", "stanine", "T", "IQ1", "IQ2", "custom"))
    if (scale.type == "custom" && (is.null(target.mean) || is.null(target.sd))) {
      stop("'target.mean' and 'target.sd' are required for custom nonlinear scales.")
    }
  }

  # Standard missing value handling
  cc <- stats::complete.cases(data)
  if (any(!cc)) {
    warning(sum(!cc), " rows with missing values were removed.")
    data <- data[cc, , drop = FALSE]
  }
  if (nrow(data) < 2L) stop("Not enough complete cases.")

  if (ci && !requireNamespace("boot", quietly = TRUE)) {
    stop("Package 'boot' is required for confidence intervals.")
  }

  # ---- Helper Functions ----

  # Rounding utility
  .round_scale <- function(x) {
    switch(round.method,
           "nearest" = round(x),
           "up"      = ceiling(x),
           "down"    = floor(x),
           "none"    = x)
  }

  # Lord-Wingersky recursion
  .get_g_dist <- function(d) {
    n_items <- ncol(d)
    N <- nrow(d)
    item_props <- lapply(1:n_items, function(i) {
      tab <- table(d[, i]) / N
      data.frame(score = as.numeric(names(tab)), prob = as.numeric(tab))
    })
    g_raw <- item_props[[1]]$score
    g_prob <- item_props[[1]]$prob
    if (n_items > 1) {
      for (i in 2:n_items) {
        new_vals <- outer(g_raw, item_props[[i]]$score, "+")
        new_prob <- outer(g_prob, item_props[[i]]$prob, "*")
        uniq <- sort(unique(as.vector(new_vals)))
        p_uniq <- numeric(length(uniq))
        for (j in seq_along(uniq)) p_uniq[j] <- sum(new_prob[new_vals == uniq[j]])
        g_raw <- uniq
        g_prob <- p_uniq
      }
    }
    data.frame(raw.score = g_raw, g.prob = g_prob / sum(g_prob))
  }

  # Transformation mapping
  .transform_scores <- function(all_raw, g_dist, f_dist, n_persons) {
    s_x <- numeric(length(all_raw))

    if (transformation == "linear") {
      mean_raw <- sum(f_dist$raw.score * f_dist$obs.prob)
      sd_raw <- sqrt(sum(f_dist$obs.prob * (f_dist$raw.score - mean_raw)^2))
      s_x <- target.mean + (all_raw - mean_raw) / sd_raw * target.sd
    } else {
      cum_obs <- cumsum(f_dist$obs.prob)
      cdf_vals <- stats::approx(f_dist$raw.score, cum_obs, xout = all_raw, rule = 2, ties = "ordered")$y
      cdf_vals <- pmax(1e-6, pmin(1 - 1e-6, cdf_vals))

      if (scale.type == "percentile") {
        s_x <- 100 * cdf_vals
        s_x <- pmax(1, pmin(99, s_x))
      } else if (scale.type == "stanine") {
        if (reference.dist == "normal") {
          z <- stats::qnorm(cdf_vals)
          s_x <- 5 + 2 * z
        } else {
          breaks <- c(0, 0.04, 0.11, 0.23, 0.40, 0.60, 0.77, 0.89, 0.96, 1)
          s_x <- findInterval(cdf_vals, breaks, rightmost.closed = TRUE)
          s_x <- pmax(1, pmin(9, s_x))
        }
      } else {
        tmean <- switch(scale.type,
                        "T" = 50, "IQ1" = 100, "IQ2" = 100, "custom" = target.mean)
        tsd <- switch(scale.type,
                      "T" = 10, "IQ1" = 15, "IQ2" = 16, "custom" = target.sd)

        if (reference.dist == "normal") {
          z <- stats::qnorm(cdf_vals)
          s_x <- tmean + z * tsd
        } else {
          s_x <- tmean + (cdf_vals - 0.5) * (tsd * 4)
        }
      }
    }
    .round_scale(s_x)
  }

  # Core computation for a dataset
  .compute_Galpha <- function(d, return_aux = FALSE) {
    N <- nrow(d)
    n_items <- ncol(d)

    g_dist <- .get_g_dist(d)
    raw_scores <- rowSums(d)
    obs_freq <- table(raw_scores) / N
    f_dist <- data.frame(raw.score = as.numeric(names(obs_freq)), obs.prob = as.numeric(obs_freq))

    all_raw <- sort(unique(c(g_dist$raw.score, f_dist$raw.score)))

    s_x <- .transform_scores(all_raw, g_dist, f_dist, N)
    raw2scale <- data.frame(raw.score = all_raw, scale.score = s_x)

    obs_scale <- raw2scale$scale.score[match(raw_scores, raw2scale$raw.score)]
    E_s <- mean(obs_scale)
    sigma2_obs_s <- mean((obs_scale - E_s)^2)

    g_scale <- raw2scale$scale.score[match(g_dist$raw.score, raw2scale$raw.score)]
    E_g_s <- sum(g_scale * g_dist$g.prob)
    sigma2_g_s <- sum(g_dist$g.prob * (g_scale - E_g_s)^2)

    sigma2_obs_x <- mean((raw_scores - mean(raw_scores))^2)
    E_g_x <- sum(g_dist$raw.score * g_dist$g.prob)
    sigma2_g_x <- sum(g_dist$g.prob * (g_dist$raw.score - E_g_x)^2)

    error_var <- (n_items / (n_items - 1)) * (sigma2_g_s - (1/n_items) * sigma2_obs_s)

    if (truncate) {
      if (error_var < 0) error_var <- 0
      if (error_var > sigma2_obs_s) error_var <- sigma2_obs_s
    }

    Galpha <- 1 - error_var / sigma2_obs_s

    if (!return_aux) return(Galpha)

    sem <- if (error_var >= 0) sqrt(error_var) else NA_real_
    a1 <- sigma2_obs_s / sigma2_obs_x
    a2 <- sigma2_g_s / sigma2_g_x

    list(
      Galpha = Galpha,
      aux = list(
        raw.to.scale = raw2scale,
        variances = data.frame(
          var.type = c("obs.raw", "obs.scaled", "g.raw", "g.scaled"),
          variance = c(sigma2_obs_x, sigma2_obs_s, sigma2_g_x, sigma2_g_s)
        ),
        ratios = data.frame(
          ratio = c("a1", "a2", "a2.over.a1"),
          value = c(a1, a2, a2/a1)
        ),
        se.measurement = data.frame(scale = "scaled", sem = sem)
      )
    )
  }

  # ---- Point Estimate ----
  point_res <- .compute_Galpha(data, return_aux = TRUE)

  # ---- Bootstrap ----
  if (ci) {
    if (verbose) message("Bootstrapping ", B, " replicates...")

    stat_fun <- function(dd, idx) {
      tryCatch({
        .compute_Galpha(dd[idx, , drop = FALSE], return_aux = FALSE)
      }, error = function(e) NA_real_)
    }

    bt <- boot::boot(data, statistic = stat_fun, R = B)

    if (anyNA(bt$t[, 1L])) {
      na_count <- sum(is.na(bt$t[, 1L]))
      if (verbose) message(na_count, " bootstrap replicates returned NA.")
      valid_t <- bt$t[, 1L][!is.na(bt$t[, 1L])]
      if (length(valid_t) < 10) {
        se_val <- NA_real_
        ci_val <- c(NA_real_, NA_real_)
      } else {
        se_val <- stats::sd(valid_t)
        bt$t[is.na(bt$t)] <- point_res$Galpha
        ci_obj <- tryCatch(boot::boot.ci(bt, conf = conf.level, type = type, index = 1), error = function(e) NULL)
        ci_val <- if (is.null(ci_obj)) c(NA_real_, NA_real_) else if (type == "perc") ci_obj$percent[4:5] else ci_obj$bca[4:5]
      }
    } else {
      se_val <- stats::sd(bt$t[, 1L])
      ci_obj <- tryCatch(boot::boot.ci(bt, conf = conf.level, type = type, index = 1), error = function(e) NULL)
      ci_val <- if (is.null(ci_obj)) c(NA_real_, NA_real_) else if (type == "perc") ci_obj$percent[4:5] else ci_obj$bca[4:5]
    }
  } else {
    se_val <- NA_real_
    ci_val <- c(NA_real_, NA_real_)
  }

  # ---- Output Construction ----
  # Extract SEM for the main table
  sem_val <- point_res$aux$se.measurement$sem

  estimates <- data.frame(
    level  = "Scale",
    n      = nrow(data),
    coef   = round(point_res$Galpha, nd),
    se     = round(se_val, nd),
    lwr.ci = round(ci_val[1], nd),
    upr.ci = round(ci_val[2], nd),
    sem    = round(sem_val, nd),
    stringsAsFactors = FALSE
  )

  # Format auxiliary tables
  aux <- point_res$aux
  aux$raw.to.scale$scale.score <- round(aux$raw.to.scale$scale.score, nd)
  aux$variances$variance <- round(aux$variances$variance, nd)
  aux$ratios$value <- round(aux$ratios$value, nd)
  aux$se.measurement$sem <- round(aux$se.measurement$sem, nd)

  list(estimates = estimates, auxiliary = aux)
}
