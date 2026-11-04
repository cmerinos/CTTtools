#' MOVER Comparison of Two Independent Estimates
#'
#' @description
#' Computes a MOVER (Method of Variance Estimates Recovery; Zou & Donner,
#' 2008) confidence interval for the difference or ratio between two
#' independent estimates, using only the point estimate and confidence
#' limits of each.
#'
#' @param est1,lwr1,upr1 Point estimate and confidence limits of the first
#'   estimate (e.g., reliability coefficient for group 1).
#' @param est2,lwr2,upr2 Point estimate and confidence limits of the second
#'   estimate (e.g., reliability coefficient for group 2).
#' @param type Comparison type: \code{"difference"} (default) or
#'   \code{"ratio"}.
#' @param conf.level Confidence level of the input intervals. Defaults to 0.95.
#' @param nd Number of decimal places used to round the output. Defaults to 3.
#' @param independent Logical. If \code{FALSE}, the function stops, because
#'   MOVER assumes independent estimates. Correlated estimates (e.g., two
#'   coefficients computed on the same sample) are not supported. Defaults to
#'   \code{TRUE}.
#'
#' @details
#' This function implements the MOVER approach of Zou and Donner (2008) for
#' comparing two independent estimates. For a difference
#' \eqn{\theta_1 - \theta_2}, the interval is
#' \deqn{(\hat\theta_1 - \hat\theta_2) \pm \sqrt{(\hat\theta_1 - L_1)^2 + (U_2 - \hat\theta_2)^2}}
#' for the lower limit and an analogous expression for the upper limit.
#'
#' For a ratio \eqn{\theta_1 / \theta_2}, the same formula is applied on the
#' log scale and then back-transformed. The ratio option requires strictly
#' positive point estimates; if either lower limit is non-positive, the
#' corresponding log-scale limit is \eqn{-\infty} and the resulting ratio
#' lower bound is 0, with a warning.
#'
#' \strong{This is an exploratory heuristic, not a formal test.} MOVER
#' produces an interval, not a p-value; the function deliberately does not
#' report a test statistic. Applying MOVER to reliability coefficients is
#' an approximation whose properties under bootstrap intervals have not
#' been formally established, so results should be interpreted as a
#' descriptive aid.
#'
#' @return A one-row data frame with columns \code{comparison},
#'   \code{est1}, \code{est2}, \code{estimate}, \code{lwr.ci}, \code{upr.ci}.
#'
#' @references
#' Zou, G. Y., & Donner, A. (2008). Construction of confidence limits about
#' effect measures for a single study. \emph{Statistics in Medicine, 27}(10),
#' 1691-1701.
#'
#' Donner, A., & Zou, G. Y. (2012). Closed-form confidence intervals for
#' functions of the intraclass correlation coefficient. \emph{Statistical
#' Methods in Medical Research, 21}(4), 347-359.
#'
#' @examples
#' # Comparing two independent reliability coefficients (difference)
#' MOVERcompare(est1 = 0.85, lwr1 = 0.78, upr1 = 0.91,
#'              est2 = 0.79, lwr2 = 0.71, upr2 = 0.86)
#'
#' # Ratio comparison
#' MOVERcompare(est1 = 0.85, lwr1 = 0.78, upr1 = 0.91,
#'              est2 = 0.79, lwr2 = 0.71, upr2 = 0.86,
#'              type = "ratio")
#'
#' @export
MOVERcompare <- function(est1, lwr1, upr1,
                         est2, lwr2, upr2,
                         type = c("difference", "ratio"),
                         conf.level = 0.95,
                         nd = 3,
                         independent = TRUE) {

  type <- match.arg(type)

  if (!isTRUE(independent))
    stop("MOVER requires independent estimates. ",
         "Correlated estimates (e.g., two coefficients computed on the same ",
         "sample) are not supported by this function.")

  vals <- list(est1 = est1, lwr1 = lwr1, upr1 = upr1,
               est2 = est2, lwr2 = lwr2, upr2 = upr2)
  for (nm in names(vals)) {
    v <- vals[[nm]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v))
      stop("'", nm, "' must be a single non-missing numeric value.")
  }

  if (lwr1 > est1 || est1 > upr1)
    stop("For estimate 1: must satisfy lwr1 <= est1 <= upr1.")
  if (lwr2 > est2 || est2 > upr2)
    stop("For estimate 2: must satisfy lwr2 <= est2 <= upr2.")

  if (type == "difference") {

    estimate <- est1 - est2
    lwr <- estimate - sqrt((est1 - lwr1)^2 + (upr2 - est2)^2)
    upr <- estimate + sqrt((upr1 - est1)^2 + (est2 - lwr2)^2)
    comparison <- "group1 - group2"

  } else {

    if (est1 <= 0 || est2 <= 0)
      stop("For 'ratio', est1 and est2 must be strictly positive.")

    log_est1 <- log(est1); log_est2 <- log(est2)
    log_lwr1 <- if (lwr1 > 0) log(lwr1) else -Inf
    log_upr1 <- log(upr1)
    log_lwr2 <- if (lwr2 > 0) log(lwr2) else -Inf
    log_upr2 <- log(upr2)

    if (lwr1 <= 0 || lwr2 <= 0)
      warning("At least one lower limit is <= 0; the ratio interval ",
              "uses -Inf on the log scale and its lower bound will be 0.")

    log_diff <- log_est1 - log_est2
    log_lwr <- log_diff - sqrt((log_est1 - log_lwr1)^2 + (log_upr2 - log_est2)^2)
    log_upr <- log_diff + sqrt((log_upr1 - log_est1)^2 + (log_est2 - log_lwr2)^2)

    estimate <- exp(log_diff)
    lwr <- exp(log_lwr)
    upr <- exp(log_upr)
    comparison <- "group1 / group2"
  }

  data.frame(
    comparison = comparison,
    est1       = round(est1, nd),
    est2       = round(est2, nd),
    estimate   = round(estimate, nd),
    lwr.ci     = round(lwr, nd),
    upr.ci     = round(upr, nd),
    stringsAsFactors = FALSE
  )
}
