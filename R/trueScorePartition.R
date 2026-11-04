#' True-Score Variance Partition
#'
#' @description
#' Partition an observed score variance into true-score and error variance
#' components using a user-supplied reliability coefficient, and report the
#' percentages of true and error variance.
#'
#' @param reliability Numeric scalar or vector of reliability coefficients in \code{[0, 1]}.
#' @param var Numeric scalar or vector with the observed score variance(s).
#' @param labels Optional character vector with labels for each entry.
#' @param lwr.ci Optional numeric vector with the lower confidence limits of the reliability.
#' @param upr.ci Optional numeric vector with the upper confidence limits of the reliability.
#' @param conf.level Confidence level (only used for documentation; the output
#'   columns are always named `lwr.ci` and `upr.ci`). Defaults to 0.95.
#'
#' @return A data frame with one row per scale and columns:
#'   `level`, `reliability`, `var`, `var.T`, `var.E`, `sem`,
#'   `var.T.pct`, `var.E.pct`, and optionally `lwr.ci`, `upr.ci`,
#'   `var.T.lwr`, `var.T.upr`, `var.E.lwr`, `var.E.upr`.
#'
#' @export
trueScorePartition <- function(reliability, var, labels = NULL,
                               lwr.ci = NULL, upr.ci = NULL,
                               conf.level = 0.95) {
  n <- length(reliability)
  if (length(var) == 1L) var <- rep(var, n)
  if (length(var) != n) stop("`var` must have length 1 or length(reliability).")
  if (any(reliability < 0 | reliability > 1)) stop("`reliability` must be in [0,1].")
  if (any(var <= 0)) stop("`var` must be strictly positive.")

  has.ci <- !is.null(lwr.ci) && !is.null(upr.ci)
  if (has.ci) {
    if (length(lwr.ci) == 1L) lwr.ci <- rep(lwr.ci, n)
    if (length(upr.ci) == 1L) upr.ci <- rep(upr.ci, n)
    if (length(lwr.ci) != n || length(upr.ci) != n) stop("CI lengths must match.")
  }

  if (is.null(labels)) {
    labels <- if (!is.null(names(reliability))) names(reliability) else paste0("scale_", seq_len(n))
  }

  df <- data.frame(
    level       = labels,
    reliability = reliability,
    var         = var,
    var.T       = reliability * var,
    var.E       = (1 - reliability) * var,
    sem         = sqrt((1 - reliability) * var),
    var.T.pct   = 100 * reliability,
    var.E.pct   = 100 * (1 - reliability),
    stringsAsFactors = FALSE
  )

  if (has.ci) {
    df$lwr.ci    <- lwr.ci
    df$upr.ci    <- upr.ci
    df$var.T.lwr <- lwr.ci * var
    df$var.T.upr <- upr.ci * var
    df$var.E.lwr <- (1 - upr.ci) * var
    df$var.E.upr <- (1 - lwr.ci) * var
  }

  df
}
