#' True-Score Variance Partition
#'
#' Partition an observed score variance into true-score and error variance
#' components using a user-supplied reliability coefficient. This is a manual,
#' algebraic calculator: reliability is not estimated internally, it must be
#' provided by the user. The function is vectorized over `reliability`, so a
#' single call can produce the partition for several scales or for several
#' hypothetical reliability values on the same scale.
#'
#' @param reliability Numeric scalar or vector of reliability coefficients
#'   (e.g., Cronbach's alpha, omega, test-retest). Each value must lie in
#'   \code{[0, 1]}.
#' @param var.X Numeric scalar or vector with the observed score variance(s).
#'   Must be strictly positive. If length 1 and \code{length(reliability) > 1},
#'   the value is recycled.
#' @param lwr.ci Optional numeric vector with the lower confidence limits of
#'   the reliability coefficient(s). Same length as \code{reliability}, or
#'   \code{NULL}. Must satisfy \code{0 <= lwr.ci < upr.ci <= 1}.
#' @param upr.ci Optional numeric vector with the upper confidence limits of
#'   the reliability coefficient(s). Same length as \code{reliability}, or
#'   \code{NULL}. Required if \code{lwr.ci} is supplied.
#' @param scale.names Optional character vector with labels for each entry.
#'   If \code{NULL} and \code{reliability} has names, those names are used.
#'   Otherwise, entries are labelled \code{"scale_1"}, \code{"scale_2"}, ...
#' @param conf.level Confidence level associated with \code{lwr.ci} and
#'   \code{upr.ci}. Default is \code{0.95}. Used to prefix the row names of
#'   the confidence-limit entries of the returned \code{data.frame} (e.g.,
#'   \code{95.var.T.lwr}). Ignored when no confidence limits are supplied.
#'
#' @return A \code{data.frame} with one column per scale (or per hypothetical
#'   reliability value) and one row per indicator. The row names are, in order,
#'   \code{reliability}, \code{var.X}, \code{var.T}, \code{var.E}, and
#'   \code{sem}. When confidence limits are supplied, four additional rows are
#'   added, prefixed by the confidence level expressed as a percentage:
#'   \code{95.var.T.lwr}, \code{95.var.T.upr}, \code{95.var.E.lwr}, and
#'   \code{95.var.E.upr}.
#'
#' @details
#' The partition follows the classical true-score model, from Kelley's (1927)
#' work on variance decomposition and the systematic formulation of classical
#' theory (Gulliksen, 1950; Lord & Novick, 1968; Novick, 1966):
#'
#' \deqn{var_X = var_T + var_E}
#' where \eqn{var_T = rel \cdot var_X} and \eqn{var_E = (1 - rel) \cdot var_X}.
#' The standard error of measurement is
#' \eqn{SEM = \sqrt{var_E} = sd_X \sqrt{1 - rel}}{SEM = sd_X * sqrt(1 - rel)}.
#'
#' When confidence limits for the reliability are supplied, they are
#' transformed into limits for the true-score and error variances:
#' \deqn{var_T^{(l)} = rel^{(l)} \cdot var_X, \quad
#'       var_T^{(u)} = rel^{(u)} \cdot var_X}
#' \deqn{var_E^{(l)} = (1 - rel^{(u)}) \cdot var_X, \quad
#'       var_E^{(u)} = (1 - rel^{(l)}) \cdot var_X}
#' Note that the two intervals are mirror images: as the upper limit of
#' \eqn{var_T} grows, the lower limit of \eqn{var_E} grows by the same amount
#' in the opposite direction, reflecting the fact that
#' \eqn{var_T + var_E = var_X} is fixed.
#'
#' @references
#' Kelley, T. L. (1927). \emph{Interpretation of Educational Measurements}.
#'   World Book Company.
#'
#' Gulliksen, H. (1950). \emph{Theory of Mental Tests}. Wiley.
#'
#' Novick, M. R. (1966). The axioms and principal results of classical test
#'   theory. \emph{Journal of Mathematical Psychology}, 3(1), 1--18.
#'
#' Lord, F. M., & Novick, M. R. (1968). \emph{Statistical Theories of Mental
#'   Test Scores}. Addison-Wesley.
#'
#' @examples
#' # Single scale
#' trueScorePartition(reliability = 0.82, var.X = 12.4)
#'
#' # With confidence limits for the reliability
#' trueScorePartition(
#'   reliability = 0.82,
#'   var.X       = 12.4,
#'   lwr.ci      = 0.74,
#'   upr.ci      = 0.88
#' )
#'
#' # Several scales at once
#' trueScorePartition(
#'   reliability = c(0.82, 0.75, 0.91),
#'   var.X       = c(12.4, 15.0, 9.7),
#'   scale.names = c("Complaints", "Privileges", "Learning")
#' )
#'
#' # One scale under several hypothetical reliabilities
#' trueScorePartition(
#'   reliability = c(0.70, 0.80, 0.90),
#'   var.X       = 12.4,
#'   scale.names = c("rel = 0.70", "rel = 0.80", "rel = 0.90")
#' )
#'
#' @export
trueScorePartition <- function(reliability,
                               var.X,
                               lwr.ci      = NULL,
                               upr.ci      = NULL,
                               scale.names = NULL,
                               conf.level  = 0.95) {

  # ---- Input validation -----------------------------------------------------

  if (missing(reliability)) stop("`reliability` is required.", call. = FALSE)
  if (missing(var.X))       stop("`var.X` is required.", call. = FALSE)

  if (!is.numeric(reliability) || length(reliability) < 1L)
    stop("`reliability` must be a numeric vector of length >= 1.", call. = FALSE)
  if (anyNA(reliability))
    stop("`reliability` must not contain NA.", call. = FALSE)
  if (any(reliability < 0 | reliability > 1))
    stop("`reliability` must lie in [0, 1].", call. = FALSE)

  if (!is.numeric(var.X) || length(var.X) < 1L)
    stop("`var.X` must be a numeric vector of length >= 1.", call. = FALSE)
  if (anyNA(var.X))
    stop("`var.X` must not contain NA.", call. = FALSE)
  if (any(var.X <= 0))
    stop("`var.X` must be strictly positive.", call. = FALSE)

  n <- length(reliability)

  # Recycle var.X if scalar
  if (length(var.X) == 1L) {
    var.X <- rep(var.X, n)
  } else if (length(var.X) != n) {
    stop("`var.X` must have length 1 or length(reliability).", call. = FALSE)
  }

  # Confidence limits: both or neither
  has.ci <- !is.null(lwr.ci) || !is.null(upr.ci)
  if (has.ci) {
    if (is.null(lwr.ci) || is.null(upr.ci))
      stop("Both `lwr.ci` and `upr.ci` must be supplied, or neither.",
           call. = FALSE)
    if (!is.numeric(lwr.ci) || !is.numeric(upr.ci))
      stop("`lwr.ci` and `upr.ci` must be numeric.", call. = FALSE)
    if (length(lwr.ci) == 1L && n > 1L) lwr.ci <- rep(lwr.ci, n)
    if (length(upr.ci) == 1L && n > 1L) upr.ci <- rep(upr.ci, n)
    if (length(lwr.ci) != n || length(upr.ci) != n)
      stop("`lwr.ci` and `upr.ci` must have length 1 or length(reliability).",
           call. = FALSE)
    if (anyNA(lwr.ci) || anyNA(upr.ci))
      stop("`lwr.ci` and `upr.ci` must not contain NA.", call. = FALSE)
    if (any(lwr.ci < 0 | lwr.ci > 1) || any(upr.ci < 0 | upr.ci > 1))
      stop("`lwr.ci` and `upr.ci` must lie in [0, 1].", call. = FALSE)
    if (any(lwr.ci >= upr.ci))
      stop("Each `lwr.ci` must be strictly less than `upr.ci`.", call. = FALSE)
  }

  if (!is.numeric(conf.level) || length(conf.level) != 1L ||
      conf.level <= 0 || conf.level >= 1)
    stop("`conf.level` must be a single number in (0, 1).", call. = FALSE)

  # ---- Scale labels ---------------------------------------------------------

  if (is.null(scale.names)) {
    if (!is.null(names(reliability))) {
      scale.names <- names(reliability)
    } else {
      scale.names <- paste0("scale_", seq_len(n))
    }
  } else {
    if (!is.character(scale.names) || length(scale.names) != n)
      stop("`scale.names` must be a character vector of length(reliability).",
           call. = FALSE)
  }

  # ---- Partition ------------------------------------------------------------

  var.T <- reliability * var.X
  var.E <- (1 - reliability) * var.X
  sd.X  <- sqrt(var.X)
  sem   <- sd.X * sqrt(1 - reliability)

  # ---- Assemble as rows (one column per scale) ------------------------------

  row.names <- c("reliability", "var.X", "var.T", "var.E", "sem")
  values    <- list(reliability, var.X, var.T, var.E, sem)

  if (has.ci) {
    # Prefix built from conf.level, e.g. 0.95 -> "95", 0.90 -> "90"
    prefix <- formatC(100 * conf.level, format = "fg", digits = 4)
    prefix <- sub("\\.?0+$", "", prefix)   # drop trailing zeros
    prefix <- gsub("\\.", "", prefix)      # drop decimal point

    row.names <- c(row.names,
                   paste0(prefix, ".var.T.lwr"),
                   paste0(prefix, ".var.T.upr"),
                   paste0(prefix, ".var.E.lwr"),
                   paste0(prefix, ".var.E.upr"))
    values <- c(values,
                list(lwr.ci * var.X,
                     upr.ci * var.X,
                     (1 - upr.ci) * var.X,
                     (1 - lwr.ci) * var.X))
  }

  out <- as.data.frame(do.call(rbind, values))
  names(out)    <- scale.names
  rownames(out) <- row.names

  # ---- Output ---------------------------------------------------------------

  out
}
