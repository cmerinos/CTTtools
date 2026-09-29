#' Compute PDTSctt with Descriptive Statistics and Pairwise Difference Matrix
#'
#' Calculates the Probability of Distinct Test Scores (PDTS) under Classical
#' Test Theory (CTT), along with confidence intervals, sample descriptives,
#' an optional kernel density plot of pairwise differences, and the full
#' matrix of pairwise signed differences.
#'
#' @param x Numeric vector of test scores.
#' @param reliability Internal consistency (e.g., Cronbach's alpha) as a
#'   proportion between 0 and 1.
#' @param alpha Significance level for the two-sided test (default 0.05).
#' @param conf_level Confidence level for the PDTS interval (default 0.95).
#' @param use_t_dist Logical; if TRUE uses the t-distribution with n-1 df;
#'   if FALSE (default) uses the normal quantile (1.96 for alpha = 0.05),
#'   matching the original SPSS macro and Müller (2006). The t-distribution
#'   option is an extension for very small samples (n < 30) and is not part
#'   of the original formulation.
#' @param na.rm Logical; remove missing values? (default TRUE)
#' @param method_ci Method for the confidence interval:
#'   \itemize{
#'     \item \code{"empirical"} (default): uses standard errors from Müller's
#'       (2006) simulations (SE = 0.005 for n >= 50; 0.010 for 25 <= n < 50;
#'       0.020 for n < 25). Recommended, as it accounts for the
#'       non-independence of pairwise comparisons.
#'     \item \code{"wilson"}: Wilson score interval (assumes independent pairs).
#'     \item \code{"wald"}: Wald interval (assumes independent pairs).
#'   }
#' @param descriptives Logical; if TRUE (default), includes a \code{$Descriptives}
#'   data frame with n, mean, SD, CV, skewness, kurtosis, and Malgady's SSI.
#' @param plot.pairdif Logical; if TRUE, plots a kernel density of the absolute
#'   pairwise differences with a vertical line at the critical difference.
#' @param plot_file Optional file path (with \code{.pdf} or \code{.png} extension)
#'   to save the plot. The plot is also shown on screen.
#' @param plot_width,plot_height Plot dimensions in inches for saving
#'   (default 7 x 5).
#' @param bw_adjust Numeric multiplier for the bandwidth of the density curve.
#'   Values > 1 produce a smoother curve (default 1).
#' @param return_diffs Logical; if TRUE, includes the full \code{n x n} matrix
#'   of signed pairwise differences in z-units (\code{z_i - z_j}) in the output.
#'
#' @return A list with the following elements (all are data frames except
#'   \code{PairwiseDiff}):
#' \describe{
#'   \item{PDTS}{One-row data frame: \code{estimate}, \code{lwr.ci}, \code{upr.ci},
#'     \code{crit.Zdiff}, \code{crit.rawDiff}.}
#'   \item{Ancillary}{One-row data frame: \code{Total.pairs},
#'     \code{Significant.pairs}, \code{n}.}
#'   \item{Descriptives}{One-row data frame: \code{n}, \code{mean}, \code{sd},
#'     \code{cv}, \code{skew}, \code{kurtosis}, \code{ssi} (only if
#'     \code{descriptives = TRUE}).}
#'   \item{PairwiseDiff}{\code{n x n} matrix of signed differences in z-units
#'     (only if \code{return_diffs = TRUE}).}
#'     }
#'
#' @section Interpreting PDTS (Müller, 2006):
#' Suggested interpretation categories:
#'
#' * 90% or higher: Excellent.
#' * 75% to less than 90%: Very good.
#' * 60% to less than 75%: Good.
#' * 45% to less than 60%: Moderate.
#' * 30% to less than 45%: Poor.
#' * Less
#'
#' @section Confidence intervals:
#' The \code{"empirical"} method uses standard errors derived from Müller's
#' (2006) simulation study. These account for the non-independence of pairwise
#' comparisons and are the recommended choice. The \code{"wilson"} and
#' \code{"wald"} methods assume independent pairs and typically produce
#' intervals that are too narrow; they are provided for reference.
#'
#' @examples
#' \donttest{
#' set.seed(123)
#' scores <- rnorm(100, mean = 50, sd = 10)
#'
#' # Basic usage
#' res <- PDTSctt(scores, reliability = 0.85)
#' res$PDTS
#' res$Ancillary
#' res$Descriptives
#'
#' # With density plot and full pairwise matrix
#' res2 <- PDTSctt(scores, reliability = 0.85,
#'                 plot.pairdif = TRUE,
#'                 return_diffs = TRUE)
#' dim(res2$PairwiseDiff)
#'
#' # Save plot to PDF
#' res3 <- PDTSctt(scores, reliability = 0.85,
#'                 plot.pairdif = TRUE,
#'                 plot_file = tempfile(fileext = ".pdf"))
#' }
#'
#' @references
#' Müller, J. M. (2006). The probability of obtaining two statistically different
#' test scores as a test index. \emph{Educational and Psychological Measurement},
#' 66(4), 601-611.
#'
#' Malgady, R. G. (1981). Standardized skewness index: A measure of distribution
#' shape. \emph{Educational and Psychological Measurement}, 41(4), 1013-1016.
#'
#' @export
PDTSctt <- function(x,
                    reliability,
                    alpha = 0.05,
                    conf_level = 0.95,
                    use_t_dist = FALSE,
                    na.rm = TRUE,
                    method_ci = "empirical",
                    descriptives = TRUE,
                    plot.pairdif = FALSE,
                    plot_file = NULL,
                    plot_width = 7,
                    plot_height = 5,
                    bw_adjust = 1,
                    return_diffs = FALSE) {

  # ---- Internal helpers ----
  .skew <- function(v) {
    n <- length(v)
    m <- mean(v)
    s <- stats::sd(v)
    if (s == 0 || n < 3) return(NA_real_)
    sum((v - m)^3) / (n * s^3)
  }

  .kurt <- function(v) {
    n <- length(v)
    m <- mean(v)
    s <- stats::sd(v)
    if (s == 0 || n < 3) return(NA_real_)
    sum((v - m)^4) / (n * s^4) - 3
  }

  .ssi <- function(v) {
    if (length(v) < 3) return(NA_real_)
    sk <- .skew(v)
    s <- stats::sd(v)
    if (is.na(sk) || s == 0) return(NA_real_)
    sk / (2 * s^2)
  }

  # ---- Data cleaning ----
  if (na.rm) x <- x[!is.na(x)]
  if (anyNA(x)) {
    stop("Missing values present. Set na.rm = TRUE to remove them.",
         call. = FALSE)
  }
  n <- length(x)
  if (n < 2) {
    stop("At least 2 observations are required.", call. = FALSE)
  }

  # ---- Reliability validation ----
  if (length(reliability) != 1 || is.na(reliability) ||
      reliability < 0 || reliability > 1) {
    stop("Reliability must be a single number between 0 and 1.",
         call. = FALSE)
  }

  # ---- Standardization ----
  z_scores <- as.numeric(scale(x))
  sd_x <- stats::sd(x)

  # ---- Critical difference (LSD) ----
  z_crit <- if (use_t_dist) {
    stats::qt(1 - alpha / 2, df = n - 1)
  } else {
    stats::qnorm(1 - alpha / 2)
  }
  crit_Zdiff <- z_crit * sqrt(2 * (1 - reliability))
  crit_rawDiff <- crit_Zdiff * sd_x

  # ---- Full signed pairwise difference matrix ----
  diff_matrix <- outer(z_scores, z_scores, FUN = "-")
  # For counting, use upper triangle (i < j) to avoid double counting
  abs_diffs <- abs(diff_matrix[upper.tri(diff_matrix)])
  total_pairs <- n * (n - 1) / 2
  significant_pairs <- sum(abs_diffs > crit_Zdiff)

  # ---- PDTS ----
  p <- significant_pairs / total_pairs
  pdts <- p * 100

  # ---- Confidence interval ----
  z_conf <- stats::qnorm(1 - (1 - conf_level) / 2)

  if (method_ci == "wilson") {
    denom <- 1 + z_conf^2 / total_pairs
    centre <- (p + z_conf^2 / (2 * total_pairs)) / denom
    hw <- z_conf * sqrt((p * (1 - p) + z_conf^2 / (4 * total_pairs)) /
                          total_pairs) / denom
    ci_lower <- max(0, centre - hw)
    ci_upper <- min(1, centre + hw)
  } else if (method_ci == "wald") {
    se <- sqrt(p * (1 - p) / total_pairs)
    ci_lower <- max(0, p - z_conf * se)
    ci_upper <- min(1, p + z_conf * se)
  } else if (method_ci == "empirical") {
    se <- if (n >= 50) 0.005 else if (n >= 25) 0.010 else 0.020
    ci_lower <- max(0, p - z_conf * se)
    ci_upper <- min(1, p + z_conf * se)
  } else {
    stop("method_ci must be 'wilson', 'wald', or 'empirical'.",
         call. = FALSE)
  }

  # ---- Assemble $PDTS ----
  PDTS_df <- data.frame(
    estimate     = pdts,
    lwr.ci       = ci_lower * 100,
    upr.ci       = ci_upper * 100,
    crit.Zdiff   = crit_Zdiff,
    crit.rawDiff = crit_rawDiff,
    row.names    = NULL
  )

  # ---- Assemble $Ancillary ----
  Ancillary_df <- data.frame(
    Total.pairs       = total_pairs,
    Significant.pairs = significant_pairs,
    n                 = n,
    row.names         = NULL
  )

  # ---- Assemble $Descriptives ----
  Descriptives_df <- NULL
  if (descriptives) {
    Descriptives_df <- data.frame(
      n        = n,
      mean     = mean(x),
      sd       = sd_x,
      cv       = (sd_x / mean(x)) * 100,
      skew     = .skew(x),
      kurtosis = .kurt(x),
      ssi      = .ssi(x),
      row.names = NULL
    )
  }

  # ---- Optional density plot ----
  if (plot.pairdif) {

    # Draw the plot on the active device
    graphics::hist(abs_diffs, prob = TRUE, col = "lightblue",
                   main = sprintf(
                     "Distribution of absolute pairwise differences (n = %d)",
                     n),
                   xlab = "Absolute difference in z-units",
                   ylab = "Density")
    graphics::lines(stats::density(abs_diffs, adjust = bw_adjust),
                    col = "blue", lwd = 2)
    graphics::abline(v = crit_Zdiff, col = "red", lty = 2, lwd = 2)

    percent_exceed <- significant_pairs / total_pairs * 100
    graphics::legend(
      "topright",
      legend = c("Kernel density",
                 "Critical difference (LSD)",
                 sprintf("PDTS = %.2f%%", pdts),
                 sprintf("%.1f%% of pairs exceed LSD", percent_exceed)),
      col = c("blue", "red", NA, NA),
      lty = c(1, 2, NA, NA),
      lwd = c(2, 2, NA, NA),
      bty = "n",
      cex = 0.9
    )

    # Save to file if requested (plot remains visible on screen)
    if (!is.null(plot_file)) {
      ext <- tolower(tools::file_ext(plot_file))
      if (ext == "pdf") {
        grDevices::dev.copy(grDevices::pdf, plot_file,
                            width = plot_width, height = plot_height)
      } else if (ext == "png") {
        grDevices::dev.copy(grDevices::png, plot_file,
                            width = plot_width, height = plot_height,
                            units = "in", res = 300)
      } else {
        stop("plot_file must have extension .pdf or .png", call. = FALSE)
      }
      grDevices::dev.off()
    }
  }

  # ---- Assemble output ----
  out <- list(
    PDTS       = PDTS_df,
    Ancillary  = Ancillary_df
  )

  if (!is.null(Descriptives_df)) {
    out$Descriptives <- Descriptives_df
  }

  if (return_diffs) {
    out$PairwiseDiff <- diff_matrix
  }

  return(out)
}
