#' Reliability expressed in score units: confidence-interval width
#'
#' Computes the confidence-interval (CI) width implied by a reliability coefficient
#' and (optionally) visualizes how CI width shrinks across a range of reliabilities.
#' It also reports the standard error of measurement (SEM) in score units.
#'
#' The CI width is computed analytically as:
#' \deqn{\mathrm{width}(r_{xx}) = 2 z_{\alpha/2} \, SD \sqrt{r_{xx}(1-r_{xx})}.}
#'
#' In addition, when \code{plot = TRUE} and \code{plot.type = "bars"}, the function
#' draws vertical CI bars (lower-upper bounds) for a fixed observed score \code{X}
#' across a reliability continuum \code{[r.min, r.max]}. This graph is useful to
#' express reliability directly in the scale's score units, highlighting how
#' uncertainty around the true score decreases as reliability increases.
#'
#' @param rxx Numeric vector. Reliability coefficient(s) in \eqn{[0, 1]}.
#' @param sd Numeric scalar (> 0). Observed-score standard deviation in the
#'   scale metric (e.g., 15 for IQ-type scores).
#' @param conf.level Numeric scalar in \eqn{(0, 1)}. Confidence level (default = 0.95).
#'
#' @param plot Logical. If \code{TRUE}, produces a plot (see \code{plot.type}).
#' @param plot.type Character. Type of plot:
#'   \itemize{
#'     \item \code{"width"}: a smooth curve of CI width versus reliability over
#'       \code{[r.min, r.max]}, with supplied \code{rxx} values shown as points.
#'     \item \code{"bars"}: vertical CI bars (lower-upper bounds) across
#'       \code{[r.min, r.max]} for a fixed observed score \code{X}.
#'   }
#' @param r.min Numeric scalar in \eqn{(0, 1)}. Minimum reliability to plot
#'   (used only when \code{plot = TRUE}).
#' @param r.max Numeric scalar in \eqn{(0, 1)}. Maximum reliability to plot
#'   (used only when \code{plot = TRUE}).
#' @param grid Integer (>= 2). Number of reliability values used to draw the
#'   reliability continuum (graph resolution only; does not affect the analytic
#'   CI width at a given \code{rxx}).
#'
#' @param X Numeric scalar. Observed score used only when \code{plot.type = "bars"}.
#' @param mu_x Numeric scalar. Mean of the observed-score distribution, used only
#'   when \code{plot.type = "bars"}. The bar-plot uses an ETS-style true-score CI
#'   center that regresses the observed score toward \code{mu_x} as reliability decreases.
#'
#' @param show.width Logical. If \code{TRUE} and \code{plot.type = "bars"}, prints
#'   the CI width above each vertical bar.
#' @param nd Integer. Number of digits for displayed widths in the bar plot.
#' @param add.midpoint Logical. If \code{TRUE} and \code{plot.type = "bars"}, adds a
#'   midpoint marker for the CI center at each reliability value.
#'
#' @details
#' The CI width is computed from the standard error of measurement (SEM) expressed
#' in score units. Because the formula is analytic, \code{grid} affects only the
#' smoothness/step size of plotted curves or CI bars, not the CI width for a given
#' reliability.
#'
#' The bar plot (\code{plot.type = "bars"}) displays lower and upper bounds for
#' a fixed observed score \code{X} across a reliability continuum. Although the CI
#' width depends on \code{sd}, \code{conf.level}, and \code{rxx} (not on \code{X}),
#' the bounds themselves depend on \code{X} and \code{mu_x} via the CI center.
#'
#' @return
#' A data frame with three columns:
#' \itemize{
#'   \item \code{rxx}: the supplied reliability value(s).
#'   \item \code{width}: the corresponding CI width(s) in score units.
#'   \item \code{sem}: the corresponding standard error of measurement in score units.
#' }
#'
#' If \code{plot = TRUE} and \code{plot.type = "bars"}, the function returns
#' invisibly a data frame with the plotted continuum:
#' \code{rxx}, \code{center}, \code{lwr}, \code{upr}, and \code{width}.
#'
#' @references
#' Schneider, L. (2014). Reliability is for squares. Confidence interval widths tell it to you straight.
#' AssessingPsyche (blog post). https://assessingpsyche.wordpress.com/2014/01/16/reliability-is-for-squares/
#'
#' @examples
#' # Example 1: CI width for a single reliability value
#' reliabwidth(rxx = 0.80, sd = 15, conf.level = 0.95)
#'
#' # Example 2: Several reliabilities at once
#' reliabwidth(rxx = c(0.60, 0.70, 0.80, 0.90), sd = 10)
#'
#' # Example 3: Plot width vs reliability (smooth curve)
#' reliabwidth(rxx = 0.72, sd = 10,
#'             plot = TRUE, plot.type = "width",
#'             r.min = 0.60, r.max = 0.95, grid = 200)
#'
#' # Example 4: Plot CI bars (bounds) for a fixed observed score
#' reliabwidth(rxx = 0.72, sd = 10,
#'             plot = TRUE, plot.type = "bars",
#'             X = 40, mu_x = 50,
#'             r.min = 0.60, r.max = 0.80, grid = 12,
#'             show.width = TRUE)
#'
#' @export
reliabwidth <- function(rxx,
                        sd,
                        conf.level = 0.95,
                        plot = FALSE,
                        r.min = 0.20,
                        r.max = 0.99,
                        grid = 200,
                        plot.type = c("width", "bars"),
                        # only needed for plot.type = "bars"
                        X = NULL,
                        mu_x = NULL,
                        show.width = TRUE,
                        nd = 2,
                        add.midpoint = TRUE) {

  # ---- validations ----
  if (!is.numeric(rxx) || anyNA(rxx)) stop("'rxx' must be numeric and non-missing.")
  if (any(rxx < 0 | rxx > 1)) stop("'rxx' must be between 0 and 1.")
  if (!is.numeric(sd) || length(sd) != 1 || is.na(sd) || sd <= 0) {
    stop("'sd' must be a single positive number.")
  }
  if (!is.numeric(conf.level) || length(conf.level) != 1 || is.na(conf.level) ||
      conf.level <= 0 || conf.level >= 1) {
    stop("'conf.level' must be a single number in (0, 1).")
  }

  z <- stats::qnorm(1 - (1 - conf.level) / 2)

  # core output for supplied rxx (adding SEM)
  sem <- sd * sqrt(1 - rxx)
  width <- 2 * z * sem
  out <- data.frame(rxx = rxx, width = width, sem = sem)
  rownames(out) <- NULL

  # ---- optional plot ----
  if (isTRUE(plot)) {

    plot.type <- match.arg(plot.type)

    if (!is.numeric(r.min) || !is.numeric(r.max) || length(r.min) != 1 || length(r.max) != 1 ||
        is.na(r.min) || is.na(r.max) || r.min <= 0 || r.max >= 1 || r.min >= r.max) {
      stop("'r.min' and 'r.max' must satisfy: 0 < r.min < r.max < 1.")
    }
    if (!is.numeric(grid) || length(grid) != 1 || is.na(grid) || grid < 2) {
      stop("'grid' must be a single number >= 2.")
    }

    rseq <- seq(r.min, r.max, length.out = grid)

    if (plot.type == "width") {

      wseq <- 2 * z * sd * sqrt(rseq - rseq^2)

      graphics::plot(rseq, wseq,
                     type = "l",
                     xlab = "Reliability (rxx)",
                     ylab = "CI width (upr - lwr)",
                     main = sprintf("CI width vs reliability (conf.level = %.2f)", conf.level)
      )
      graphics::points(rxx, width, pch = 16)

      # return primary output
      return(out)

    } else { # plot.type == "bars"

      # need X and mu_x to locate bounds on score metric
      if (is.null(X) || !is.numeric(X) || length(X) != 1 || is.na(X)) {
        stop("For plot.type = 'bars', provide a single numeric 'X'.")
      }
      if (is.null(mu_x) || !is.numeric(mu_x) || length(mu_x) != 1 || is.na(mu_x)) {
        stop("For plot.type = 'bars', provide a single numeric 'mu_x'.")
      }

      center <- sd * (rseq * (X - mu_x) / sd) + mu_x
      margin <- z * sd * sqrt(rseq - rseq^2)

      lwr <- center - margin
      upr <- center + margin
      wseq <- upr - lwr

      # y-range padding
      yr <- range(c(lwr, upr))
      pad <- 0.06 * diff(yr)
      ylim <- c(yr[1] - pad, yr[2] + pad)

      graphics::plot(rseq, center,
                     type = "n",
                     xlab = "Reliability (rxx)",
                     ylab = "Score",
                     ylim = ylim,
                     main = sprintf("True-score CI vs reliability (X = %.2f, conf.level = %.2f)", X, conf.level)
      )

      # CI bars
      graphics::segments(x0 = rseq, y0 = lwr, x1 = rseq, y1 = upr, lwd = 2)

      # midpoint marker
      if (isTRUE(add.midpoint)) graphics::points(rseq, center, pch = 16)

      # reference lines
      graphics::abline(h = X, lty = 3)
      graphics::abline(h = mu_x, lty = 2)

      # annotate width for each bar
      if (isTRUE(show.width)) {
        labs <- format(round(wseq, nd), nsmall = nd)
        graphics::text(rseq, upr, labels = labs, pos = 3, cex = 0.8)
      }

      # return the grid table invisibly (useful for users)
      invisible(data.frame(rxx = rseq, center = center, lwr = lwr, upr = upr, width = wseq))
    }
  }

  return(out)
}
