#' Horst's Adjustment of Cronbach's Alpha / KR-20 for Dispersion of Item Difficulties
#'
#' @description
#' Computes Horst's (1953) adjustment of Cronbach's alpha (and, for
#' dichotomous items, Kuder-Richardson formula 20) for dispersion of
#' item difficulties, together with three diagnostic indices that
#' quantify how much of alpha's attenuation is attributable to unequal
#' item means:
#' \itemize{
#'   \item \code{DDF}: dispersion of difficulty factor,
#'   \item \code{DDL}: dispersion of difficulty loss,
#'   \item \code{ADR}: alpha deflation ratio.
#' }
#'
#' Horst's coefficient is not intended as a general-purpose replacement
#' for alpha or omega in modern congeneric modeling. Its value is
#' primarily diagnostic: it separates the attenuation of alpha caused
#' by dispersion of item difficulties from the attenuation caused by
#' measurement error.
#'
#' @usage
#' HorstAlpha(x, group = NULL, B = 2000,
#'            conf.level = 0.95,
#'            type = c("perc", "basic", "bca"),
#'            nd = 3)
#'
#' @param x A data frame or matrix of item responses (persons x items).
#'   Items may be dichotomous (0/1) or polytomous (e.g., Likert).
#'   Items must be coded so that higher scores indicate more of the
#'   construct.
#' @param group Optional grouping vector (factor, character, or numeric).
#'   If provided, separate results for each group are computed in
#'   addition to the total sample.
#' @param B Number of bootstrap resamples. Defaults to 2000.
#' @param conf.level Confidence level for the intervals. Defaults to 0.95.
#' @param type Type of bootstrap confidence interval: \code{"perc"},
#'   \code{"basic"}, or \code{"bca"}.
#' @param nd Number of decimal places to round the results.
#'
#' @details
#' \strong{Horst's coefficient.}
#' Let \eqn{\sigma_t^2} be the observed test variance,
#' \eqn{\sum \sigma_j^2} the sum of item variances, and
#' \eqn{\sigma_m^2} the maximum possible test variance given the
#' marginal distributions of the items. Horst's coefficient is
#' \deqn{r_H = \frac{\sigma_t^2 - \sum \sigma_j^2}{\sigma_m^2 - \sum \sigma_j^2}
#'   \cdot \frac{\sigma_m^2}{\sigma_t^2}.}
#' For dichotomous items, \eqn{\sum \sigma_j^2 = \sum p_j q_j} and
#' \eqn{\sigma_m^2 = 2 \sum i\, p_{(i)} - M_t (1 + M_t)}, where the
#' \eqn{p_{(i)}} are the item difficulties sorted in descending order
#' and \eqn{M_t = \sum p_j} is the test mean. This is the special case
#' of the general procedure described below.
#'
#' \strong{Maximum variance by comonotonic coupling.}
#' For each item \eqn{j}, let \eqn{Q_j(u)} be its quantile function.
#' The maximum variance is the variance of
#' \eqn{S(u) = \sum_j Q_j(u)} when \eqn{u \sim \mathrm{Uniform}(0, 1)}.
#' It is computed exactly by partitioning \eqn{(0, 1)} at the
#' cumulative probabilities of all items; on each subinterval
#' \eqn{S(u)} is constant. This reduces to Carroll's formula for
#' dichotomous items.
#'
#' \strong{Diagnostic indices.}
#' \describe{
#'   \item{\code{DDF}}{Dispersion of difficulty factor,
#'     \eqn{\sigma_m^2 / (n \sum \sigma_j^2)}. Equals 1 when all items
#'     have the same distribution; smaller values indicate greater
#'     dispersion of item means.}
#'   \item{\code{DDL}}{Dispersion of difficulty loss, \eqn{1 - DDF}.
#'     Proportion of maximum variance lost because item means are
#'     unequal.}
#'   \item{\code{ADR}}{Alpha deflation ratio,
#'     \eqn{1 - \alpha / r_H}. Approximate proportion by which
#'     Cronbach's alpha underestimates the Horst-adjusted coefficient
#'     because of dispersion of item means. Always non-negative, since
#'     \eqn{r_H \geq \alpha} whenever \eqn{DDF \leq 1}.}
#' }
#'
#' \strong{Interpretation.}
#' Use Horst's coefficient as a diagnostic tool, not as a replacement
#' for modern reliability estimators. When \code{DDF} is close to 1
#' and \code{ADR} is small, dispersion of item means has little effect
#' and alpha is not substantially deflated. When \code{DDF} is low and
#' \code{ADR} is large, heterogeneity of item means is a substantive
#' source of alpha's attenuation, and congeneric reliability
#' coefficients (e.g., omega) should be preferred.
#'
#' \strong{Polytomous items and mixed formats.}
#' The polytomous extension uses item variances in place of \eqn{pq}
#' and computes \eqn{\sigma_m^2} by comonotonic coupling. When items
#' use different response formats (e.g., 3-point vs. 5-point scales),
#' dispersion of item means may reflect scale differences rather than
#' substantive difficulty differences. In such cases, \code{DDF} and
#' \code{ADR} remain valid as measures of the impact of mean
#' dispersion on alpha, but the substantive interpretation of that
#' dispersion should be made with caution. Congeneric coefficients
#' are generally preferable when formats differ.
#'
#' \strong{Missing data.}
#' Item statistics are computed using available cases. For the
#' comonotonic coupling, each item's marginal distribution is
#' estimated from its non-missing values. This is reasonable when
#' missingness is low but may introduce bias with substantial missing
#' data. Listwise deletion prior to calling the function is
#' recommended for high missingness.
#'
#' \strong{Comonotonic coupling.}
#' Comonotonic coupling is a way of aligning the responses of multiple
#' items so that their categories are matched in the same quantile order:
#' individuals who score high on one item also score high on all others,
#' without exception. Formally, if each item \eqn{j} has quantile function
#' \eqn{Q_j(u)}, the comonotonic coupling defines a total score
#' \deqn{S(u) = \sum_j Q_j(u), \quad u \sim \mathrm{Uniform}(0,1).}
#' This construction yields the \strong{maximum possible variance} of the
#' total score when only the marginal distributions of the items are fixed,
#' that is, when no correlation structure is imposed beyond perfect
#' alignment. In the present context, it provides the quantity
#' \eqn{\sigma_m^2}: the variance the test would have if all items were
#' perfectly aligned given their observed difficulties or response
#' distributions. This is the upper bound against which Horst compares the
#' actual test variance. For dichotomous items, comonotonic coupling
#' reduces to Carroll's formula
#' \deqn{\sigma_m^2 = 2\sum i\,p_{(i)} - M_t(1+M_t);}
#' for polytomous or mixed-format items, it is the natural generalization
#' that allows \eqn{\sigma_m^2} to be computed without assuming a common
#' scale or a specific distributional form. Its value here is that it
#' provides a theoretically correct denominator for the diagnostic indices
#' DDF, DDL, and ADR even when items differ in the number of response
#' categories or in response format.
#'
#' @return
#' A data frame (if \code{group = NULL}) or a list of two data frames
#' (if \code{group} is supplied). Columns:
#' \describe{
#'   \item{\code{N}}{Sample size.}
#'   \item{\code{k}}{Number of items.}
#'   \item{\code{coef}}{Horst-adjusted coefficient.}
#'   \item{\code{lwr.ci}, \code{upr.ci}}{Bootstrap confidence interval
#'     for \code{coef}.}
#'   \item{\code{alpha}}{Cronbach's alpha (KR-20 for dichotomous items).}
#'   \item{\code{sigma_m2}}{Maximum possible test variance.}
#'   \item{\code{DDF}, \code{DDF.lwr}, \code{DDF.upr}}{Dispersion of
#'     difficulty factor and its bootstrap CI.}
#'   \item{\code{DDL}}{Dispersion of difficulty loss, \eqn{1 - DDF}.}
#'   \item{\code{ADR}, \code{ADR.lwr}, \code{ADR.upr}}{Alpha deflation
#'     ratio and its bootstrap CI.}
#' }
#'
#' @references
#' Horst, P. (1953). Correcting the Kuder-Richardson reliability for dispersion of
#' item difficulties. Psychological Bulletin, 50(5), 371-374. https://doi.org/10.1037/h0062012
#'
#' Carroll, J. B. (1945). The effect of difficulty and chance success
#' on correlation between items or between tests.
#' \emph{Psychometrika, 10}(1), 1-19.
#'
#' Loevinger, J. (1948). The technique of homogeneous tests.
#' \emph{Psychological Bulletin, 45}(6), 507-529.
#'
#' Cho, E. (2016). Making reliability reliable: A systematic approach
#' to reliability coefficients. \emph{Organizational Research Methods,
#' 19}(4), 651-682.
#'
#' Merino, C., & Charter, R. (2010). Modificacion Horst al Coeficiente KR - 20
#' por Dispersion de la Dificultad de los items. Interamerican Journal of
#' Psychology, 44, 274-278.
#'
#' @seealso \code{\link{CronbachAlpha}}
#'
#' @examples
#' \donttest{
#' set.seed(123)
#'
#' # Dichotomous items with dispersed difficulties
#' p <- c(.80, .70, .60, .50, .40, .30, .20)
#' dat <- sapply(p, function(pi) rbinom(300, 1, pi))
#' HorstAlpha(dat, B = 500)
#'
#' # Polytomous items (5-point Likert)
#' dat2 <- matrix(sample(1:5, 300 * 6, replace = TRUE), ncol = 6)
#' HorstAlpha(dat2, B = 500)
#'
#' # With groups
#' grp <- rep(c("A", "B"), each = 150)
#' HorstAlpha(dat2, group = grp, B = 500)
#' }
#'
#' @export
HorstAlpha <- function(x,
                       group = NULL,
                       B = 2000,
                       conf.level = 0.95,
                       type = c("perc", "basic", "bca"),
                       nd = 3) {

  type <- match.arg(type)
  x <- as.data.frame(x)

  # ---- Basic checks ----------------------------------------------------------
  if (ncol(x) < 2L) {
    stop("At least two items (columns) are required to compute Horst's coefficient.")
  }
  if (!is.null(group) && length(group) != nrow(x)) {
    stop("'group' must have the same length as the number of rows in 'x'.")
  }

  # ---- Internal: maximum variance via comonotonic coupling -------------------
  sigma_m2_comonotonic <- function(data) {
    n <- ncol(data)
    item_info <- vector("list", n)
    breaks <- numeric(0)

    for (j in seq_len(n)) {
      col <- data[[j]]
      col <- col[!is.na(col)]
      if (length(col) == 0L) return(NA_real_)
      vals <- sort(unique(col))
      props <- vapply(vals, function(v) mean(col == v), numeric(1))
      cumprops <- cumsum(props)
      item_info[[j]] <- list(vals = vals, cumprops = cumprops)
      if (length(cumprops) > 1L) {
        breaks <- c(breaks, cumprops[-length(cumprops)])
      }
    }

    breaks <- sort(unique(breaks))
    breaks <- c(0, breaks, 1)
    m <- length(breaks) - 1L

    S <- numeric(m)
    w <- numeric(m)

    for (i in seq_len(m)) {
      u_mid <- (breaks[i] + breaks[i + 1L]) / 2
      s <- 0
      for (j in seq_len(n)) {
        info <- item_info[[j]]
        idx <- which(info$cumprops >= u_mid)[1L]
        s <- s + info$vals[idx]
      }
      S[i] <- s
      w[i] <- breaks[i + 1L] - breaks[i]
    }

    mu <- sum(w * S)
    E2 <- sum(w * S^2)
    E2 - mu^2
  }

  # ---- Internal: Horst coefficient + diagnostics -----------------------------
  Horst_coef <- function(data) {
    data <- as.data.frame(data)
    n <- ncol(data)

    item_vars <- vapply(data, stats::var, numeric(1), na.rm = TRUE)
    sum_item_vars <- sum(item_vars)

    total <- rowSums(data, na.rm = TRUE)
    sigma_t2 <- stats::var(total, na.rm = TRUE)

    sigma_m2 <- sigma_m2_comonotonic(data)

    if (is.na(sigma_m2) ||
        sum_item_vars <= 0 ||
        sigma_t2 <= 0 ||
        (sigma_m2 - sum_item_vars) <= 0) {
      return(c(coef = NA_real_, alpha = NA_real_, sigma_m2 = sigma_m2,
               DDF = NA_real_, DDL = NA_real_, ADR = NA_real_))
    }

    coef  <- ((sigma_t2 - sum_item_vars) / (sigma_m2 - sum_item_vars)) *
      (sigma_m2 / sigma_t2)
    alpha <- (n / (n - 1)) * (1 - sum_item_vars / sigma_t2)
    DDF   <- sigma_m2 / (n * sum_item_vars)
    DDL   <- 1 - DDF
    ADR   <- if (is.finite(coef) && coef != 0) 1 - alpha / coef else NA_real_

    c(coef = coef, alpha = alpha, sigma_m2 = sigma_m2,
      DDF = DDF, DDL = DDL, ADR = ADR)
  }

  # ---- Internal: bootstrap for one group -------------------------------------
  boot_one_group <- function(data) {
    stat_fun <- function(d, idx) Horst_coef(d[idx, , drop = FALSE])

    bt <- boot::boot(data = data, statistic = stat_fun, R = B)
    theta <- bt$t0

    get_ci <- function(index) {
      ci <- tryCatch(
        boot::boot.ci(bt, conf = conf.level, type = type, index = index),
        error = function(e) NULL
      )
      if (is.null(ci)) return(c(NA_real_, NA_real_))
      if (type == "perc")  return(c(ci$percent[4L], ci$percent[5L]))
      if (type == "basic") return(c(ci$basic[4L],   ci$basic[5L]))
      c(ci$bca[4L], ci$bca[5L])
    }

    ci_coef <- get_ci(1L)  # coef
    ci_DDF  <- get_ci(4L)  # DDF
    ci_ADR  <- get_ci(6L)  # ADR

    data.frame(
      N        = nrow(data),
      k        = ncol(data),
      coef     = theta[["coef"]],
      lwr.ci   = ci_coef[1L],
      upr.ci   = ci_coef[2L],
      alpha    = theta[["alpha"]],
      sigma_m2 = theta[["sigma_m2"]],
      DDF      = theta[["DDF"]],
      DDF.lwr  = ci_DDF[1L],
      DDF.upr  = ci_DDF[2L],
      DDL      = theta[["DDL"]],
      ADR      = theta[["ADR"]],
      ADR.lwr  = ci_ADR[1L],
      ADR.upr  = ci_ADR[2L],
      row.names = NULL
    )
  }

  round_cols <- c("coef", "lwr.ci", "upr.ci", "alpha", "sigma_m2",
                  "DDF", "DDF.lwr", "DDF.upr", "DDL",
                  "ADR", "ADR.lwr", "ADR.upr")

  # ---- No grouping -----------------------------------------------------------
  if (is.null(group)) {
    out <- boot_one_group(x)
    out[round_cols] <- lapply(out[round_cols], round, digits = nd)
    return(out)
  }

  # ---- With grouping ---------------------------------------------------------
  group <- factor(group)
  levs  <- levels(group)

  Total <- boot_one_group(x)
  Total[round_cols] <- lapply(Total[round_cols], round, digits = nd)

  by.group <- data.frame(
    group    = levs,
    N        = NA_real_,
    k        = NA_real_,
    coef     = NA_real_,
    lwr.ci   = NA_real_,
    upr.ci   = NA_real_,
    alpha    = NA_real_,
    sigma_m2 = NA_real_,
    DDF      = NA_real_,
    DDF.lwr  = NA_real_,
    DDF.upr  = NA_real_,
    DDL      = NA_real_,
    ADR      = NA_real_,
    ADR.lwr  = NA_real_,
    ADR.upr  = NA_real_,
    row.names = NULL
  )

  for (i in seq_along(levs)) {
    idx  <- which(group == levs[i])
    temp <- boot_one_group(x[idx, , drop = FALSE])
    temp[round_cols] <- lapply(temp[round_cols], round, digits = nd)

    by.group$N[i]        <- temp$N
    by.group$k[i]        <- temp$k
    by.group$coef[i]     <- temp$coef
    by.group$lwr.ci[i]   <- temp$lwr.ci
    by.group$upr.ci[i]   <- temp$upr.ci
    by.group$alpha[i]    <- temp$alpha
    by.group$sigma_m2[i] <- temp$sigma_m2
    by.group$DDF[i]      <- temp$DDF
    by.group$DDF.lwr[i]  <- temp$DDF.lwr
    by.group$DDF.upr[i]  <- temp$DDF.upr
    by.group$DDL[i]      <- temp$DDL
    by.group$ADR[i]      <- temp$ADR
    by.group$ADR.lwr[i]  <- temp$ADR.lwr
    by.group$ADR.upr[i]  <- temp$ADR.upr
  }

  list(Total = Total, by.group = by.group)
}
