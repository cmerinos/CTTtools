#' Angoff-Feldt Reliability for Two Parts
#'
#' @details
#' Let \eqn{X_1} and \eqn{X_2} denote two congeneric parts (e.g., two test halves,
#' two parcels, or two items) with sample variances \eqn{S_1^2} and \eqn{S_2^2},
#' and sample covariance \eqn{S_{12}}. The observed total score is
#' \eqn{X = X_1 + X_2}, with variance
#' \deqn{
#'   S_X^2 = S_1^2 + S_2^2 + 2 S_{12}.
#' }
#'
#' Under a congeneric measurement model, Angoff (1953) and Feldt (1975)
#' showed that the reliability of the composite score \eqn{X} can be estimated
#' without assuming equal variances of the two parts. Feldt and Charter (2003)
#' expressed the resulting coefficient as
#' \deqn{
#'   \rho_{\mathrm{AF}} =
#'   \frac{4 S_{12}}{
#'     S_X^2 - \dfrac{(S_1^2 - S_2^2)^2}{S_X^2}
#'   }.
#' }
#'
#' This coefficient reduces to the classical Spearman-Brown split-half
#' reliability when \eqn{S_1^2 = S_2^2}, but remains valid when the two parts
#' have unequal variances or unequal effective lengths. As such,
#' \eqn{\rho_{\mathrm{AF}}} provides an appropriate reliability estimate for
#' tests, parcels, or item pairs that satisfy congeneric but not tau-equivalent
#' assumptions.
#'
#' In the present implementation, \eqn{S_1^2}, \eqn{S_2^2}, and \eqn{S_{12}} are
#' estimated using sample variances and covariance computed from complete cases.
#' The formula is applied directly to the observed covariance matrix of the two
#' parts.
#'
#' When confidence intervals are requested (\code{ci = TRUE}), the sampling
#' distribution of \eqn{\rho_{\mathrm{AF}}} is approximated via nonparametric
#' bootstrap resampling of persons. Bias, standard error, and confidence
#' limits are then obtained from the bootstrap distribution using the selected
#' interval method.
#'
#' Missing values are handled by complete-case analysis (rows with any missing
#' values in \code{data} or \code{group} are removed before estimation).
#'
#' If \code{ci = TRUE}, the function uses nonparametric bootstrap (via
#' \pkg{boot}) to estimate the sampling distribution of the coefficient and
#' to construct confidence intervals using one of three methods:
#' \itemize{
#'   \item \code{"perc"}: percentile bootstrap interval.
#'   \item \code{"bca"}: bias-corrected and accelerated (BCa) interval.
#'   \item \code{"norm"}: normal-approximation interval based on the bootstrap
#'         mean and standard error.
#' }
#'
#' When a grouping variable is supplied in \code{group}, the function:
#' \enumerate{
#'   \item Computes Angoff-Feldt reliability within each group (using the same
#'         bootstrap settings if \code{ci = TRUE}).
#'   \item Compares all pairs of groups using a simple MOVER-type (Method Of
#'         Variance Estimates Recovery) interval for the difference in
#'         reliability, which combines the separate confidence intervals for
#'         each group-level coefficient into an interval for the difference.
#' }
#'
#' @param data A data frame with exactly two numeric columns, representing the
#'   two parts (items, test halves, or parcels) whose Angoff-Feldt reliability
#'   is to be estimated. Each row corresponds to an observation (person).
#' @param nd Integer. Number of decimal places used to round reported
#'   estimates, bias, standard errors, and confidence limits.
#'   Defaults to \code{3}.
#' @param ci Logical. If \code{TRUE}, nonparametric bootstrap confidence
#'   intervals for the Angoff-Feldt coefficient are computed. Defaults to
#'   \code{FALSE}.
#' @param ci.method Character string specifying the bootstrap interval type.
#'   One of \code{"perc"}, \code{"bca"}, or \code{"norm"} (partial matching
#'   is allowed). Defaults to \code{"bca"}.
#' @param B Integer. Number of bootstrap replications used when
#'   \code{ci = TRUE}. Defaults to \code{1000}.
#' @param conf.level Numeric value between 0 and 1 indicating the confidence
#'   level for the intervals (when \code{ci = TRUE}). Defaults to \code{0.95}.
#' @param group Optional vector (factor, character, or numeric) of length equal
#'   to \code{nrow(data)} indicating group membership. If supplied, the
#'   function returns group-specific coefficients and pairwise comparisons via
#'   MOVER intervals. If \code{NULL} (default), only the total-sample
#'   coefficient is reported.
#'
#' @return
#' An invisible list with the following elements:
#' \describe{
#'   \item{\code{Total}}{
#'     A data frame with one row summarizing the Angoff-Feldt reliability for
#'     the full sample. Columns:
#'     \itemize{
#'       \item \code{N}: Number of complete cases used.
#'       \item \code{coef}: Point estimate of \eqn{\rho_{\mathrm{AF}}}.
#'       \item \code{bias}: Bootstrap bias (mean of bootstrap estimates minus
#'             point estimate). \code{NA} if \code{ci = FALSE}.
#'       \item \code{se}: Bootstrap standard error. \code{NA} if \code{ci = FALSE}.
#'       \item \code{lwr.ci}, \code{upr.ci}: Lower and upper confidence limits
#'             at the requested \code{conf.level}. \code{NA} if
#'             \code{ci = FALSE}.
#'     }
#'   }
#'   \item{\code{by.group}}{
#'     A data frame with one row per group (or \code{NULL} if \code{group} is
#'     not supplied). Columns:
#'     \itemize{
#'       \item \code{group}: Group label.
#'       \item \code{N}: Number of complete cases in the group.
#'       \item \code{coef}, \code{bias}, \code{se}, \code{lwr.ci},
#'             \code{upr.ci}: As described under \code{Total}, but computed
#'             separately for each group.
#'     }
#'   }
#'   \item{\code{Comparisons}}{
#'     A data frame with one row per pair of groups, summarizing MOVER-type
#'     comparisons of Angoff-Feldt reliability (or \code{NULL} if fewer than
#'     two groups or \code{ci = FALSE}). Columns:
#'     \itemize{
#'       \item \code{group1}, \code{group2}: The two groups being compared.
#'       \item \code{diff}: Difference in reliability (\code{group1 - group2}).
#'       \item \code{lwr.ci}, \code{upr.ci}: MOVER confidence interval for the
#'             difference.
#'       \item \code{z}: Wald-type z statistic for \code{diff}.
#'       \item \code{p.value}: Two-sided p-value associated with \code{z}.
#'     }
#'   }
#'   \item{\code{cov.mat}}{
#'     The 2x2 sample covariance matrix of the two parts, computed using
#'     complete cases.
#'   }
#'   \item{\code{call}}{
#'     The matched function call.
#'   }
#' }
#'
#' @section Console output:
#' When called, the function prints a brief summary to the console:
#' \itemize{
#'   \item A table labeled \code{"AngoffFeldtRho (Total)"} with the overall estimate.
#'   \item If \code{group} is supplied, a table labeled \code{"By group:"}
#'         with group-specific results.
#'   \item If \code{ci = TRUE} and at least two groups are present,
#'         a table labeled \code{"Comparisons (MOVER):"} with the pairwise
#'         differences in Angoff-Feldt reliability.
#' }
#'
#' @references
#' Angoff, W. H. (1953). Test reliability and effective test length.
#' \emph{Psychometrika, 18}(1), 1-14.
#'
#' Feldt, L. S. (1975). Estimation of the reliability of a test divided into
#' two parts of unequal length. \emph{Psychometrika, 40}(4), 557-561.
#'
#' Feldt, L. S., & Charter, R. A. (2003). Estimating the reliability of a test
#' split into two parts of equal or unequal length. \emph{Psychological
#' Methods, 8}(1), 102-109. \doi{10.1037/1082-989X.8.1.102}
#'
#' @examples
#' \dontrun{
#' set.seed(123)
#'
#' # Simulate two congeneric parts for N = 500
#' N  <- 500
#' t  <- rnorm(N, mean = 0, sd = 1)     # latent true score
#' e1 <- rnorm(N, mean = 0, sd = 0.7)
#' e2 <- rnorm(N, mean = 0, sd = 0.5)
#'
#' part1 <- t + e1
#' part2 <- 0.8 * t + e2
#'
#' dat <- data.frame(part1 = part1, part2 = part2)
#'
#' # Overall Angoff-Feldt reliability (no CIs)
#' AngoffFeldtRho(dat)
#'
#' # With bootstrap confidence intervals
#' AngoffFeldtRho(dat, ci = TRUE, ci.method = "bca", B = 1000, conf.level = 0.95)
#'
#' # Grouped example
#' group <- sample(c("A", "B"), size = N, replace = TRUE)
#' AngoffFeldtRho(dat, ci = TRUE, group = group)
#' }
#'
#' @export
AngoffFeldtRho <- function(data,
nd         = 3,
ci         = FALSE,
ci.method  = "bca",   # "perc", "bca", "norm"
B          = 1000,
conf.level = 0.95,
group      = NULL) {

  ## --- Basic Validations ---
  if (!is.data.frame(data))
    stop("'data' must be a data.frame.")

  if (ncol(data) != 2L)
    stop("'data' must have exactly two numeric columns (two parts/items).")

  if (!all(vapply(data, is.numeric, logical(1))))
    stop("All columns in 'data' must be numeric.")

  ci.method <- tolower(ci.method)
  ci.method <- match.arg(ci.method, c("perc", "bca", "norm"))

  if (!is.null(group) && length(group) != nrow(data))
    stop("'group' must have the same length as the number of rows in 'data'.")

  # Complete cases (including "group" if applicable)
  full_mat <- if (is.null(group)) data else cbind(data, group = group)
  keep <- stats::complete.cases(full_mat)
  if (any(!keep)) {
    warning(sum(!keep), " cases removed due to missing values (complete-case analysis).")
  }
  data <- data[keep, , drop = FALSE]
  if (!is.null(group)) group <- group[keep]

  if (nrow(data) < 3L)
    stop("Not enough complete cases to estimate the coefficient.")

  if (ci && !requireNamespace("boot", quietly = TRUE))
    stop("Package 'boot' is required for bootstrap CIs. Please install it.")

  ## --- Angoff-Feldt Core Function (two parts) ---
  .af_rho <- function(x, y) {
    x <- as.numeric(x); y <- as.numeric(y)
    if (length(x) != length(y))
      stop("Internal error: x and y must have same length.")

    s1  <- stats::var(x, na.rm = TRUE)
    s2  <- stats::var(y, na.rm = TRUE)
    s12 <- stats::cov(x, y, use = "complete.obs")
    sX2 <- s1 + s2 + 2 * s12  # var(X1 + X2)

    if (is.na(s1) || is.na(s2) || is.na(s12) || sX2 <= 0)
      return(NA_real_)

    denom <- sX2 - ( (s1 - s2)^2 / sX2 )
    if (denom <= .Machine$double.eps) {
      warning("Denominator in Angoff-Feldt formula is ~0; returning NA.")
      return(NA_real_)
    }
    rho <- 4 * s12 / denom
    rho
  }

  ## --- Bootstrap for a group ---
  .af_boot <- function(dat) {
    x <- dat[, 1]
    y <- dat[, 2]
    est <- .af_rho(x, y)

    if (!ci) {
      return(list(
        N       = length(x),
        est     = est,
        bias    = NA_real_,
        se      = NA_real_,
        lwr.ci  = NA_real_,
        upr.ci  = NA_real_
      ))
    }

    boot_fun <- function(z, idx) {
      .af_rho(z[idx, 1], z[idx, 2])
    }

    bobj <- boot::boot(data = cbind(x, y),
                       statistic = boot_fun,
                       R = B)

    est.boot <- bobj$t0
    bias     <- mean(bobj$t, na.rm = TRUE) - est.boot
    se       <- stats::sd(bobj$t, na.rm = TRUE)

    # Extract CI according to the method
    lwr <- upr <- NA_real_
    ci_obj <- try(boot::boot.ci(bobj,
                                conf = conf.level,
                                type = ci.method),
                  silent = TRUE)
    if (!inherits(ci_obj, "try-error")) {
      if (ci.method == "bca" && !is.null(ci_obj$bca)) {
        lwr <- ci_obj$bca[1, 4]
        upr <- ci_obj$bca[1, 5]
      } else if (ci.method == "perc" && !is.null(ci_obj$percent)) {
        lwr <- ci_obj$percent[1, 4]
        upr <- ci_obj$percent[1, 5]
      } else if (ci.method == "norm" && !is.null(ci_obj$normal)) {
        lwr <- ci_obj$normal[1, 2]
        upr <- ci_obj$normal[1, 3]
      }
    }

    list(
      N      = length(x),
      est    = est.boot,
      bias   = bias,
      se     = se,
      lwr.ci = lwr,
      upr.ci = upr
    )
  }

  ## --- MOVE for differences between groups ---
  .mover_diff <- function(theta1, L1, U1,
                          theta2, L2, U2,
                          conf.level) {
    # Donner & Zou-type simple MOVER
    diff <- theta1 - theta2
    if (any(is.na(c(theta1, L1, U1, theta2, L2, U2))))
      return(c(NA_real_, NA_real_, NA_real_))

    lower <- diff - sqrt((theta1 - L1)^2 + (U2 - theta2)^2)
    upper <- diff + sqrt((U1 - theta1)^2 + (theta2 - L2)^2)

    zcrit <- stats::qnorm((1 + conf.level) / 2)
    se_d  <- (upper - lower) / (2 * zcrit)

    z      <- diff / se_d
    pvalue <- 2 * (1 - stats::pnorm(abs(z)))

    c(diff = diff, lwr = lower, upr = upper, z = z, p = pvalue)
  }

  ## --- Total (excluding "group") ---
  total_res <- .af_boot(as.matrix(data))
  Total <- data.frame(
    N        = total_res$N,
    coef = round(total_res$est,  nd),
    bias     = round(total_res$bias, nd),
    se       = round(total_res$se,   nd),
    lwr.ci   = round(total_res$lwr.ci, nd),
    upr.ci   = round(total_res$upr.ci, nd)
  )

  ## --- By group ---
  by.group    <- NULL
  Comparisons <- NULL

  if (!is.null(group)) {
    g <- factor(group)
    lev <- levels(g)

    # Results by group
    bg_list <- lapply(lev, function(L) {
      idx <- which(g == L)
      .af_boot(as.matrix(data[idx, , drop = FALSE]))
    })

    by.group <- data.frame(
      group   = lev,
      N       = vapply(bg_list, `[[`, numeric(1), "N"),
      coef = round(vapply(bg_list, `[[`, numeric(1), "est"),  nd),
      bias      = round(vapply(bg_list, `[[`, numeric(1), "bias"), nd),
      se        = round(vapply(bg_list, `[[`, numeric(1), "se"),   nd),
      lwr.ci    = round(vapply(bg_list, `[[`, numeric(1), "lwr.ci"), nd),
      upr.ci    = round(vapply(bg_list, `[[`, numeric(1), "upr.ci"), nd)
    )

    # MOVER Comparisons (only if there are CIs and >= 2 groups)
    if (ci && nrow(by.group) >= 2L) {
      combs <- utils::combn(seq_len(nrow(by.group)), 2)
      comp_list <- vector("list", ncol(combs))

      for (k in seq_len(ncol(combs))) {
        i <- combs[1, k]
        j <- combs[2, k]

        th1 <- by.group$coef[i]
        L1  <- by.group$lwr.ci[i]
        U1  <- by.group$upr.ci[i]

        th2 <- by.group$coef[j]
        L2  <- by.group$lwr.ci[j]
        U2  <- by.group$upr.ci[j]

        dd <- .mover_diff(th1, L1, U1,
                          th2, L2, U2,
                          conf.level = conf.level)

        comp_list[[k]] <- data.frame(
          group1 = as.character(by.group$group[i]),
          group2 = as.character(by.group$group[j]),
          diff   = round(dd["diff"], nd),
          lwr.ci = round(dd["lwr"],  nd),
          upr.ci = round(dd["upr"],  nd),
          z      = round(dd["z"],    nd),
          p.value = dd["p"]
        )
      }

      Comparisons <- do.call(rbind, comp_list)
      rownames(Comparisons) <- paste0(Comparisons$group1, "_vs_", Comparisons$group2)
      Comparisons$p.value <- signif(Comparisons$p.value, 3)
    }
  }

  ## --- Total covariance matrix ---
  cov.mat <- stats::cov(data, use = "complete.obs")

  ## --- Console Output ---
  cat("AFrho (Total)\n")
  print(Total)

  if (!is.null(by.group)) {
    cat("\nBy group:\n")
    print(by.group)
  }

  if (!is.null(Comparisons)) {
    cat("\nComparisons (MOVER):\n")
    print(Comparisons)
  }

  res <- list(
    Total       = Total,
    by.group    = by.group,
    Comparisons = Comparisons,
    cov.mat     = cov.mat,
    call        = match.call()
  )

  invisible(res)
}

