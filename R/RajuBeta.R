#' @title Raju's Beta_k Reliability Coefficient for Parts of Unequal Length
#'
#' @description
#' Computes Raju's (1977) beta_k coefficient, which generalizes Cronbach's
#' alpha to tests split into k parts or strata of unequal length, and
#' estimates confidence intervals via nonparametric case-resampling
#' bootstrap.
#'
#' @usage
#' RajuBeta(x, group = NULL, strata = NULL,
#'          B = 1000, conf.level = 0.95,
#'          type = c("perc", "norm", "bca"),
#'          nd = 3, verbose = FALSE)
#'
#' @param x A data frame or matrix of item responses (persons x items).
#'   Missing values are not allowed.
#' @param group Optional vector indicating group membership. If provided,
#'   the function returns results for the total sample and for each group.
#' @param strata Optional named list, where each element specifies the
#'   column names (or numeric indices) of the items comprising a
#'   stratum/subscale. If \code{NULL}, each item is treated as its own
#'   part (see Details).
#' @param B Number of bootstrap resamples. Defaults to 1000.
#' @param conf.level Confidence level for the interval. Defaults to 0.95.
#' @param type Type of bootstrap CI: \code{"perc"} (percentile),
#'   \code{"norm"} (normal approximation), or \code{"bca"}
#'   (bias-corrected and accelerated).
#' @param nd Number of decimal places in the output. Defaults to 3.
#' @param verbose Logical; if \code{TRUE}, returns a structured
#'   \code{list} with point estimate and bootstrap table (\code{rho}),
#'   per-group results (\code{by.group}), pairwise comparisons
#'   (\code{comparisons}, currently \code{NULL}), part-level table for
#'   the total sample (\code{parts}), covariance matrix among parts
#'   (\code{cov.parts}), sample size used (\code{n.used}), and - when
#'   \code{group} is provided - the same per-part tables and matrices
#'   disaggregated by group (\code{parts.by.group},
#'   \code{cov.by.group}). Defaults to \code{FALSE}.
#'
#' @details
#' Raju's beta_k (Raju, 1977, Eq. 2, p. 550) is defined as:
#' \deqn{\beta_k = \frac{\sigma_X^2 - \sum_{i=1}^k \sigma_{x_i}^2}
#'   {\sigma_X^2 \left(1 - \sum_{i=1}^k p_i^2\right)}, \quad p_i = \frac{n_i}{n}}
#' where \eqn{\sigma_X^2} is the variance of the composite score,
#' \eqn{\sigma_{x_i}^2} is the variance of part \eqn{i}, \eqn{n_i} is the
#' number of items in part \eqn{i}, and \eqn{n} is the total number of
#' items. It corrects the well-known downward bias of Cronbach's alpha
#' when parts of unequal length are present.
#'
#' \strong{Reduction to Cronbach's alpha.} When \code{strata = NULL}, every
#' item is treated as its own part, so \eqn{p_i = 1/k} for all \eqn{i} and
#' \eqn{\beta_k = \alpha} algebraically (Raju, 1977, Sec. 4, Corollary).
#' This is a mathematical identity, not a numerical artifact. To obtain a
#' congeneric item-level coefficient (which correctly accounts for
#' unequal item quality), use \code{\link{QuallsRho}} or
#' \code{\link{GilmerFeldtRho}} instead.
#'
#' \strong{Assumption.} beta_k requires that the items are essentially
#' tau-equivalent, meaning items measure the same latent trait in the
#' same units, differing only by additive constants. When this assumption
#' is violated, use a congeneric estimator such as
#' \code{\link{QuallsRho}} (Qualls, 1995; Liou, 1989, coefficient r_L2)
#' or \code{\link{GilmerFeldtRho}} (Gilmer & Feldt, 1983; Liou, 1989,
#' coefficient r_F2).
#'
#' Confidence intervals are estimated by nonparametric case-resampling
#' bootstrap because the sampling distribution of reliability estimators
#' is typically asymmetric (Cho, 2016).
#'
#' @return
#' If \code{verbose = FALSE}, a \code{data.frame} with columns
#' \code{N}, \code{coef}, \code{se}, \code{lwr.ci}, and \code{upr.ci}.
#' When \code{group} is provided, the data frame also contains a
#' \code{level} column whose first row is \code{"Total"} followed by one
#' row per group level.
#'
#' If \code{verbose = TRUE}, a \code{list} with elements:
#' \itemize{
#'   \item \code{rho}: \code{data.frame} with \code{parameter},
#'   \code{estimate}, \code{bias}, \code{se}, \code{lwr.ci}, \code{upr.ci}.
#'   \item \code{by.group}: \code{NULL}, or a \code{data.frame} with
#'   \code{group}, \code{N}, \code{coef}, \code{se}, \code{lwr.ci},
#'   \code{upr.ci}.
#'   \item \code{comparisons}: always \code{NULL} for now; reserved for
#'   future CI-based comparisons between coefficients.
#'   \item \code{parts}: \code{data.frame} with \code{format},
#'   \code{n.items}, \code{var.part}, \code{lambda} (weights \eqn{p_i}).
#'   \item \code{cov.parts}: covariance matrix among parts (total sample).
#'   \item \code{n.used}: sample size used.
#'   \item \code{parts.by.group}, \code{cov.by.group}: named lists (one
#'   entry per level of \code{group}), only present when \code{group} is
#'   provided.
#' }
#'
#' @seealso \code{\link{QuallsRho}}, \code{\link{GilmerFeldtRho}}
#'
#' @references
#' Raju, N. S. (1977). A generalization of coefficient alpha.
#' \emph{Psychometrika, 42}(4), 549-565.
#'
#' Cronbach, L. J. (1951). Coefficient alpha and the internal structure
#' of tests. \emph{Psychometrika, 16}(3), 297-334.
#'
#' Feldt, L. S. (1975). Estimation of the reliability of a test divided
#' into two parts of unequal length. \emph{Psychometrika, 40}(4),
#' 557-561.
#'
#' Gilmer, J. S., & Feldt, L. S. (1983). Reliability estimation for a
#' test with parts of unknown lengths. \emph{Psychometrika, 48}(1),
#' 99-111.
#'
#' Liou, M. (1989). A note on reliability estimation for a test with
#' components of unknown functional lengths. \emph{Psychometrika,
#' 54}(1), 147-163.
#'
#' Qualls, A. L. (1995). Estimating the reliability of a test containing
#' multiple item formats. \emph{Applied Measurement in Education, 8}(2),
#' 111-120.
#'
#' Cho, E. (2016). Making reliability reliable: A systematic approach to
#' reliability coefficients. \emph{Organizational Research Methods,
#' 19}(4), 651-682.
#'
#' @examples
#' \donttest{
#' # Two strata of unequal length
#' RajuBeta(x = ctt_example[, 19:25],
#'          strata = list(A = 19:21, B = 22:25), B = 200)
#'
#' # Item-level: beta_k reduces to Cronbach's alpha
#' RajuBeta(x = ctt_example[, 19:25], B = 200)
#'
#' # By group with full structured output
#' RajuBeta(x = ctt_example[, 19:25],
#'          group = ctt_example$sexo, B = 200, verbose = TRUE)
#' }
#'
#' @export
#' @importFrom boot boot boot.ci
RajuBeta <- function(x,
                     group = NULL,
                     strata = NULL,
                     B = 1000,
                     conf.level = 0.95,
                     type = c("perc", "norm", "bca"),
                     nd = 3,
                     verbose = FALSE) {

  # ---- 1. ARGUMENT SANITIZATION ------------------------------------------
  type <- match.arg(type)
  x    <- as.data.frame(x)

  if (anyNA(x)) {
    stop("Data must be complete: no missing values are allowed in 'x'.")
  }

  # ---- 1a. Validate / normalize strata -----------------------------------
  if (!is.null(strata)) {
    if (!is.list(strata)) stop("'strata' must be a (named) list.")
    if (is.null(names(strata))) {
      names(strata) <- paste0("Stratum_", seq_along(strata))
    }
    strata <- lapply(strata, function(s) {
      if (is.numeric(s)) colnames(x)[s] else s
    })
    items <- unlist(strata, use.names = FALSE)
    if (anyDuplicated(items)) {
      stop("Each item must belong to exactly one stratum.")
    }
    uncovered <- setdiff(colnames(x), items)
    if (length(uncovered) > 0L) {
      stop(sprintf("Items not assigned to any stratum: %s",
                   paste(uncovered, collapse = ", ")))
    }
    short <- names(strata)[lengths(strata) < 2L]
    if (length(short) > 0L) {
      stop(sprintf("Stratum '%s' must contain at least 2 items.",
                   paste(short, collapse = ", ")))
    }
  }

  # ---- 1b. Validate group ------------------------------------------------
  if (!is.null(group)) {
    if (length(group) != nrow(x)) {
      stop("'group' must have the same length as nrow(x).")
    }
    group <- factor(group)
  }

  # ---- 2. CORE ESTIMATOR (point estimation, Raju's beta_k) ---------------
  calc_beta <- function(d) {
    if (!is.null(strata)) {
      comp <- matrix(NA_real_, nrow = nrow(d), ncol = length(strata))
      for (i in seq_along(strata)) {
        comp[, i] <- rowSums(d[, strata[[i]], drop = FALSE])
      }
      colnames(comp) <- names(strata)
      Sigma <- stats::cov(comp)
    } else {
      Sigma <- stats::cov(d)
    }

    total_var <- sum(Sigma)
    part_vars <- diag(Sigma)
    k         <- ncol(Sigma)

    # Weights p_i = n_i / n (Raju 1977, Eq. 2)
    if (!is.null(strata)) {
      n_i <- lengths(strata)
      p   <- n_i / sum(n_i)
    } else {
      p   <- rep(1 / k, k)
    }
    names(p) <- colnames(Sigma)

    s_p2 <- sum(p^2)
    if (abs(1 - s_p2) < 1e-9 || total_var == 0) {
      rho <- NA_real_
    } else {
      rho <- (total_var - sum(part_vars)) / ((1 - s_p2) * total_var)
    }

    list(rho = rho, Sigma = Sigma, w = p)
  }

  # ---- 3. BOOTSTRAP ENGINE -----------------------------------------------
  boot_one <- function(d) {
    point <- tryCatch(calc_beta(d), error = function(e) NULL)

    empty_table <- function() {
      data.frame(parameter = "beta_k", estimate = NA_real_,
                 bias = NA_real_, se = NA_real_,
                 lwr.ci = NA_real_, upr.ci = NA_real_,
                 stringsAsFactors = FALSE)
    }

    if (is.null(point) || !is.finite(point$rho)) {
      return(list(table = empty_table(), parts = NULL,
                  cov = NULL, n = nrow(d)))
    }

    stat_fun <- function(data, idx) {
      tryCatch(calc_beta(data[idx, , drop = FALSE])$rho,
               error = function(e) NA_real_)
    }

    bt <- suppressWarnings(
      boot::boot(data = d, statistic = stat_fun, R = B)
    )

    na_rate <- mean(is.na(bt$t[, 1]))
    if (na_rate > 0.05) {
      warning(sprintf(
        "%.1f%% of bootstrap replicates returned NA (estimator unstable).",
        100 * na_rate
      ))
    }

    bias_val <- mean(bt$t[, 1], na.rm = TRUE) - point$rho
    se_val   <- stats::sd(bt$t[, 1], na.rm = TRUE)

    ci_res <- tryCatch({
      ci <- boot::boot.ci(bt, conf = conf.level, type = type)
      if (type == "perc") {
        m <- ci$percent
        c(m[1, ncol(m) - 1L], m[1, ncol(m)])
      } else if (type == "norm") {
        v <- ci$normal
        c(v[length(v) - 1L], v[length(v)])
      } else {
        m <- ci$bca
        c(m[1, ncol(m) - 1L], m[1, ncol(m)])
      }
    }, error = function(e) c(NA_real_, NA_real_))

    table <- data.frame(
      parameter = "beta_k",
      estimate  = point$rho,
      bias      = bias_val,
      se        = se_val,
      lwr.ci    = ci_res[1],
      upr.ci    = ci_res[2],
      stringsAsFactors = FALSE
    )

    if (!is.null(strata)) {
      n_items <- lengths(strata)[match(names(point$w), names(strata))]
    } else {
      n_items <- rep(1L, length(point$w))
    }
    parts <- data.frame(
      format   = names(point$w),
      n.items  = n_items,
      var.part = diag(point$Sigma),
      lambda   = as.numeric(point$w),
      stringsAsFactors = FALSE
    )

    list(table = table, parts = parts, cov = point$Sigma, n = nrow(d))
  }

  # ---- Helper: round numeric columns of a df -----------------------------
  round_df <- function(df, cols) {
    if (is.null(df)) return(NULL)
    for (cc in cols) {
      if (cc %in% names(df) && is.numeric(df[[cc]])) {
        df[[cc]] <- round(df[[cc]], nd)
      }
    }
    df
  }

  num_cols <- c("coef", "se", "lwr.ci", "upr.ci")
  ci_cols  <- c("estimate", "bias", "se", "lwr.ci", "upr.ci")

  # ---- 4. NO GROUPING ----------------------------------------------------
  if (is.null(group)) {
    res <- boot_one(x)

    if (verbose) {
      return(list(
        rho         = round_df(res$table, ci_cols),
        by.group    = NULL,
        comparisons = NULL,
        parts       = round_df(res$parts, c("var.part", "lambda")),
        cov.parts   = round(res$cov, nd),
        n.used      = res$n
      ))
    }

    out <- data.frame(
      N      = res$n,
      coef   = res$table$estimate,
      se     = res$table$se,
      lwr.ci = res$table$lwr.ci,
      upr.ci = res$table$upr.ci
    )
    out[, num_cols] <- round(out[, num_cols], nd)
    return(out)
  }

  # ---- 5. BY GROUP -------------------------------------------------------
  Total <- boot_one(x)

  levs <- levels(group)
  by.group <- data.frame(
    group  = levs,
    N      = NA_integer_,
    coef   = NA_real_,
    se     = NA_real_,
    lwr.ci = NA_real_,
    upr.ci = NA_real_,
    stringsAsFactors = FALSE
  )

  parts_by_group <- stats::setNames(vector("list", length(levs)), levs)
  cov_by_group   <- stats::setNames(vector("list", length(levs)), levs)

  for (i in seq_along(levs)) {
    idx  <- which(group == levs[i])
    temp <- boot_one(x[idx, , drop = FALSE])
    by.group$N[i]      <- temp$n
    by.group$coef[i]   <- temp$table$estimate
    by.group$se[i]     <- temp$table$se
    by.group$lwr.ci[i] <- temp$table$lwr.ci
    by.group$upr.ci[i] <- temp$table$upr.ci
    parts_by_group[[levs[i]]] <- round_df(temp$parts,
                                          c("var.part", "lambda"))
    cov_by_group[[levs[i]]]   <- round(temp$cov, nd)
  }
  by.group[, num_cols] <- round(by.group[, num_cols], nd)

  if (verbose) {
    return(list(
      rho            = round_df(Total$table, ci_cols),
      by.group       = by.group,
      comparisons    = NULL,
      parts          = round_df(Total$parts, c("var.part", "lambda")),
      cov.parts      = round(Total$cov, nd),
      n.used         = Total$n,
      parts.by.group = parts_by_group,
      cov.by.group   = cov_by_group
    ))
  }

  flat <- rbind(
    data.frame(level  = "Total",
               N      = Total$n,
               coef   = Total$table$estimate,
               se     = Total$table$se,
               lwr.ci = Total$table$lwr.ci,
               upr.ci = Total$table$upr.ci,
               stringsAsFactors = FALSE),
    data.frame(level  = by.group$group,
               N      = by.group$N,
               coef   = by.group$coef,
               se     = by.group$se,
               lwr.ci = by.group$lwr.ci,
               upr.ci = by.group$upr.ci,
               stringsAsFactors = FALSE)
  )
  flat[, num_cols] <- round(flat[, num_cols], nd)
  flat
}
