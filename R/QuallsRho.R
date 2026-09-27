#' Qualls (Feldt-Raju) Congeneric Reliability for Mixed-Format Tests
#'
#' @description
#' Estimates the reliability of a total test score composed of multiple
#' item formats (e.g., dichotomous items plus polytomous or constructed
#' response items) using the classical congeneric model as adapted by
#' Qualls (1995). The coefficient corresponds to the Feldt-Raju estimator,
#' which is a special case of Raju's (1977) generalization of coefficient
#' alpha when part-test functional lengths are unequal and must be
#' estimated from the sample covariance matrix.
#'
#' @details
#' Classical coefficients such as split-half reliability and Cronbach's
#' alpha assume strict forms of parallelism among the parts of a test
#' (classically parallel or essentially tau-equivalent). When a test
#' combines qualitatively different item formats (MC, completion, short
#' essay, extended essay, Likert scales with different numbers of
#' categories), these assumptions are generally violated, and classical
#' coefficients can underestimate the reliability of the total score
#' (Novick & Lewis, 1967).
#'
#' Qualls (1995) argued that mixed-format tests are best represented by a
#' classically congeneric model, in which parts may differ in their
#' functional length. Under that model, the reliability of the total score
#' can be estimated as:
#'
#' \deqn{
#'   \hat{\rho}_{XX'} =
#'   \frac{\hat{\sigma}_X^2 - \sum_j \hat{\sigma}_{Y_j}^2}
#'        {\left(1 - \sum_j \hat{\lambda}_j^2\right) \hat{\sigma}_X^2},
#' }
#'
#' where \eqn{\hat{\sigma}_X^2} is the variance of the total score,
#' \eqn{\hat{\sigma}_{Y_j}^2} is the variance of part \eqn{j}, and the
#' functional weights \eqn{\hat{\lambda}_j} are estimated from the
#' covariance of each part with the total score (Qualls, 1995, Eq. 6):
#'
#' \deqn{
#'   \hat{\lambda}_j = \frac{\hat{\sigma}_{Y_j X}}{\hat{\sigma}_X^2}.
#' }
#'
#' All quantities are computed from the sample covariance matrix of the
#' part scores. The \eqn{\hat{\lambda}_j} sum to 1 across parts by
#' construction.
#'
#' \strong{Missing data.} By default (\code{na.rm = FALSE}), a case is
#' retained only if it has a complete set of part scores. This is required
#' so that \eqn{\sum \hat{\sigma}_{ji} = \hat{\sigma}_X^2} holds exactly.
#' With \code{na.rm = TRUE}, part scores are computed with
#' \code{rowSums(..., na.rm = TRUE)}, which can be convenient but may
#' invalidate the identity above; use with caution.
#'
#' \strong{Group comparisons.} When \code{group} is supplied and
#' \code{ci = TRUE}, pairwise comparisons of reliability between groups
#' are reported. The difference \eqn{\rho_{g_1} - \rho_{g_2}} is
#' bootstrapped directly by independently resampling each group,
#' yielding a percentile confidence interval and a Wald-type p-value
#' based on the bootstrap standard error. This avoids the known
#' problems of the naive z-test on bounded reliability coefficients.
#' The classical alternative is Feldt's (1969) F-test for comparing
#' alpha coefficients; we use the bootstrap because it accommodates the
#' congeneric coefficient directly and provides an interval estimate.
#'
#' @param data A \code{data.frame} (or object coercible to one) with item
#'   responses in columns and examinees in rows.
#' @param scales A named list defining the parts of the test. Each element
#'   must be a character vector of item names or an integer vector of
#'   column indices. If \code{scales = NULL}, each column of \code{data}
#'   is treated as its own part (equivalent to a congeneric coefficient
#'   at the item level). If \code{scales} has length 1 but contains two
#'   or more items, each item is treated as a separate part; this is a
#'   convenient shortcut for the item-level congeneric coefficient.
#' @param group Optional grouping variable (factor, character, or numeric)
#'   of length \code{nrow(data)}. If supplied, the coefficient is
#'   estimated separately within each group.
#' @param ci Logical. Should a confidence interval for the coefficient be
#'   computed? Default \code{FALSE}.
#' @param B Integer. Number of bootstrap replications. Default \code{1000}.
#' @param conf.level Confidence level. Default \code{0.95}.
#' @param ci.method Character. One of \code{"perc"} (percentile),
#'   \code{"basic"} (reverse percentile), \code{"bca"}
#'   (bias-corrected and accelerated), or \code{"norm"} (normal
#'   approximation using the bootstrap standard error). Partial matching
#'   allowed. Default \code{"perc"}.
#' @param na.rm Logical. Passed to \code{rowSums}. Default \code{FALSE}.
#'   See the Details section for the implications.
#' @param nd Integer. Number of decimal places in the output. Default
#'   \code{3}.
#'
#' @return
#' An object of class \code{"QuallsRho"}, a list with components:
#' \describe{
#'   \item{\code{rho}}{A one-row data frame with the reliability estimate
#'     for the total sample. Columns: \code{parameter}, \code{estimate},
#'     and, when \code{ci = TRUE}, \code{bias}, \code{se}, \code{lwr.ci},
#'     \code{upr.ci}.}
#'   \item{\code{by.group}}{If \code{group} is not \code{NULL}, a data
#'     frame with one row per group and the same columns as \code{rho}.
#'     Otherwise \code{NULL}.}
#'   \item{\code{comparisons}}{If \code{group} has more than one level
#'     and \code{ci = TRUE}, a data frame with pairwise group comparisons:
#'     \code{group1}, \code{group2}, \code{diff}, \code{lwr.ci},
#'     \code{upr.ci}, \code{se}, \code{z}, \code{p.value}. Otherwise
#'     \code{NULL}.}
#'   \item{\code{parts}}{A data frame with part-level information:
#'     \code{format}, \code{n.items}, \code{var.part}, \code{lambda}.
#'     When \code{group} is not \code{NULL}, a list with \code{$overall}
#'     and \code{$by.group}.}
#'   \item{\code{cov.parts}}{The covariance matrix (or a list of matrices
#'     by group) of the part scores.}
#'   \item{\code{n.used}}{Number of complete cases actually used in the
#'     estimation for the total sample and, if applicable, by group.}
#' }
#'
#' @references
#' Cho, E. (2016). Making reliability reliable: A systematic approach to
#' reliability coefficients. \emph{Organizational Research Methods, 19}(4),
#' 651-682.
#'
#' Feldt, L. S. (1969). A test of the hypothesis that Cronbach's alpha or
#' Kuder-Richardson coefficient twenty is the same for two tests.
#' \emph{Psychometrika, 34}(3), 363-373.
#'
#' Feldt, L. S., & Brennan, R. L. (1989). Reliability. In R. L. Linn (Ed.),
#' \emph{Educational measurement} (3rd ed., pp. 105-146). Macmillan.
#'
#' Novick, M. R., & Lewis, C. (1967). Coefficient alpha and the reliability
#' of composite measurements. \emph{Psychometrika, 32}(1), 1-13.
#'
#' Qualls, A. L. (1995). Estimating the reliability of a test containing
#' multiple item formats. \emph{Applied Measurement in Education, 8}(2),
#' 111-120.
#'
#' Raju, N. S. (1977). A generalization of coefficient alpha.
#' \emph{Psychometrika, 42}(4), 549-565.
#'
#' @examples
#' \donttest{
#' data(bfi, package = "psych")
#'
#' # Prepare a clean subset with a grouping variable
#' vars <- c("N1","N2","N3","N4","N5","gender")
#' df   <- na.omit(bfi[, vars])
#' df$gender <- factor(df$gender, levels = c(1, 2),
#'                     labels = c("Male", "Female"))
#'
#' ## ------------------------------------------------------------
#' ## Example 1: two parts, no bootstrap
#' ## ------------------------------------------------------------
#' out1 <- QuallsRho(
#'   data   = df[, 1:5],
#'   scales = list(A = c("N1","N2","N3"),
#'                 B = c("N4","N5"))
#' )
#' out1
#'
#' ## ------------------------------------------------------------
#' ## Example 2: item-level congeneric coefficient
#' ## ------------------------------------------------------------
#' out2 <- QuallsRho(
#'   data   = df[, 1:5],
#'   scales = list(All = 1:5)
#' )
#' out2
#'
#' ## ------------------------------------------------------------
#' ## Example 3: bootstrap confidence interval
#' ## ------------------------------------------------------------
#' out3 <- QuallsRho(
#'   data       = df[, 1:5],
#'   scales     = list(A = 1:3, B = 4:5),
#'   ci         = TRUE,
#'   B          = 500,
#'   ci.method  = "perc"
#' )
#' out3
#'
#' ## ------------------------------------------------------------
#' ## Example 4: reliability by group, with comparisons
#' ## ------------------------------------------------------------
#' out4 <- QuallsRho(
#'   data   = df[, 1:5],
#'   scales = list(A = c("N1","N2"), B = c("N3","N4","N5")),
#'   group  = df$gender,
#'   ci     = TRUE,
#'   B      = 500,
#'   ci.method = "perc"
#' )
#' out4                      # shows rho, by.group, and comparisons
#' summary(out4)             # full diagnostic: parts, cov, n used
#'
#' # Inspect the covariance matrices by group explicitly
#' out4$cov.parts$overall
#' out4$cov.parts$by.group$Male
#' out4$cov.parts$by.group$Female
#' }
#'
#' @export
QuallsRho <- function(data,
                      scales = NULL,
                      group  = NULL,
                      ci     = FALSE,
                      B      = 1000,
                      conf.level = 0.95,
                      ci.method  = c("perc", "basic", "bca", "norm"),
                      na.rm  = FALSE,
                      nd     = 3) {

  ci.method <- match.arg(ci.method)

  # -----------------------------------------------------------------
  # 0. Input coercion and basic validation
  # -----------------------------------------------------------------
  if (is.matrix(data)) data <- as.data.frame(data)
  if (!is.data.frame(data))
    stop("'data' must be a data.frame or matrix.")
  if (nrow(data) < 3L)
    stop("'data' must contain at least three rows.")
  if (ncol(data) < 1L)
    stop("'data' must contain at least one column.")

  n <- nrow(data)
  p <- ncol(data)

  # -----------------------------------------------------------------
  # 1. Resolve `scales`
  #
  # Three cases (documented for auditability):
  #   (a) scales = NULL          -> every column is its own part.
  #   (b) scales is a list with  -> each list element is a part.
  #       named/unnamed vectors
  #   (c) scales is a 1-element  -> expand into individual items, i.e.,
  #       list with >= 2 items       treat each item as a congeneric part.
  # -----------------------------------------------------------------
  if (is.null(scales)) {
    scales_resolved <- as.list(colnames(data))
    names(scales_resolved) <- colnames(data)
  } else {
    if (!is.list(scales) || length(scales) < 1L)
      stop("'scales' must be NULL or a non-empty list.")

    # Assign default names if missing or empty
    nm <- names(scales)
    if (is.null(nm) || any(nm == "")) {
      nm <- paste0("Part", seq_along(scales))
    }
    names(scales) <- nm

    # Resolve numeric indices / character names to column names
    scales_resolved <- lapply(scales, function(idx) {
      if (is.character(idx)) {
        miss <- setdiff(idx, colnames(data))
        if (length(miss))
          stop("Items not found in 'data': ", paste(miss, collapse = ", "))
        idx
      } else if (is.numeric(idx)) {
        if (any(idx < 1L | idx > p))
          stop("Numeric indices in 'scales' out of range.")
        colnames(data)[as.integer(idx)]
      } else {
        stop("Each element of 'scales' must be character or numeric.")
      }
    })

    # Case (c): single scale with multiple items -> item-level congeneric
    if (length(scales_resolved) == 1L &&
        length(scales_resolved[[1L]]) >= 2L) {
      items <- scales_resolved[[1L]]
      scales_resolved <- as.list(items)
      names(scales_resolved) <- items
    }
  }

  if (length(scales_resolved) < 2L)
    stop("At least two parts are required to estimate Qualls's rho.")

  # Check for duplicated items across parts
  all_items <- unlist(scales_resolved, use.names = FALSE)
  if (anyDuplicated(all_items)) {
    dup <- unique(all_items[duplicated(all_items)])
    stop("Items assigned to more than one part: ",
         paste(dup, collapse = ", "))
  }
  # Each part must contain at least one item
  if (any(vapply(scales_resolved, length, integer(1L)) < 1L))
    stop("Every part must contain at least one item.")

  # -----------------------------------------------------------------
  # 2. Core estimator on a single sample (no bootstrap)
  #
  #    Equations (Qualls, 1995):
  #      Eq. 6:  lambda_j = Cov(Y_j, X) / Var(X)  =  rowSums(S) / sum(S)
  #      Eq. 7:  rho = (Var(X) - sum_j Var(Y_j)) /
  #                    ((1 - sum_j lambda_j^2) * Var(X))
  #
  #    S is the k x k covariance matrix of the part scores.
  #    The identity sum(S) = Var(X) holds only when all parts are
  #    observed on the same set of cases; hence the listwise deletion
  #    when na.rm = FALSE.
  # -----------------------------------------------------------------
  qualls_core <- function(df) {
    # Build part scores (persons x k)
    part_scores <- vapply(
      scales_resolved,
      function(cols) rowSums(df[, cols, drop = FALSE], na.rm = na.rm),
      numeric(nrow(df))
    )
    if (is.null(dim(part_scores))) {
      part_scores <- matrix(part_scores, ncol = 1L)
    }
    colnames(part_scores) <- names(scales_resolved)

    # Listwise deletion at the part level when na.rm = FALSE.
    # When na.rm = TRUE, we keep all rows (user's choice; documented).
    if (!na.rm) {
      ok <- stats::complete.cases(part_scores)
      part_scores <- part_scores[ok, , drop = FALSE]
    }
    n_used <- nrow(part_scores)

    if (n_used < 3L || ncol(part_scores) < 2L) {
      return(list(rho = NA_real_, cov = NULL, parts = NULL,
                  n_used = n_used))
    }

    # Covariance matrix of parts
    S <- stats::cov(part_scores)
    if (any(!is.finite(S))) {
      return(list(rho = NA_real_, cov = S, parts = NULL,
                  n_used = n_used))
    }

    part_var <- diag(S)
    S_total  <- sum(S)
    S_off    <- S_total - sum(part_var)

    if (S_total <= 0)
      return(list(rho = NA_real_, cov = S, parts = NULL,
                  n_used = n_used))

    # Eq. 6: functional weights
    lambda <- rowSums(S) / S_total

    denom <- 1 - sum(lambda^2)
    if (denom <= 0)
      return(list(rho = NA_real_, cov = S, parts = NULL,
                  n_used = n_used))

    # Eq. 7
    rho <- S_off / (denom * S_total)

    parts_df <- data.frame(
      format   = names(scales_resolved),
      n.items  = vapply(scales_resolved, length, integer(1L)),
      var.part = as.numeric(part_var),
      lambda   = as.numeric(lambda),
      row.names = NULL,
      check.names = FALSE
    )

    list(rho = rho, cov = S, parts = parts_df, n_used = n_used)
  }

  # -----------------------------------------------------------------
  # 3. Bootstrap a single sample
  #
  #    All four CI methods are obtained from a single call to
  #    boot::boot. This guarantees consistency and avoids duplicated
  #    computation. Details for each method are documented so a
  #    reviewer can audit the choice.
  # -----------------------------------------------------------------
  qualls_boot <- function(df) {
    core <- qualls_core(df)
    rho_hat <- core$rho

    stat_fun <- function(data, idx) {
      d <- data[idx, , drop = FALSE]
      out <- tryCatch(qualls_core(d), error = function(e) NULL)
      if (is.null(out)) NA_real_ else out$rho
    }

    bt <- boot::boot(data = df, statistic = stat_fun, R = B)
    boot_vals <- bt$t
    boot_vals <- boot_vals[is.finite(boot_vals)]

    if (length(boot_vals) < 5L) {
      return(list(
        estimate = rho_hat, boot = bt, boot_vals = boot_vals,
        bias = NA_real_, se = NA_real_, lwr = NA_real_, upr = NA_real_,
        core = core
      ))
    }

    bias <- mean(boot_vals) - rho_hat
    se   <- stats::sd(boot_vals)
    alpha <- 1 - conf.level

    if (ci.method == "perc") {
      qs <- stats::quantile(boot_vals, probs = c(alpha/2, 1 - alpha/2),
                            names = FALSE)
      lwr <- qs[1L]; upr <- qs[2L]

    } else if (ci.method == "basic") {
      qs <- stats::quantile(boot_vals, probs = c(alpha/2, 1 - alpha/2),
                            names = FALSE)
      # Reverse percentile: 2*theta_hat - upper, 2*theta_hat - lower
      lwr <- 2 * rho_hat - qs[2L]
      upr <- 2 * rho_hat - qs[1L]

    } else if (ci.method == "norm") {
      z <- stats::qnorm(1 - alpha/2)
      lwr <- rho_hat - z * se
      upr <- rho_hat + z * se

    } else { # "bca"
      ci_obj <- tryCatch(
        boot::boot.ci(bt, conf = conf.level, type = "bca"),
        error = function(e) NULL
      )
      if (!is.null(ci_obj$bca)) {
        lwr <- ci_obj$bca[4L]
        upr <- ci_obj$bca[5L]
      } else {
        # Fallback to percentile if BCa fails (e.g., singular jackknife)
        qs <- stats::quantile(boot_vals,
                              probs = c(alpha/2, 1 - alpha/2),
                              names = FALSE)
        lwr <- qs[1L]; upr <- qs[2L]
      }
    }

    list(
      estimate  = rho_hat,
      boot      = bt,
      boot_vals = boot_vals,
      bias      = bias,
      se        = se,
      lwr       = lwr,
      upr       = upr,
      core      = core
    )
  }

  # -----------------------------------------------------------------
  # 4. Total-sample analysis
  # -----------------------------------------------------------------
  if (ci) {
    total_res <- qualls_boot(data)
  } else {
    total_res <- list(
      estimate = qualls_core(data)$rho,
      core     = qualls_core(data),
      boot_vals = NULL, se = NA_real_, bias = NA_real_,
      lwr = NA_real_, upr = NA_real_
    )
  }

  rho_main <- total_res$estimate
  core_main <- total_res$core

  if (!ci) {
    rho_df <- data.frame(
      parameter = "rho",
      estimate  = round(rho_main, nd),
      row.names = NULL
    )
  } else {
    rho_df <- data.frame(
      parameter = "rho",
      estimate  = round(rho_main, nd),
      bias      = round(total_res$bias, nd),
      se        = round(total_res$se, nd),
      lwr.ci    = round(total_res$lwr, nd),
      upr.ci    = round(total_res$upr, nd),
      row.names = NULL
    )
  }

  n_used_out <- core_main$n_used

  # -----------------------------------------------------------------
  # 5. By-group analysis and pairwise comparisons
  #
  #    Group comparisons: rather than the naive z-test on bounded
  #    coefficients (which FRrho's older version used), we resample
  #    each group independently and form the paired bootstrap
  #    distribution of the difference rho_g1* - rho_g2*. Because the
  #    groups are independent samples, this yields a valid bootstrap
  #    distribution for the difference; pairing by iteration index is
  #    arbitrary but valid. The classical alternative is Feldt's
  #    (1969) F-test; see the References.
  # -----------------------------------------------------------------
  by_group    <- NULL
  comparisons <- NULL
  parts_by_group <- NULL
  cov_by_group   <- NULL
  n_used_by_group <- NULL

  if (!is.null(group)) {
    if (length(group) != n)
      stop("'group' must have length equal to nrow(data).")

    group <- factor(group)
    glev  <- levels(group)

    out_list    <- vector("list", length(glev))
    parts_list  <- vector("list", length(glev))
    cov_list    <- vector("list", length(glev))
    n_list      <- numeric(length(glev))
    boot_by_g   <- vector("list", length(glev))
    names(out_list) <- names(parts_list) <- names(cov_list) <-
      names(boot_by_g) <- glev

    for (i in seq_along(glev)) {
      g   <- glev[i]
      idx <- which(group == g)
      df_g <- data[idx, , drop = FALSE]

      if (ci) {
        res_g <- qualls_boot(df_g)
        boot_by_g[[g]] <- res_g$boot_vals
        out_list[[i]] <- data.frame(
          group    = g,
          estimate = round(res_g$estimate, nd),
          bias     = round(res_g$bias, nd),
          se       = round(res_g$se, nd),
          lwr.ci   = round(res_g$lwr, nd),
          upr.ci   = round(res_g$upr, nd),
          row.names = NULL
        )
      } else {
        core_g <- qualls_core(df_g)
        out_list[[i]] <- data.frame(
          group    = g,
          estimate = round(core_g$rho, nd),
          row.names = NULL
        )
        res_g <- list(core = core_g)
      }

      parts_list[[i]] <- res_g$core$parts
      cov_list[[i]]   <- res_g$core$cov
      n_list[i]       <- res_g$core$n_used
    }

    by_group <- do.call(rbind, out_list)
    names(parts_list) <- glev
    names(cov_list)   <- glev
    names(n_list)     <- glev

    parts_by_group  <- parts_list
    cov_by_group    <- cov_list
    n_used_by_group <- n_list

    # --- Pairwise comparisons (only when ci = TRUE) ---
    if (ci && length(glev) > 1L) {
      comp_list <- list()
      for (i in seq_len(length(glev) - 1L)) {
        for (j in seq(i + 1L, length(glev))) {
          g1 <- glev[i]; g2 <- glev[j]
          b1 <- boot_by_g[[g1]]
          b2 <- boot_by_g[[g2]]
          m  <- min(length(b1), length(b2))
          if (m < 5L) next

          # Arbitrary but valid pairing across independent resamples
          diff_b <- b1[seq_len(m)] - b2[seq_len(m)]
          diff_b <- diff_b[is.finite(diff_b)]
          if (length(diff_b) < 5L) next

          diff_hat <- by_group$estimate[by_group$group == g1] -
            by_group$estimate[by_group$group == g2]
          se_diff  <- stats::sd(diff_b)
          alpha    <- 1 - conf.level
          qs <- stats::quantile(diff_b, probs = c(alpha/2, 1 - alpha/2),
                                names = FALSE)
          lwr_d <- qs[1L]; upr_d <- qs[2L]
          zstat <- if (se_diff > 0) diff_hat / se_diff else NA_real_
          pval  <- if (is.finite(zstat))
            2 * (1 - stats::pnorm(abs(zstat)))
          else NA_real_

          comp_list[[paste0(g1, "_vs_", g2)]] <- data.frame(
            group1  = g1,
            group2  = g2,
            diff    = round(diff_hat, nd),
            lwr.ci  = round(lwr_d, nd),
            upr.ci  = round(upr_d, nd),
            se      = round(se_diff, nd),
            z       = round(zstat, nd),
            p.value = round(pval, nd),
            row.names = NULL
          )
        }
      }
      if (length(comp_list))
        comparisons <- do.call(rbind, comp_list)
    }
  }

  # -----------------------------------------------------------------
  # 6. Round part-level tables and assemble output
  # -----------------------------------------------------------------
  round_parts <- function(df) {
    if (is.null(df)) return(NULL)
    df$var.part <- round(df$var.part, nd)
    df$lambda   <- round(df$lambda,   nd)
    df
  }

  if (is.null(group)) {
    parts_out <- round_parts(core_main$parts)
    cov_out   <- core_main$cov
  } else {
    parts_out <- list(
      overall  = round_parts(core_main$parts),
      by.group = lapply(parts_by_group, round_parts)
    )
    cov_out <- list(
      overall  = core_main$cov,
      by.group = cov_by_group
    )
  }

  n_out <- if (is.null(group)) {
    n_used_out
  } else {
    list(overall = n_used_out, by.group = n_used_by_group)
  }

  out <- list(
    rho         = rho_df,
    by.group    = by_group,
    comparisons = comparisons,
    parts       = parts_out,
    cov.parts   = cov_out,
    n.used      = n_out
  )
  class(out) <- "QuallsRho"
  out
}

# -------------------------------------------------------------------
# S3 methods
# -------------------------------------------------------------------

#' @export
print.QuallsRho <- function(x, ...) {
  cat("Qualls (Feldt-Raju) congeneric reliability\n")
  cat("==========================================\n\n")

  cat("$rho\n")
  print(x$rho)

  if (!is.null(x$by.group)) {
    cat("\n$by.group\n")
    print(x$by.group)
  }
  if (!is.null(x$comparisons)) {
    cat("\n$comparisons\n")
    print(x$comparisons)
  }

  cat("\nPart-level information: see $parts and $cov.parts.\n")
  invisible(x)
}

#' @export
summary.QuallsRho <- function(object, ...) {
  cat("Qualls (Feldt-Raju) congeneric reliability\n")
  cat("==========================================\n\n")
  cat("Reliability estimate:\n")
  print(object$rho)

  if (!is.null(object$by.group)) {
    cat("\nBy group:\n")
    print(object$by.group)
  }
  if (!is.null(object$comparisons)) {
    cat("\nPairwise group comparisons:\n")
    print(object$comparisons)
  }

  cat("\nSample sizes used:\n")
  if (is.list(object$n.used)) {
    cat("  Overall:", object$n.used$overall, "\n")
    for (g in names(object$n.used$by.group))
      cat("  Group", g, ":", object$n.used$by.group[g], "\n")
  } else {
    cat("  N =", object$n.used, "\n")
  }

  cat("\nPart-level information:\n")
  if (is.data.frame(object$parts)) {
    print(object$parts)
  } else {
    cat("Overall:\n"); print(object$parts$overall)
    cat("\nBy group:\n")
    for (g in names(object$parts$by.group)) {
      cat("-- Group", g, "--\n"); print(object$parts$by.group[[g]])
    }
  }

  cat("\nCovariance matrix of parts:\n")
  if (is.matrix(object$cov.parts)) {
    print(round(object$cov.parts, 3))
  } else {
    cat("Overall:\n"); print(round(object$cov.parts$overall, 3))
    cat("\nBy group:\n")
    for (g in names(object$cov.parts$by.group)) {
      cat("-- Group", g, "--\n")
      print(round(object$cov.parts$by.group[[g]], 3))
    }
  }
  invisible(object)
}
