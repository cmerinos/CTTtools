#' @title Feldt-Raju Reliability Coefficient with Bootstrap Confidence Intervals
#'
#' @description
#' Computes the Feldt-Raju (1989) reliability coefficient for a test with
#' parts or strata of unequal lengths, and estimates confidence intervals
#' via nonparametric case-resampling bootstrap. Optionally, a
#' covariance-driven weighting scheme is offered as an exploratory extension
#' for stratified composites.
#'
#' @usage
#' FeldtRajuRho(x, group = NULL, weights = c("n", "cov"), strata = NULL,
#'              B = 1000, conf.level = 0.95,
#'              type = c("perc", "norm", "bca"),
#'              nd = 3, verbose = FALSE)
#'
#' @param x A data frame or matrix of item responses (persons x items).
#'   Missing values are not allowed.
#' @param group Optional vector indicating group membership. If provided,
#'   the function returns results for the total sample and for each group.
#' @param weights Character string specifying the weighting scheme for the
#'   parts/strata. \code{"n"} (default) uses item counts per stratum (the
#'   classical Feldt-Raju formulation). \code{"cov"} uses empirical
#'   covariance-driven weights (an exploratory extension of the package;
#'   see Details).
#' @param strata Optional named list, where each element specifies the
#'   column names (or numeric indices) of the items comprising a
#'   stratum/subscale. If \code{NULL}, the test is treated as a single set
#'   of items (no stratification).
#' @param B Number of bootstrap resamples. Defaults to 1000.
#' @param conf.level Confidence level for the interval. Defaults to 0.95.
#' @param type Type of bootstrap CI: \code{"perc"} (percentile),
#'   \code{"norm"} (normal approximation), or \code{"bca"}
#'   (bias-corrected and accelerated).
#' @param nd Number of decimal places used to round the output. Defaults
#'   to 3.
#' @param verbose Logical; if \code{TRUE}, the auxiliary covariance matrix
#'   and computed weights are attached as an attribute of the output.
#'   Defaults to \code{FALSE}.
#'
#' @details
#' The Feldt-Raju coefficient generalizes Cronbach's alpha to tests split
#' into parts or strata of unequal lengths. Its core algebraic expression
#' is:
#' \deqn{\rho_{FR} = \frac{\sigma^2_X - \sum \sigma^2_i}
#'   {\left(1 - \sum w_i^2\right)\sigma^2_X}}
#' where \eqn{\sigma^2_X} is the total variance of the composite,
#' \eqn{\sigma^2_i} is the variance of part \eqn{i}, and \eqn{w_i} is the
#' relative weight of that part.
#'
#' \strong{Weighting schemes:}
#' \itemize{
#'   \item \code{"n"}: \eqn{w_i = n_i / N}, with \eqn{n_i} the number of
#'   items in stratum \eqn{i} and \eqn{N} the total number of items. With
#'   \code{strata = NULL}, this reduces algebraically to Cronbach's alpha.
#'   \item \code{"cov"}: \eqn{w_i \propto \sum_{j \neq i}\sigma_{ij}},
#'   i.e., weights proportional to each part's total covariance with the
#'   rest. This is an \emph{exploratory extension of the package}, not
#'   part of the original Feldt-Raju (1989) formulation.
#' }
#'
#' At the item level (\code{strata = NULL}) with \code{weights = "cov"},
#' the result approximates \code{\link{GilmerFeldtRho}}. Users seeking a
#' congeneric item-level reliability coefficient should prefer that
#' function directly. The \emph{stratified} \code{"cov"} combination is
#' the true novelty here: it yields a covariance-weighted composite of
#' strata (a "stratified Gilmer-Feldt" coefficient).
#'
#' Confidence intervals are estimated by nonparametric bootstrap
#' (case-resampling) because the sampling distribution of congeneric
#' reliability estimators is typically asymmetric (Cho, 2016).
#'
#' @return
#' If \code{group = NULL}, a \code{data.frame} with columns \code{N},
#' \code{coef}, \code{se}, \code{lwr.ci}, and \code{upr.ci}.
#' If \code{group} is provided, a \code{list} with elements \code{Total}
#' and \code{by.group} (the latter including a \code{group} column).
#' When \code{verbose = TRUE}, an attribute \code{"auxiliary"} is attached
#' containing the covariance matrix and the computed weights.
#'
#' @seealso \code{\link{GilmerFeldtRho}}
#'
#' @references
#' Feldt, L. S., & Raju, N. S. (1989). A generalized coefficient of
#' internal consistency for a test with components of unknown functional
#' lengths. \emph{Applied Psychological Measurement, 13}(3), 283-292.
#'
#' Gilmer, J. S., & Feldt, L. S. (1977). Reliability estimation for a test
#' with parts of unknown weight. \emph{Journal of Educational Measurement,
#' 14}(3), 263-270.
#'
#' Cho, E. (2016). Making reliability reliable: A relation between alpha
#' and omega. \emph{Organizational Research Methods, 19}(4), 651-682.
#'
#' @examples
#' \donttest{
#' # Two strata of unequal length
#' FeldtRajuRho(x = ctt_example[, 19:25],
#'              strata = list(A = 19:21, B = 22:25), B = 200)
#'
#' # Item-level with default weights (equals Cronbach's alpha)
#' FeldtRajuRho(x = ctt_example[, 19:25], B = 200)
#'
#' # By group
#' FeldtRajuRho(x = ctt_example[, 19:25],
#'              group = ctt_example$sexo, B = 200)
#' }
#'
#' @export
#' @importFrom boot boot boot.ci
FeldtRajuRho <- function(x,
                         group = NULL,
                         weights = c("n", "cov"),
                         strata  = NULL,
                         B = 1000,
                         conf.level = 0.95,
                         type = c("perc", "norm", "bca"),
                         nd = 3,
                         verbose = FALSE) {

  # ---- 1. ARGUMENT SANITIZATION ------------------------------------------
  type     <- match.arg(type)
  weights  <- match.arg(weights)
  x        <- as.data.frame(x)

  # Complete data are required: no NA handling is performed.
  if (anyNA(x)) {
    stop("Data must be complete: no missing values are allowed in 'x'.")
  }

  # ---- 1a. Validate / normalize strata -----------------------------------
  if (!is.null(strata)) {
    if (!is.list(strata)) {
      stop("'strata' must be a (named) list.")
    }
    if (is.null(names(strata))) {
      names(strata) <- paste0("Stratum_", seq_along(strata))
    }
    # Convert numeric indices to column names for stability under resampling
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

  # Redundancy warning: cov weights at item level approximate GilmerFeldtRho
  if (weights == "cov" && is.null(strata)) {
    warning("With strata = NULL, weights = 'cov' approximates ",
            "GilmerFeldtRho; consider using that function directly.")
  }

  # ---- 1b. Validate group ------------------------------------------------
  if (!is.null(group)) {
    if (length(group) != nrow(x)) {
      stop("'group' must have the same length as nrow(x).")
    }
    group <- factor(group)
  }

  # ---- 2. CORE ESTIMATOR (point estimation) ------------------------------
  calc_fr <- function(d) {
    # Build the covariance matrix to be analyzed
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

    # Weight computation
    if (weights == "n" && !is.null(strata)) {
      n_i <- lengths(strata)
      w   <- n_i / sum(n_i)
    } else if (weights == "n" && is.null(strata)) {
      # Equal weights: FR collapses to Cronbach's alpha by construction
      w <- rep(1 / k, k)
    } else {
      # weights == "cov": covariance-driven importance scaling
      raw_w <- rowSums(Sigma) - part_vars
      if (all(raw_w <= 0)) {
        stop("All raw covariance-based weights are non-positive; ",
             "Feldt-Raju coefficient is undefined.")
      }
      if (any(raw_w < 0)) {
        warning("Some raw covariance-based weights were negative and ",
                "were truncated to 0 before normalization.")
        raw_w[raw_w < 0] <- 0
      }
      w <- raw_w / sum(raw_w)
    }
    names(w) <- colnames(Sigma)

    # Feldt-Raju coefficient
    s_w2 <- sum(w^2)
    if (abs(1 - s_w2) < 1e-9 || total_var == 0) {
      rho <- NA_real_
    } else {
      rho <- (total_var - sum(part_vars)) / ((1 - s_w2) * total_var)
    }

    list(rho = rho, Sigma = Sigma, w = w)
  }

  # ---- 3. BOOTSTRAP ENGINE (per dataset) ---------------------------------
  boot_one <- function(d) {
    point <- tryCatch(calc_fr(d)$rho, error = function(e) NA_real_)
    if (!is.finite(point)) {
      return(data.frame(N      = nrow(d),
                        coef   = point,
                        se     = NA_real_,
                        lwr.ci = NA_real_,
                        upr.ci = NA_real_))
    }

    stat_fun <- function(data, idx) {
      tryCatch(calc_fr(data[idx, , drop = FALSE])$rho,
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

    se_val <- stats::sd(bt$t[, 1], na.rm = TRUE)

    ci_res <- tryCatch({
      ci <- boot::boot.ci(bt, conf = conf.level, type = type)
      # Dynamic column selection: works regardless of boot.ci's exact
      # internal matrix layout across boot versions.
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

    out <- data.frame(N      = nrow(d),
                      coef   = point,
                      se     = se_val,
                      lwr.ci = ci_res[1],
                      upr.ci = ci_res[2])

    if (verbose) {
      aux <- calc_fr(d)
      attr(out, "auxiliary") <- list(
        covarianzas = aux$Sigma,
        pesos       = data.frame(label  = names(aux$w),
                                 weight = as.numeric(aux$w),
                                 stringsAsFactors = FALSE)
      )
    }
    out
  }

  # ---- 4. POINT ESTIMATE + CI: NO GROUPING -------------------------------
  num_cols <- c("coef", "se", "lwr.ci", "upr.ci")

  if (is.null(group)) {
    out <- boot_one(x)
    out[, num_cols] <- round(out[, num_cols], nd)
    return(out)
  }

  # ---- 5. POINT ESTIMATE + CI: BY GROUP ----------------------------------
  Total <- boot_one(x)
  aux_Total <- if (verbose) attr(Total, "auxiliary") else NULL
  Total[, num_cols] <- round(Total[, num_cols], nd)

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

  aux_list <- if (verbose) list() else NULL

  for (i in seq_along(levs)) {
    idx  <- which(group == levs[i])
    temp <- boot_one(x[idx, , drop = FALSE])
    if (verbose) aux_list[[levs[i]]] <- attr(temp, "auxiliary")
    temp[, num_cols] <- round(temp[, num_cols], nd)

    by.group$N[i]      <- temp$N
    by.group$coef[i]   <- temp$coef
    by.group$se[i]     <- temp$se
    by.group$lwr.ci[i] <- temp$lwr.ci
    by.group$upr.ci[i] <- temp$upr.ci
  }

  res <- list(Total = Total, by.group = by.group)
  if (verbose) {
    attr(res, "auxiliary") <- list(Total    = aux_Total,
                                   by.group = aux_list)
  }
  res
}
