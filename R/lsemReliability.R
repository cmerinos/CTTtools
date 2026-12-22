# Column names used within ggplot2::aes(). They are declared here so that
# R CMD check does not flag them as unbound global variables. The
# ggplot2 aesthetic mappings use non-standard evaluation and are not
# statically inspectable.
utils::globalVariables(c(
  "moderator", "value.plot", "ymin.plot", "ymax.plot", "metric"
))

#' Local Structural Equation Modeling (LSEM) for Conditional Reliability
#'
#' @description
#' Dynamically estimates composite reliability (McDonald's omega or Cronbach's
#' alpha), the Standard Error of Measurement (SEM) on the observed composite
#' score, and two derived classical test theory (CTT) indices (the
#' signal-to-noise ratio and the CTT precision) along a continuous moderator
#' using Local Structural Equation Modeling (LSEM; Hildebrandt, Wilhelm, &
#' Robitzsch, 2016). Optionally, permutation tests
#' (\code{sirt::lsem.permutationTest}) are integrated to assess whether the
#' parametric variation of the curves across the moderator is statistically
#' significant.
#'
#' @details
#' \strong{Why LSEM instead of Multi-Group CFA?}
#' Traditionally, measurement invariance and conditional reliability across
#' a continuous variable (e.g., age) are assessed by artificially categorizing
#' the moderator into groups (e.g., "young" vs. "old") and running a
#' Multi-Group Confirmatory Factor Analysis (MGCFA). This approach discards
#' valuable information and often lacks statistical power. LSEM treats the
#' moderator as a continuous variable, estimating a locally weighted CFA at
#' each focal point using a Gaussian kernel. This allows the detection of
#' non-linear trajectories (e.g., reliability dropping during adolescence
#' and recovering in adulthood) without imposing a pre-specified functional
#' form.
#'
#' The function proceeds in five analytical stages:
#' \enumerate{
#'   \item Parse the user-supplied lavaan syntax to identify the single latent
#'         factor and its observed indicators.
#'   \item If \code{rho = "alpha"}, reparameterize the local measurement model
#'         to enforce tau-equivalence so that alpha is locally identified.
#'   \item Fit a sequence of locally weighted confirmatory factor models (LSEM)
#'         using a Gaussian kernel of bandwidth \code{h}.
#'   \item At each focal point of the moderator, aggregate the local item
#'         parameter estimates (loadings, residual variances, factor variance)
#'         into composite reliability, SEM, and two derived CTT indices.
#'   \item Return per-grid estimates, optionally accompanied by
#'         permutation-based p-values.
#' }
#'
#' \strong{Choosing the bandwidth (\code{h}).} The bandwidth controls the
#' smoothness of the curves. A very small \code{h} produces noisy, erratic
#' curves (high variance). A very large \code{h} may over-smooth and hide
#' real local effects (high bias). The default \code{h = 1.1} is a reasonable
#' starting point, but users are encouraged to perform a sensitivity analysis.
#'
#' \strong{Scale of the SEM.} The SEM returned by this function is defined on
#' the \emph{observed composite} (raw sum score), not on the latent variable.
#' Under the congeneric unidimensional model,
#' \deqn{\mathrm{Var}(C) = (\textstyle\sum\lambda)^2\,\mathrm{Var}_F
#'       + \textstyle\sum\theta = a + b,}
#' and the classical CTT definition yields
#' \deqn{\mathrm{SEM} = \mathrm{SD}(C)\sqrt{1-\rho} = \sqrt{b},}
#' so that the SEM is expressed in the metric of the raw sum score and equals
#' the square root of the locally weighted sum of residual variances. It is
#' therefore directly comparable to a conventional global SEM, but is computed
#' \emph{conditionally} on the moderator.
#'
#' \strong{Derived CTT indices.} Two additional coefficients are reported:
#' \itemize{
#'   \item The \emph{signal-to-noise ratio} (Cronbach, 1951),
#'         \eqn{\mathrm{SNR}(m) = \sigma^2_T(m)/\sigma^2_E(m)
#'         = \rho(m)/[1-\rho(m)] = a(m)/b(m)}, a scale-free index of how many
#'         units of true-score variance the scale carries per unit of error
#'         variance at each focal point. SNR is expressed on a ratio scale.
#'   \item The \emph{CTT precision}, \eqn{1/\mathrm{SEM}^2(m) = 1/b(m)},
#'         the reciprocal of the squared standard error of measurement. It is
#'         the natural CTT analog of test information in IRT (which lives on
#'         the latent scale), and again behaves multiplicatively across the
#'         moderator.
#' }
#' Both indices are unbounded as \eqn{\rho(m) \to 1}; the function returns
#' \code{NA} whenever the local error variance is numerically indistinguishable
#' from zero.
#'
#' \strong{Interpretation and limitations of reported standard errors.}
#' The standard errors in the \code{estimates} table apply specifically to
#' the four \emph{derived conditional score indices} at each moderator
#' focal point: \code{omega.se} or \code{alpha.se} for model-based composite
#' reliability, \code{sem.se} for the standard error of measurement,
#' \code{snr.se} for the signal-to-noise ratio, and
#' \code{precision.se} for reciprocal error variance. They are not the
#' standard errors of individual factor loadings, residual variances, or
#' moderator effects, nor do they quantify uncertainty in differences
#' between grid points. They are first-order diagonal delta-method
#' approximations computed separately at each focal point from marginal
#' standard errors of local CFA parameters. Cross-parameter estimation
#' covariances are omitted; hence their accuracy is not established by
#' model convergence alone. Kernel weighting reuses observations across
#' focal points, so the local estimates are not independent across the grid.
#'
#' When \code{rho = "alpha"}, the returned reliability is derived from a
#' locally tau-equivalent CFA with equal loadings. It is not necessarily
#' identical to coefficient alpha computed directly from the local
#' observed item covariance matrix.
#'
#' \strong{Delta-method standard errors.} Because reliability, SEM, SNR, and
#' precision are non-linear functions of the local item-parameter estimates,
#' their standard errors are obtained by the delta method. At each focal point
#' of the moderator, define
#' \deqn{S = \textstyle\sum_i \lambda_i, \qquad
#'       a = S^{2}\,\mathrm{Var}_F, \qquad
#'       b = \textstyle\sum_i \theta_i,}
#' where \eqn{\lambda_i} are the local loadings, \eqn{\theta_i} the local
#' residual variances, and \eqn{\mathrm{Var}_F} the local factor variance. The
#' composite variance decomposes as \eqn{\mathrm{Var}(C) = a + b}, and the four
#' coefficients are
#' \deqn{\rho = \frac{a}{a+b}, \quad
#'       \mathrm{SEM} = \sqrt{b}, \quad
#'       \mathrm{SNR} = \frac{a}{b}, \quad
#'       \mathrm{Precision} = \frac{1}{b}.}
#' Assuming that the local parameter estimates are mutually independent at each
#' grid point, and writing \eqn{\mathrm{Var}(S) = \sum_i \mathrm{Var}(\lambda_i)}
#' and \eqn{\mathrm{Var}(b) = \sum_i \mathrm{Var}(\theta_i)}, the first-order
#' delta-method variances used by the function are
#' \deqn{\mathrm{Var}(a) \;\approx\; 4\,S^{2}\,\mathrm{Var}_F^{2}\,\mathrm{Var}(S)
#'       \;+\; S^{4}\,\mathrm{Var}(\mathrm{Var}_F),}
#' \deqn{\mathrm{Var}(\rho) \;\approx\;
#'       \frac{b^{2}\,\mathrm{Var}(a) + a^{2}\,\mathrm{Var}(b)}{(a+b)^{4}},}
#' \deqn{\mathrm{Var}(\mathrm{SEM}) \;\approx\; \frac{\mathrm{Var}(b)}{4\,b},}
#' \deqn{\mathrm{Var}(\mathrm{SNR}) \;\approx\;
#'       \frac{\mathrm{Var}(a)}{b^{2}} +
#'       \frac{a^{2}\,\mathrm{Var}(b)}{b^{4}},}
#' \deqn{\mathrm{Var}(\mathrm{Precision}) \;\approx\;
#'       \frac{\mathrm{Var}(b)}{b^{4}}.}
#' The corresponding standard errors are the square roots of these quantities
#' and are reported as the \code{*.se} columns of \code{estimates}. They
#' should be interpreted as \emph{first-order approximations}: the local
#' independence assumption ignores the covariance induced by the kernel
#' weighting across grid points, so the SEs quantify within-grid uncertainty
#' only. For formal inference on the shape of the curves across the moderator,
#' use the permutation test (\code{significance = TRUE}). When the local error
#' variance \eqn{b} is numerically indistinguishable from zero (default
#' threshold \eqn{10^{-8}}), the ratio-based indices \code{snr} and
#' \code{precision} and their standard errors are returned as \code{NA}.
#'
#' @param data A \code{data.frame} containing the CFA indicators and the
#'   continuous moderator.
#' @param model.syntax lavaan syntax for a single-factor model
#'   (e.g., \code{'F =~ x1 + x2 + x3'}).
#' @param moderator Character string naming the continuous moderator variable.
#' @param sampling.weights Optional numeric vector of sampling weights.
#'   Default is \code{NULL}.
#' @param grid Numeric vector of focal points of the moderator. If \code{NULL},
#'   15 equally spaced points between the observed minimum and maximum are used.
#'   Points must be distinct, finite, and within the observed moderator range.
#'   Observations must be complete on the indicators and moderator.
#' @param h Bandwidth for the Gaussian kernel. Default is 1.1.
#' @param estimator lavaan estimator (e.g., \code{"ML"}, \code{"MLR"}).
#'   Default is \code{"ML"}.
#' @param rho Character string specifying the composite reliability coefficient:
#'   \code{"omega"} (congeneric) or \code{"alpha"} (tau-equivalent).
#' @param what Character string indicating which metric to return or plot:
#'   \code{"both"}, \code{"rho"}, or \code{"sem"}. When \code{rho} is included,
#'   the CTT signal-to-noise ratio is reported alongside it; when \code{sem} is
#'   included, the CTT precision is reported alongside it.
#' @param significance Logical. If \code{TRUE}, runs
#'   \code{sirt::lsem.permutationTest} to assess the statistical significance of
#'   the local parameters.
#' @param B Integer. Number of permutation replications when
#'   \code{significance = TRUE}. Default is 100.
#' @param plot Logical. If TRUE, produces a faceted ggplot2 figure of the
#'   conditional curves, with approximate +/- 1 SE error bars.
#'   All metrics are displayed in their original units. Defaults to FALSE.
#' @param plot.metrics Character vector of metrics to plot: \code{"omega"},
#'   \code{"alpha"}, \code{"sem"}, \code{"snr"}, or \code{"precision"}.
#'   If \code{NULL}, all metrics selected by \code{what} are plotted.
#'   Requested metrics must be available under \code{rho} and \code{what}.
#' @param nd Number of decimal places used to round the \code{estimates} output.
#'   Defaults to 3.
#'
#' @return A list with the following elements:
#' \describe{
#'   \item{estimates}{A \code{data.frame} of local estimates per grid point.
#'     Columns depend on \code{what}: reliability (\code{omega} or \code{alpha})
#'     and/or \code{sem}, each with their \code{.se}, and the derived indices
#'     \code{snr} / \code{snr.se} and \code{precision} / \code{precision.se}
#'     as applicable.}
#'   \item{plots}{A list containing the \code{ggplot2} object \code{curves}
#'     (if \code{plot = TRUE}). You can edit it (e.g., \code{res$plots$curves + ggplot2::theme_classic()}).}
#'   \item{permutation}{Only if \code{significance = TRUE}. A list with
#'     the global permutation-based p-values for each LSEM parameter.}
#' }
#'
#' @references
#' Cronbach, L. J. (1951). Coefficient alpha and the internal structure of
#' tests. \emph{Psychometrika, 16}(3), 297--334.
#'
#' Hildebrandt, A., Wilhelm, O., & Robitzsch, A. (2016). Exploring factor model
#' parameters in covariance structure models by means of local structural
#' equation modeling (LSEM). \emph{Frontiers in Psychology, 7}, 1049.
#'
#' @examples
#' \donttest{
#' # --- Simulate data where reliability changes across age ---
#' set.seed(123)
#' n <- 500
#' age <- runif(n, 18, 80)
#'
#' # Loadings decrease slightly with age (simulating cognitive decline)
#' loadings <- 0.9 - 0.005 * (age - 18)
#' F <- rnorm(n)
#'
#' dat <- data.frame(
#'   age = age,
#'   X1 = loadings * F + rnorm(n, 0, 0.8),
#'   X2 = loadings * F + rnorm(n, 0, 0.8),
#'   X3 = loadings * F + rnorm(n, 0, 0.8),
#'   X4 = loadings * F + rnorm(n, 0, 0.8)
#' )
#'
#' # Run LSEM (plot = TRUE returns the ggplot object)
#' out <- lsemReliability(
#'   data         = dat,
#'   model.syntax = "F =~ X1 + X2 + X3 + X4",
#'   moderator    = "age",
#'   rho          = "omega",
#'   what         = "both",
#'   plot         = TRUE,
#'   plot.metrics = c("omega", "sem"),
#'   nd           = 3
#' )
#'
#' # View the table
#' head(out$estimates)
#'
#' # Edit the plot (e.g., change theme)
#' # out$plots$curves + ggplot2::theme_classic()
#' }
#'
#' @importFrom sirt lsem.estimate lsem.permutationTest
#' @importFrom lavaan lavaanify lavNames
#' @importFrom stats aggregate reshape
#'
#' @export
lsemReliability <- function(data,
                            model.syntax,
                            moderator,
                            sampling.weights = NULL,
                            grid             = NULL,
                            h                = 1.1,
                            estimator        = "ML",
                            rho              = c("omega", "alpha"),
                            what             = c("both", "rho", "sem"),
                            significance     = FALSE,
                            B                = 100,
                            plot             = FALSE,
                            plot.metrics     = NULL,
                            nd               = 3) {

  # =========================================================================
  # Step 0. Argument validation
  # =========================================================================
  rho  <- match.arg(rho)
  what <- match.arg(what)

  b.tol <- 1e-8

  if (!requireNamespace("lavaan", quietly = TRUE)) {
    stop("Package 'lavaan' is required for LSEM.")
  }
  if (!requireNamespace("sirt", quietly = TRUE)) {
    stop("Package 'sirt' is required for LSEM.")
  }
  if (plot && !requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required when plot = TRUE.")
  }

  # =========================================================================
  # Step 1. Parse the user-supplied lavaan syntax
  # =========================================================================
  lav.parsed  <- lavaan::lavaanify(model.syntax, warn = FALSE)
  items.cfa   <- lavaan::lavNames(lav.parsed, type = "ov.ind")
  factor.name <- unique(lav.parsed$lhs[lav.parsed$op == "=~"])

  if (length(factor.name) != 1L) {
    stop("This function currently supports single-factor latent models only.")
  }

  # =========================================================================
  # Step 2. Dynamic syntax modification for tau-equivalence (alpha)
  # =========================================================================
  if (rho == "alpha") {
    message("Respecifying syntax for a locally tau-equivalent solution ",
            "(loadings constrained to equality) to identify alpha...")
    tau.loadings <- paste0("a*", items.cfa, collapse = " + ")
    model.syntax <- paste0(factor.name, " =~ ", tau.loadings)
  }

  # =========================================================================
  # Step 3. Define the focal grid of the moderator
  # =========================================================================
  if (!is.data.frame(data)) stop("data must be a data.frame.")
  if (!is.character(moderator) || length(moderator) != 1L ||
      is.na(moderator) || !moderator %in% names(data)) {
    stop("moderator must name a column of data.")
  }
  required.cols <- unique(c(items.cfa, moderator))
  if (!all(required.cols %in% names(data))) {
    stop("The model indicators must all be present in data.")
  }
  if (anyNA(data[, required.cols, drop = FALSE])) {
    stop("Missing values in indicators or moderator. Provide complete data.")
  }
  x <- data[[moderator]]
  if (!is.numeric(x) || any(!is.finite(x)) ||
      length(unique(x)) < 2L) {
    stop("The moderator must be numeric, finite, and variable.")
  }
  user.grid <- !is.null(grid)
  if (is.null(grid)) {
    grid <- seq(min(x), max(x), length.out = 15L)
  }
  if (!is.numeric(grid) || length(grid) < 2L ||
      any(!is.finite(grid)) || anyDuplicated(grid)) {
    stop("grid must contain at least two distinct finite numeric values.")
  }
  if (any(grid < min(x) | grid > max(x))) {
    stop("grid values must lie within the observed moderator range.")
  }
  grid <- sort(grid)
  if (user.grid && (min(grid) == min(x) || max(grid) == max(x))) {
    warning("Grid includes an observed moderator extreme; local estimates may be unstable.")
  }

  # =========================================================================
  # Step 4. Fit the LSEM via sirt
  # =========================================================================
  message("Estimating the Local Structural Equation Model (LSEM) with sirt...")
  lsem.fit <- sirt::lsem.estimate(
    data             = data,
    lavmodel         = model.syntax,
    moderator        = moderator,
    sampling_weights = sampling.weights,
    moderator.grid   = grid,
    h                = h,
    estimator        = estimator,
    verbose          = FALSE
  )

  params <- lsem.fit$parameters

  has.se <- "se" %in% colnames(params)
  if (!has.se) {
    warning("The LSEM fit does not contain parameter standard errors; derived SEs will be NA.")
  }

  # =========================================================================
  # Step 5. Extract the factor variance (Var_F)
  # =========================================================================
  var.factor.pattern <- paste0(factor.name, "~~", factor.name)
  var.factor.df      <- params[params$par == var.factor.pattern, , drop = FALSE]

  if (nrow(var.factor.df) == 0L) {
    var.factor.df <- data.frame(
      grid_index = unique(params$grid_index),
      var_F      = 1,
      var_F_se   = 0
    )
  } else {
    keep.cols <- c("grid_index", "est")
    if (has.se) keep.cols <- c(keep.cols, "se")
    var.factor.df <- var.factor.df[, keep.cols, drop = FALSE]
    colnames(var.factor.df)[colnames(var.factor.df) == "est"] <- "var_F"
    if (has.se) {
      colnames(var.factor.df)[colnames(var.factor.df) == "se"] <- "var_F_se"
    } else {
      var.factor.df$var_F_se <- NA_real_
    }
  }

  # =========================================================================
  # Step 6. Extract item loadings and residual variances
  # =========================================================================
  ## --- 6a. Loadings -------------------------------------------------------
  loading.patterns <- paste0(factor.name, "=~", items.cfa)
  loadings <- params[params$par %in% loading.patterns, , drop = FALSE]

  loadings$item <- gsub(paste0(factor.name, "=~"), "",
                        loadings$par, fixed = TRUE)

  keep.cols <- c("grid_index", "moderator", "item", "est")
  if (has.se) keep.cols <- c(keep.cols, "se")
  loadings <- loadings[, keep.cols, drop = FALSE]
  colnames(loadings)[colnames(loadings) == "est"] <- "lambda"
  if (has.se) {
    colnames(loadings)[colnames(loadings) == "se"] <- "lambda_se"
  } else {
    loadings$lambda_se <- NA_real_
  }

  ## --- 6b. Residual variances --------------------------------------------
  residual.patterns <- paste0(items.cfa, "~~", items.cfa)
  residuals <- params[params$par %in% residual.patterns, , drop = FALSE]
  residuals$item <- sub("~~.*$", "", residuals$par)

  keep.cols <- c("grid_index", "item", "est")
  if (has.se) keep.cols <- c(keep.cols, "se")
  residuals <- residuals[, keep.cols, drop = FALSE]
  colnames(residuals)[colnames(residuals) == "est"] <- "theta"
  if (has.se) {
    colnames(residuals)[colnames(residuals) == "se"] <- "theta_se"
  } else {
    residuals$theta_se <- NA_real_
  }

  # =========================================================================
  # Step 7. Aggregate item-level parameters to grid-level quantities
  # =========================================================================
  metrics.base <- merge(loadings, residuals, by = c("grid_index", "item"))
  metrics.base <- merge(metrics.base, var.factor.df, by = "grid_index")

  metrics.base$lambda_se2 <- metrics.base$lambda_se^2
  metrics.base$theta_se2  <- metrics.base$theta_se^2

  # Aggregate point estimates without requiring standard errors to be present.
  # An incomplete local model is not silently dropped.
  groups <- split(metrics.base, metrics.base$grid_index)
  if (length(groups) != length(grid)) {
    warning("Some moderator grid points lack complete loading/residual matches.")
  }
  grid.results <- do.call(rbind, lapply(groups, function(d) {
    n.items <- length(items.cfa)
    if (nrow(d) != n.items ||
        anyNA(d$lambda) || anyNA(d$theta) || anyNA(d$var_F)) {
      return(data.frame(
        grid_index = d$grid_index[1L], moderator = d$moderator[1L],
        var_F = d$var_F[1L], var_F_se = NA_real_,
        sum_lambda = NA_real_, sum_theta = NA_real_,
        sum_lambda_se2 = NA_real_, sum_theta_se2 = NA_real_
      ))
    }
    se.complete <- all(is.finite(d$lambda_se2)) &&
      all(is.finite(d$theta_se2)) && is.finite(d$var_F_se[1L])
    data.frame(
      grid_index = d$grid_index[1L], moderator = d$moderator[1L],
      var_F = d$var_F[1L], var_F_se = d$var_F_se[1L],
      sum_lambda = sum(d$lambda), sum_theta = sum(d$theta),
      sum_lambda_se2 = if (se.complete) sum(d$lambda_se2) else NA_real_,
      sum_theta_se2 = if (se.complete) sum(d$theta_se2) else NA_real_
    )
  }))
  if (is.null(grid.results)) {
    stop("No matched local loadings and residual variances were returned by sirt.")
  }
  rownames(grid.results) <- NULL
  if (anyNA(grid.results[, c("sum_lambda", "sum_theta")])) {
    warning("Some local point estimates are incomplete and are returned as NA.")
  }
  if (anyNA(grid.results[, c("sum_lambda_se2", "sum_theta_se2", "var_F_se")])) {
    warning("Some local parameter SEs are unavailable; derived SEs are NA at those grid points.")
  }

  # =========================================================================
  # Step 8. Compute local reliability, SEM, SNR, and precision
  # =========================================================================
  S        <- grid.results$sum_lambda
  var_F    <- grid.results$var_F
  var_F_se <- grid.results$var_F_se
  b        <- grid.results$sum_theta
  var_S    <- grid.results$sum_lambda_se2
  var_b    <- grid.results$sum_theta_se2

  a <- (S^2) * var_F
  var_a <- 4 * (S^2) * (var_F^2) * var_S + (S^4) * (var_F_se^2)

  rho.est <- a / (a + b)
  rho.se  <- sqrt((b^2 * var_a + a^2 * var_b) / (a + b)^4)

  sem.est <- sqrt(b)
  sem.se  <- sqrt(var_b) / (2 * sqrt(b))

  snr.est <- a / b
  snr.se  <- sqrt((var_a / b^2) + (a^2 * var_b) / b^4)

  precision.est <- 1 / b
  precision.se  <- sqrt(var_b) / b^2

  bad <- b < b.tol
  snr.est[bad]       <- NA_real_
  snr.se[bad]        <- NA_real_
  precision.est[bad] <- NA_real_
  precision.se[bad]  <- NA_real_

  final.results <- data.frame(
    grid_index    = grid.results$grid_index,
    moderator     = grid.results$moderator,
    rho.est       = rho.est,
    rho.se        = rho.se,
    sem.est       = sem.est,
    sem.se        = sem.se,
    snr.est       = snr.est,
    snr.se        = snr.se,
    precision.est = precision.est,
    precision.se  = precision.se
  )

  # =========================================================================
  # Step 9. Filter output columns according to `what` and rename to public
  # =========================================================================
  base.cols <- c("grid_index", "moderator")
  rho.cols  <- c("rho.est", "rho.se", "snr.est", "snr.se")
  sem.cols  <- c("sem.est", "sem.se", "precision.est", "precision.se")

  final.columns <- switch(
    what,
    both = c(base.cols, rho.cols, sem.cols),
    rho  = c(base.cols, rho.cols),
    sem  = c(base.cols, sem.cols)
  )
  final.results <- final.results[, final.columns, drop = FALSE]

  if ("rho.est" %in% colnames(final.results)) {
    colnames(final.results)[colnames(final.results) == "rho.est"] <- rho
    colnames(final.results)[colnames(final.results) == "rho.se"]  <- paste0(rho, ".se")
  }
  if ("sem.est" %in% colnames(final.results)) {
    colnames(final.results)[colnames(final.results) == "sem.est"] <- "sem"
    colnames(final.results)[colnames(final.results) == "sem.se"]  <- "sem.se"
  }
  if ("snr.est" %in% colnames(final.results)) {
    colnames(final.results)[colnames(final.results) == "snr.est"] <- "snr"
    colnames(final.results)[colnames(final.results) == "snr.se"]  <- "snr.se"
  }
  if ("precision.est" %in% colnames(final.results)) {
    colnames(final.results)[colnames(final.results) == "precision.est"] <- "precision"
    colnames(final.results)[colnames(final.results) == "precision.se"]  <- "precision.se"
  }

  # Apply rounding to the final table
  numeric_cols <- setdiff(colnames(final.results), c("grid_index", "moderator"))
  final.results[numeric_cols] <- lapply(final.results[numeric_cols], round, nd)

  # =========================================================================
  # Step 10. Optional permutation test
  # =========================================================================
  perm.table <- NULL
  if (significance) {
    if (!identical(estimator, "ML")) {
      warning("Permutation tests are only guaranteed for estimator = 'ML'. ",
              "Proceeding with estimator = '", estimator, "'.")
    }
    message("Running LSEM permutation test with sirt (B = ", B, ")...")
    lsem.perm <- sirt::lsem.permutationTest(
      lsem.object = lsem.fit,
      B           = B,
      residualize = TRUE,
      verbose     = FALSE
    )
    perm.table <- lsem.perm$teststat
  }

  # =========================================================================
  # Step 11. Optional plotting
  # =========================================================================
  plots <- NULL
  if (plot) {
    available <- intersect(c(rho, "sem", "snr", "precision"), names(final.results))
    if (is.null(plot.metrics)) {
      selected <- available
    } else {
      if (!is.character(plot.metrics) || length(plot.metrics) == 0L ||
          anyNA(plot.metrics) || anyDuplicated(plot.metrics) ||
          any(!plot.metrics %in% available)) {
        stop("plot.metrics must contain distinct available metrics: ",
             paste(available, collapse = ", "))
      }
      selected <- plot.metrics
    }
    # Dynamic Y-axis label, after selected has been defined in either branch.
    y.labels <- c(
      omega = "Omega reliability",
      alpha = "Alpha reliability",
      sem = "Standard error of measurement",
      snr = "Signal-to-noise ratio",
      precision = "Measurement precision"
    )
    y.title <- if (length(selected) == 1L) {
      unname(y.labels[selected])
    } else {
      "Estimated value"
    }
    # Long format supports a single panel as well as multiple panels.
    plot.data <- do.call(rbind, lapply(selected, function(metric.name) {
      data.frame(
        grid_index = final.results$grid_index,
        moderator = final.results$moderator,
        metric = metric.name,
        value = final.results[[metric.name]],
        se = final.results[[paste0(metric.name, ".se")]]
      )
    }))
    rownames(plot.data) <- NULL

    plot.data$value.plot <- plot.data$value

    plot.data$ymin.plot <- plot.data$value - plot.data$se

    plot.data$ymax.plot <- plot.data$value + plot.data$se

    plot.data$metric <- factor(plot.data$metric, levels = selected)
    p <- ggplot2::ggplot(
      plot.data,
      ggplot2::aes(x = moderator, y = value.plot)
    ) +
      ggplot2::geom_line(linewidth = 1.1, color = "steelblue") +
      ggplot2::geom_point(size = 2.5, color = "steelblue") +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = ymin.plot, ymax = ymax.plot),
        width = 0, color = "steelblue", alpha = 0.6
      ) +
      ggplot2::facet_wrap(~metric, scales = "free_y") +
      ggplot2::labs(
        title = paste0("Conditional LSEM Psychometric Analysis (Metric: ",
                       toupper(rho), ")"),
        subtitle = paste0("Continuous evaluation across moderator: ", moderator),
        x = paste("Moderator:", moderator),
        y = y.title
      ) +
      ggplot2::theme_minimal()
    print(p)
    plots <- list(curves = p)
  }
  # =========================================================================
  # Step 12. Assemble the returned object
  # =========================================================================
  output <- list(estimates = final.results)
  if (!is.null(plots)) output$plots <- plots
  if (significance) {
    output$permutation <- list(
      note = paste0("Global permutation-based p-values for the variability ",
                    "of the individual LSEM parameters (loadings and variances)."),
      global.results = perm.table
    )
  }

  output
}
