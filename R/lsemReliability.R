# Column names used within ggplot2::aes(). They are declared here so that
# R CMD check does not flag them as unbound global variables. The
# ggplot2 aesthetic mappings use non-standard evaluation and are not
# statically inspectable.
utils::globalVariables(c(
  "moderator", "value.plot", "ymin.plot", "ymax.plot", "metric"
))

#' Local Structural Equation Modeling (LSEM) for Reliability and Standard
#' Error of Measurement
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
#'         variance at each focal point. Unlike SEM, SNR is expressed on a
#'         ratio scale and is best inspected on a logarithmic axis.
#'   \item The \emph{CTT precision}, \eqn{1/\mathrm{SEM}^2(m) = 1/b(m)},
#'         the reciprocal of the squared standard error of measurement. It is
#'         the natural CTT analog of test information in IRT (which lives on
#'         the latent scale), and again behaves multiplicatively across the
#'         moderator.
#' }
#' Both indices are unbounded as \eqn{\rho(m) \to 1}; the function returns
#' \code{NA} whenever the local error variance is numerically indistinguishable
#' from zero, and the plotting routine places them on a base-10 logarithmic
#' axis.
#'
#'\strong{Delta-method standard errors.} Because reliability, SEM, SNR, and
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
#' and are reported as the \code{*.se} columns of \code{metrics.table}. They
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
#' @param model.sintax lavaan syntax for a single-factor model
#'   (e.g., \code{'F =~ x1 + x2 + x3'}).
#' @param moderator Character string naming the continuous moderator variable.
#' @param sampling.weights Optional numeric vector of sampling weights.
#'   Default is \code{NULL}.
#' @param grid Numeric vector of focal points of the moderator. If \code{NULL},
#'   15 equally spaced points between the observed minimum and maximum are used.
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
#' @param plot Logical. If \code{TRUE}, produces a faceted ggplot2 figure of the
#'   conditional curves, with approximate \eqn{\pm 1} SE bands. SNR and
#'   precision are plotted on a base-10 logarithmic axis.
#'
#' @return A list with the following elements:
#' \describe{
#'   \item{metrics.table}{A \code{data.frame} of local estimates per grid point.
#'     Columns depend on \code{what}: reliability (\code{omega} or \code{alpha})
#'     and/or \code{sem}, each with their \code{.se}, and the derived indices
#'     \code{snr} / \code{snr.se} and \code{precision} / \code{precision.se}
#'     as applicable.}
#'   \item{permutation.table}{Only if \code{significance = TRUE}. A list with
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
#' \dontrun{
#' data(sim.dated)
#' out <- lsem.reliability(
#'   data         = sim.dated,
#'   model.sintax = "F =~ x1 + x2 + x3 + x4",
#'   moderator    = "age",
#'   rho          = "omega",
#'   what         = "both",
#'   plot         = TRUE
#' )
#' head(out$metrics.table)
#' }
#'
#' @importFrom sirt lsem.estimate lsem.permutationTest
#' @importFrom lavaan lavaanify lavNames
#' @importFrom stats aggregate reshape
#'
#' @export
lsemReliability <- function(data,
                             model.sintax,
                             moderator,
                             sampling.weights = NULL,
                             grid             = NULL,
                             h                = 1.1,
                             estimator        = "ML",
                             rho              = c("omega", "alpha"),
                             what             = c("both", "rho", "sem"),
                             significance     = FALSE,
                             B                = 100,
                             plot             = TRUE) {

  # =========================================================================
  # Step 0. Argument validation
  # =========================================================================
  rho  <- match.arg(rho)
  what <- match.arg(what)

  # Tolerance for the numerical guard on error variance b = sum(theta).
  # Values of b below this threshold make 1/b and rho/(1-rho) numerically
  # unstable and are reported as NA.
  b.tol <- 1e-8

  # =========================================================================
  # Step 1. Parse the user-supplied lavaan syntax
  # =========================================================================
  lav.parsed  <- lavaan::lavaanify(model.sintax, warn = FALSE)
  items.cfa   <- lavaan::lavNames(lav.parsed, type = "ov.ind")
  factor.name <- unique(lav.parsed$lhs[lav.parsed$op == "=~"])

  if (length(factor.name) > 1L) {
    stop("This function currently supports single-factor latent models only.")
  }

  # =========================================================================
  # Step 2. Dynamic syntax modification for tau-equivalence (alpha)
  # =========================================================================
  if (rho == "alpha") {
    message("Respecifying syntax for a locally tau-equivalent solution ",
            "(loadings constrained to equality) to identify alpha...")
    tau.loadings <- paste0("a*", items.cfa, collapse = " + ")
    model.sintax <- paste0(factor.name, " =~ ", tau.loadings)
  }

  # =========================================================================
  # Step 3. Define the focal grid of the moderator
  # =========================================================================
  if (is.null(grid)) {
    grid <- seq(min(data[[moderator]], na.rm = TRUE),
                max(data[[moderator]], na.rm = TRUE),
                length.out = 15)
  }

  # =========================================================================
  # Step 4. Fit the LSEM via sirt
  # =========================================================================
  message("Estimating the Local Structural Equation Model (LSEM) with sirt...")
  lsem.fit <- sirt::lsem.estimate(
    data             = data,
    lavmodel         = model.sintax,
    moderator        = moderator,
    sampling_weights = sampling.weights,
    grid             = grid,
    h                = h,
    estimator        = estimator,
    verbose          = FALSE
  )

  params <- lsem.fit$parameters

  has.se <- "se" %in% colnames(params)
  if (!has.se) {
    warning("The LSEM fit does not contain standard errors; ",
            "SE columns will be omitted from the output.")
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

  grid.results <- stats::aggregate(
    cbind(lambda, theta, lambda_se2, theta_se2) ~
      grid_index + moderator + var_F + var_F_se,
    data = metrics.base,
    FUN  = sum
  )

  grid.results <- data.frame(
    grid_index     = grid.results$grid_index,
    moderator      = grid.results$moderator,
    var_F          = grid.results$var_F,
    var_F_se       = grid.results$var_F_se,
    sum_lambda     = grid.results$lambda,
    sum_theta      = grid.results$theta,
    sum_lambda_se2 = grid.results$lambda_se2,
    sum_theta_se2  = grid.results$theta_se2
  )

  # =========================================================================
  # Step 8. Compute local reliability, SEM, SNR, and precision with
  #         delta-method standard errors
  # -------------------------------------------------------------------------
  # Notation (grid point implicit):
  #     S = sum(lambda)                       Var(S)  ~= sum_lambda_se2
  #     a = S^2 * Var_F          (true-score variance)
  #     b = sum(theta)                        Var(b)  ~= sum_theta_se2
  #
  # Composite variance decomposition: Var(C) = a + b
  #
  # Reliability:                     rho = a / (a + b)
  # Observed-score SEM:              SEM = sqrt(b)
  # CTT signal-to-noise ratio:       SNR = a / b
  # CTT precision:                   PREC = 1 / b  (= 1 / SEM^2)
  #
  # Delta-method variances (local independence assumed):
  #     Var(a)      ~= 4 S^2 Var_F^2 Var(S) + S^4 Var(Var_F)
  #     Var(rho)    ~= [b^2 Var(a) + a^2 Var(b)] / (a + b)^4
  #     Var(SEM)    ~= Var(b) / (4 b)
  #     Var(SNR)    ~= Var(a) / b^2  +  a^2 Var(b) / b^4
  #     Var(PREC)   ~= Var(b) / b^4
  #
  # Numerical guards: when b < b.tol, the ratio-based indices SNR and PREC
  # and their SEs are set to NA to avoid division by values indistinguishable
  # from zero.
  # =========================================================================
  # --- Elemental components by grid point ----------------------
  S        <- grid.results$sum_lambda
  var_F    <- grid.results$var_F
  var_F_se <- grid.results$var_F_se
  b        <- grid.results$sum_theta
  var_S    <- grid.results$sum_lambda_se2
  var_b    <- grid.results$sum_theta_se2

  a <- (S^2) * var_F

  # --- Variance of a Using the Delta Method --------------------------------------
  var_a <- 4 * (S^2) * (var_F^2) * var_S + (S^4) * (var_F_se^2)

  ## --- Reliability -----------------------------------------------------
  rho.est <- a / (a + b)
  rho.se  <- sqrt((b^2 * var_a + a^2 * var_b) / (a + b)^4)

  ## --- Observed-score SEM ---------------------------------------------
  sem.est <- sqrt(b)
  sem.se  <- sqrt(var_b) / (2 * sqrt(b))

  ## --- CTT signal-to-noise ratio --------------------------------------
  snr.est <- a / b
  snr.se  <- sqrt((var_a / b^2) + (a^2 * var_b) / b^4)

  ## --- CTT precision (1 / SEM^2) --------------------------------------
  precision.est <- 1 / b
  precision.se  <- sqrt(var_b) / b^2

  # Numerical guard: NA-out ratio-based indices when b is effectively zero.
  bad <- b < b.tol
  snr.est[bad]       <- NA_real_
  snr.se[bad]        <- NA_real_
  precision.est[bad] <- NA_real_
  precision.se[bad]  <- NA_real_

  # --- Assembling the final data frame of metrics -------------------------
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
  #         labels.
  # -------------------------------------------------------------------------
  # Column bundling rule:
  #   - if the reliability (rho) is requested  -> include rho + snr
  #   - if the SEM is requested                -> include sem + precision
  #   - `what = "both"` includes everything.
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

  # Public rename: reliability column adopts the requested label (omega or
  # alpha); everything else keeps its semantic name.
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
  # -------------------------------------------------------------------------
  # ggplot2 is listed in Suggests: it is only required when plot = TRUE. The
  # aesthetic mappings use non-standard evaluation, so the column names
  # involved are declared in utils::globalVariables() to satisfy R CMD check.
  # SNR and precision are ratio-scale quantities that grow without bound as
  # rho -> 1; they are drawn on a base-10 logarithmic axis to keep all panels
  # readable across grid points. Reliability and SEM remain on their natural
  # (linear) scales.
  # =========================================================================
  if (plot) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      stop("Package 'ggplot2' is required when plot = TRUE. ",
           "Install it with install.packages('ggplot2'), ",
           "or call lsemReliability(..., plot = FALSE).")
    }

    # --- Select the columns to be plotted ---------------------------------
    value.cols <- intersect(
      c(rho, "sem", "snr", "precision"),
      colnames(final.results)
    )
    se.cols <- intersect(
      c(paste0(rho, ".se"), "sem.se", "snr.se", "precision.se"),
      colnames(final.results)
    )

    # --- Long format in base R (avoids tidyr::pivot_longer) --------------
    long.est <- reshape(
      final.results[, c("grid_index", "moderator", value.cols)],
      varying   = value.cols,
      v.names   = "value",
      timevar   = "metric",
      times     = value.cols,
      direction = "long"
    )
    long.se <- reshape(
      final.results[, c("grid_index", se.cols)],
      varying   = se.cols,
      v.names   = "se",
      timevar   = "metric",
      times     = se.cols,
      direction = "long"
    )
    # `reshape` preserves the original column labels in `timevar`; we
    # homogenize them with the metric names by stripping the ".se" suffix.
    long.se$metric <- sub("\\.se$", "", long.se$metric)
    long.se$id     <- NULL

    plot.data <- merge(long.est, long.se,
                       by = c("grid_index", "metric"), all.x = TRUE)

    # --- Safe log10 transform for SNR and precision -----------------------
    safe.log10 <- function(x) ifelse(x > 0, log10(x), NA_real_)
    is.log.metric <- plot.data$metric %in% c("snr", "precision")
    plot.data$value.plot <- ifelse(is.log.metric,
                                   safe.log10(plot.data$value),
                                   plot.data$value)
    plot.data$ymin.plot  <- ifelse(is.log.metric,
                                   safe.log10(plot.data$value - plot.data$se),
                                   plot.data$value - plot.data$se)
    plot.data$ymax.plot  <- ifelse(is.log.metric,
                                   safe.log10(plot.data$value + plot.data$se),
                                   plot.data$value + plot.data$se)

    # --- Stable panel ordering --------------------------------------------
    panel.levels <- c(rho, "sem", "snr", "precision")
    plot.data$metric <- factor(
      plot.data$metric,
      levels = intersect(panel.levels, unique(plot.data$metric))
    )

    # --- Figure -----------------------------------------------------------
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
        title    = paste0("Conditional LSEM Psychometric Analysis ",
                          "(Metric: ", toupper(rho), ")"),
        subtitle = paste0("Continuous evaluation across moderator: ",
                          moderator, ". SNR and precision on log10 scale."),
        x        = paste("Moderator:", moderator),
        y        = "Estimated value (log10 for SNR / precision)"
      ) +
      ggplot2::theme_minimal()

    print(p)
  }

  # =========================================================================
  # Step 12. Assemble the returned object
  # =========================================================================
  output <- list(metrics.table = final.results)
  if (significance) {
    output$permutation.table <- list(
      note = paste0("Global permutation-based p-values for the variability ",
                    "of the individual LSEM parameters (loadings and variances)."),
      global.results = perm.table
    )
  }

  return(output)
}
