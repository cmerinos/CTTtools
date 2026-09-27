#' Composite Reliability and Validity According to Kane & Case (2004)
#'
#' @title Reliability and Validity of Weighted Composite Scores
#'
#' @description
#' Computes the reliability and validity of a weighted composite score 
#' following the content-based model proposed by Kane and Case (2004). 
#' The method evaluates how well an observed weighted composite 
#' \eqn{X_c = \sum w_i X_i} approximates a *target composite* 
#' \eqn{T_c = \sum \alpha_i T_i}, where the target weights \eqn{\alpha_i} 
#' are defined a priori, and the observed weights \eqn{w_i} correspond to the 
#' composite actually used by the practitioner.
#'
#' @details
#' The method assumes a classical test theory model in which each observed score
#' \eqn{X_i} decomposes as \eqn{X_i = T_i + e_i}, with uncorrelated errors. 
#' Given:
#'
#' * \eqn{\Sigma_X}: observed covariance matrix of the subtests  
#' * \eqn{r_i}: reliability of subtest \eqn{i}  
#' * \eqn{\Sigma_T}: true-score covariance matrix  
#'
#' the true-score covariance matrix is constructed as:
#'
#' \deqn{
#'   \Sigma_T(i,i) = r_i\,\Sigma_X(i,i), \qquad
#'   \Sigma_T(i,j) = \Sigma_X(i,j) \ (i \neq j)
#' }
#'
#' The reliability of the observed composite \eqn{X_c = \sum w_i X_i} is:
#'
#' \deqn{
#'   \text{Rel}(X_c) =
#'   \frac{w^\top \Sigma_T w}{w^\top \Sigma_X w}
#' }
#'
#' The *validity of the composite* (correlation with the target composite) is:
#'
#' \deqn{
#'   \rho_{T_c X_c} =
#'   \frac{\alpha^\top \Sigma_T w}
#'        { \sqrt{
#'          (\alpha^\top \Sigma_T \alpha)\;
#'          (w^\top \Sigma_X w)
#'        } }
#' }
#'
#' A contrast set of weights \code{w0} is provided (default: equal weights), so
#' the method also reports the improvement (difference) in composite reliability
#' and validity when using the user-specified \code{w} instead of \code{w0}.
#'
#' Finally, the function computes “subtest-deleted” versions of the composite,
#' analogous to “alpha if item deleted”: recomputing \eqn{\text{Rel}(X_c)} 
#' and \eqn{\rho_{T_c X_c}} after removing each subtest and renormalizing the weights.
#'
#'
#' @param data A numeric data frame or matrix, where each column is a subtest.
#' @param rel A numeric vector of length \eqn{k} containing the reliability of each subtest.
#' @param alpha A numeric vector of target-composite weights (length \eqn{k}, sum = 1).
#'   If \code{NULL}, equal weights are used.
#' @param w A numeric vector of observed-composite weights (length \eqn{k}, sum = 1).
#'   If \code{NULL}, defaults to \code{alpha}.
#' @param w0 A numeric vector of contrast weights (length \eqn{k}, sum = 1).
#'   Defaults to equal weights \eqn{1/k}.
#' @param ci Logical. If \code{TRUE}, computes confidence intervals using nonparametric bootstrap.
#' @param B Number of bootstrap samples (if \code{ci = TRUE}). Default is 1000.
#' @param conf.level Confidence level for bootstrap intervals. Default is 0.95.
#' @param nd Number of digits for rounding output. Default is 3.
#' @param seed Optional random seed for reproducibility.
#'
#' @return
#' A list with four elements:
#' \describe{
#'   \item{\code{Summary}}{
#'     A 4×3 table with:
#'       \itemize{
#'         \item \code{relC}: composite reliability
#'         \item \code{valC}: composite validity
#'         \item \code{w0.relC}: improvement in reliability over contrast weights
#'         \item \code{w0.valC}: improvement in validity over contrast weights
#'       }
#'     Each row includes estimate, lower CI, and upper CI.
#'   }
#'
#'   \item{\code{SigmaX}}{Observed covariance matrix of subtests.}
#'
#'   \item{\code{SigmaT}}{True-score covariance matrix derived from \code{rel} and \code{SigmaX}.}
#'
#'   \item{\code{if.subtest}}{
#'     A table showing composite reliability and validity after deleting each subtest.
#'   }
#' }
#'
#' @examples
#' \dontrun{
#' data <- data.frame(
#'   S1 = rnorm(200),
#'   S2 = rnorm(200),
#'   S3 = rnorm(200)
#' )
#'
#' KCcomposite(
#'   data  = data,
#'   rel   = c(.80, .75, .70),
#'   alpha = c(.5, .3, .2),
#'   w     = c(.6, .2, .2),
#'   ci    = TRUE,
#'   B     = 500
#' )
#' }
#'
#' @references
#' Kane, M., & Case, S. M. (2004).  
#' *The reliability and validity of weighted composite scores.*  
#' Applied Measurement in Education, 17(3), 221–240.  
#' https://doi.org/10.1207/s15324818ame1703_1
#'
#' @export
KCcomposite <- function(data,
                        rel,
                        alpha = NULL,
                        w = NULL,
                        w0 = NULL,
                        ci = FALSE,
                        B = 1000,
                        conf.level = 0.95,
                        nd = 3,
                        seed = NULL) {
  
  # -----------------------------------------
  #  Preparación y chequeos
  # -----------------------------------------
  data <- as.matrix(data)
  if (!is.numeric(data)) stop("'data' must be a numeric matrix or data.frame.")
  
  n <- nrow(data)
  k <- ncol(data)
  if (k < 2) stop("At least two subtests (columns) are required.")
  
  if (length(rel) != k)
    stop("'rel' must have length equal to the number of subtests.")
  if (any(rel < 0 | rel > 1, na.rm = TRUE))
    stop("'rel' must be between 0 and 1.")
  
  # Pesos target (alpha)
  if (is.null(alpha)) {
    alpha <- rep(1 / k, k)
  } else {
    alpha <- alpha / sum(alpha)
  }
  
  # Pesos observados (w)
  if (is.null(w)) {
    w <- alpha
  } else {
    w <- w / sum(w)
  }
  
  # Pesos de contraste (w0)
  if (is.null(w0)) {
    w0 <- rep(1 / k, k)
  } else {
    w0 <- w0 / sum(w0)
  }
  
  # -----------------------------------------
  #  Función interna relC / valC
  # -----------------------------------------
  comp_rel_val <- function(SX, ST, alpha, w) {
    var_Tc <- as.numeric(t(alpha) %*% ST %*% alpha)
    var_Xc <- as.numeric(t(w)     %*% SX %*% w)
    cov_TX <- as.numeric(t(alpha) %*% ST %*% w)
    
    validity <- cov_TX / sqrt(var_Tc * var_Xc)
    rel_comp <- as.numeric(t(w) %*% ST %*% w / var_Xc)
    
    list(reliability = rel_comp, validity = validity)
  }
  
  # -----------------------------------------
  #  Matrices SigmaX, SigmaT
  # -----------------------------------------
  SigmaX <- stats::cov(data, use = "pairwise.complete.obs")
  SigmaT <- SigmaX
  diag(SigmaT) <- rel * diag(SigmaX)
  
  # Composite con w
  res_w  <- comp_rel_val(SigmaX, SigmaT, alpha, w)
  # Composite con w0
  res_w0 <- comp_rel_val(SigmaX, SigmaT, alpha, w0)
  
  relC   <- res_w$reliability
  valC   <- res_w$validity
  relC0  <- res_w0$reliability
  valC0  <- res_w0$validity
  
  w0.relC <- relC - relC0
  w0.valC <- valC - valC0
  
  # -----------------------------------------
  #  Intervalos de confianza (solo si ci = TRUE)
  # -----------------------------------------
  ci_relC <- ci_valC <- ci_w0_relC <- ci_w0_valC <- c(NA, NA)
  
  if (ci) {
    if (!is.null(seed)) set.seed(seed)
    
    relC_boot  <- numeric(B)
    valC_boot  <- numeric(B)
    relC0_boot <- numeric(B)
    valC0_boot <- numeric(B)
    
    for (b in seq_len(B)) {
      idx <- sample.int(n, size = n, replace = TRUE)
      SXb <- stats::cov(data[idx, , drop = FALSE])
      STb <- SXb
      diag(STb) <- rel * diag(SXb)
      
      rb  <- comp_rel_val(SXb, STb, alpha, w)
      rb0 <- comp_rel_val(SXb, STb, alpha, w0)
      
      relC_boot[b]  <- rb$reliability
      valC_boot[b]  <- rb$validity
      relC0_boot[b] <- rb0$reliability
      valC0_boot[b] <- rb0$validity
    }
    
    alpha_ci <- (1 - conf.level) / 2
    
    ci_relC    <- quantile(relC_boot,     probs = c(alpha_ci, 1 - alpha_ci))
    ci_valC    <- quantile(valC_boot,     probs = c(alpha_ci, 1 - alpha_ci))
    ci_w0_relC <- quantile(relC_boot - relC0_boot, probs = c(alpha_ci, 1 - alpha_ci))
    ci_w0_valC <- quantile(valC_boot - valC0_boot, probs = c(alpha_ci, 1 - alpha_ci))
  }
  
  # -----------------------------------------
  #  Tabla Summary
  # -----------------------------------------
  Summary <- data.frame(
    estimate = round(c(relC, valC, w0.relC, w0.valC), nd),
    lwr.ci   = round(c(ci_relC[1], ci_valC[1], ci_w0_relC[1], ci_w0_valC[1]), nd),
    upr.ci   = round(c(ci_relC[2], ci_valC[2], ci_w0_relC[2], ci_w0_valC[2]), nd)
  )
  row.names(Summary) <- c("relC", "valC", "w0.relC", "w0.valC")
  
  # -----------------------------------------
  #  "If subtest deleted"
  # -----------------------------------------
  subtest_names <- colnames(data)
  if (is.null(subtest_names)) subtest_names <- paste0("Subtest", seq_len(k))
  
  if_subtest <- data.frame(
    subtest = subtest_names,
    relC = NA_real_,
    valC = NA_real_,
    stringsAsFactors = FALSE
  )
  
  if (k >= 2) {
    for (j in seq_len(k)) {
      idxj <- setdiff(seq_len(k), j)
      
      data_j  <- data[, idxj, drop = FALSE]
      rel_j   <- rel[idxj]
      alpha_j <- alpha[idxj] / sum(alpha[idxj])
      w_j     <- w[idxj] / sum(w[idxj])
      
      SXj <- stats::cov(data_j, use = "pairwise.complete.obs")
      STj <- SXj
      diag(STj) <- rel_j * diag(SXj)
      
      res_j <- comp_rel_val(SXj, STj, alpha_j, w_j)
      
      if_subtest$relC[j] <- round(res_j$reliability, nd)
      if_subtest$valC[j] <- round(res_j$validity, nd)
    }
  }
  
  # -----------------------------------------
  #  Resultado final (minimalista)
  # -----------------------------------------
  list(
    Summary   = Summary,
    SigmaX    = SigmaX,
    SigmaT    = SigmaT,
    if.subtest = if_subtest
  )
}
