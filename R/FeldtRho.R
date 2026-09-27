#' Bootstrap Confidence Intervals for Feldt's Classical Congeneric Reliability
#'
#' @description
#' Computes Feldt's classical congeneric reliability coefficient and estimates 
#' its confidence interval using nonparametric bootstrap resampling.
#'
#' This method is appropriate when items measure the same construct but may
#' differ in factor loadings, as in congeneric measurement models.
#'
#' @usage
#' Feldtci(x, group = NULL, B = 2000,
#'         conf.level = 0.95,
#'         type = c("perc", "basic", "bca"),
#'         nd = 3)
#'
#' @param x A data frame or matrix of item responses.
#' @param group Optional grouping vector. If supplied, results are returned for 
#'   the full sample and for each group separately.
#' @param B Number of bootstrap replications. Default is 2000.
#' @param conf.level Confidence level for the interval. Default is 0.95.
#' @param type Type of bootstrap CI: \code{"perc"}, \code{"basic"}, or \code{"bca"}.
#' @param nd Number of decimal places for rounding.
#'
#' @details
#' Feldt's coefficient is an early estimator of congeneric reliability.
#' Because its sampling distribution is analytically intractable, bootstrap 
#' resampling is recommended for interval estimation (Cho, 2016, 2021, 2024).
#'
#' Returns either a single data frame (no groups) or a list with:
#' \itemize{
#'   \item \code{Total}: results for the entire sample
#'   \item \code{by.group}: results for each grouping level
#' }
#'
#' @return A data frame or a list with two data frames.
#'
#' @references
#' Feldt, L. S., & Brennan, R. L. (1989). Reliability. In R. L. Linn (Ed.),  
#' \emph{Educational measurement} (3rd ed., pp. 105–146). Macmillan.
#'
#' Cho, E. (2016). Making reliability reliable: A systematic approach  
#' to reliability coefficients. \emph{Organizational Research Methods, 19}(4), 651–682.
#'
#' Cho, E. (2021). Neither Cronbach's Alpha nor McDonald's Omega:  
#' A commentary on Sijtsma and Pfadt. \emph{Psychometrika, 86}(4), 877–886.
#'
#' Cho, E. (2024). The accuracy of reliability coefficients: A reanalysis  
#' of existing simulations. \emph{Psychological Methods, 29}(2), 331–349.
#'
#' @seealso
#' \code{\link{GilmerFeldtci}}, \code{\link{Cronbachci}}
#'
#' @examples
#' \donttest{
#' Feldtci(x = mydata[, 1:5], B = 500)
#' Feldtci(x = mydata[, 1:5], group = mydata$group)
#' }
#'
#' @export
Feldtci <- function(x,
                    group = NULL,
                    B = 2000,
                    conf.level = 0.95,
                    type = c("perc", "basic", "bca"),
                    nd = 3) {
  
  type <- match.arg(type)
  x <- as.data.frame(x)
  
  # ---- Feldt classical congeneric reliability
  Feldtcoef <- function(x) {
    x <- as.matrix(x)
    sigma <- stats::cov(x, use = "pairwise.complete.obs")
    total <- sum(sigma)
    # en el original usan cumsum(...)[nrow], que equivale a sum(...)
    sqrd_lambda <- sum((rowSums(sigma) / total)^2)
    (total - sum(diag(sigma))) / ((1 - sqrd_lambda) * total)
  }
  
  # ---- Bootstrap engine para un grupo
  boot_one_group <- function(x) {
    
    stat_fun <- function(data, idx) Feldtcoef(data[idx, , drop = FALSE])
    
    bt <- boot::boot(data = x, statistic = stat_fun, R = B)
    theta <- bt$t0
    ci    <- boot::boot.ci(bt, conf = conf.level, type = type)
    
    if (type == "perc") {
      lwr <- ci$percent[4]
      upr <- ci$percent[5]
    } else if (type == "basic") {
      lwr <- ci$basic[4]
      upr <- ci$basic[5]
    } else {  # "bca"
      lwr <- ci$bca[4]
      upr <- ci$bca[5]
    }
    
    data.frame(
      N      = nrow(x),
      coef   = theta,
      lwr.ci = lwr,
      upr.ci = upr
    )
  }
  
  # =====================================================
  # CASO 1: sin grupos
  # =====================================================
  if (is.null(group)) {
    
    out <- boot_one_group(x)
    
    out[, c("coef", "lwr.ci", "upr.ci")] <-
      round(out[, c("coef", "lwr.ci", "upr.ci")], nd)
    
    return(out)
  }
  
  # =====================================================
  # CASO 2: con grupos
  # =====================================================
  if (length(group) != nrow(x)) {
    stop("'group' must have same length as rows of x.")
  }
  
  group <- factor(group)
  levs <- levels(group)
  
  # --- Total
  Total <- boot_one_group(x)
  Total[, c("coef", "lwr.ci", "upr.ci")] <-
    round(Total[, c("coef", "lwr.ci", "upr.ci")], nd)
  
  # --- By group
  by.group <- data.frame(
    group  = levs,
    N      = NA_real_,
    coef   = NA_real_,
    lwr.ci = NA_real_,
    upr.ci = NA_real_
  )
  
  for (i in seq_along(levs)) {
    idx  <- which(group == levs[i])
    temp <- boot_one_group(x[idx, , drop = FALSE])
    temp[, c("coef", "lwr.ci", "upr.ci")] <-
      round(temp[, c("coef", "lwr.ci", "upr.ci")], nd)
    
    by.group$N[i]      <- temp$N
    by.group$coef[i]   <- temp$coef
    by.group$lwr.ci[i] <- temp$lwr.ci
    by.group$upr.ci[i] <- temp$upr.ci
  }
  
  return(list(
    Total   = Total,
    by.group = by.group
  ))
}
