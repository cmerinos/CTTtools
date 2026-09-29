#' Practical Precision Indices from Reliability
#'
#' @description
#' Computes practical indicators of score precision based on reliability.
#' The function returns a summary including:
#' \itemize{
#'   \item Standard Error of Measurement (SEM)
#'   \item smallest detectable difference (SDD)
#'   \item Standardized SDD (SDDstd)
#'   \item Percentage of true score variance
#'   \item Percentage of error variance
#' }
#'
#' The function accepts either:
#' \itemize{
#'   \item Individual scores (`mode = "score"`), or
#'   \item Summary standard deviations (`mode = "summary"`)
#' }
#'
#' @param SD Numeric.
#' \itemize{
#'   \item If `mode = "score"`: a vector of observed scores
#'   \item If `mode = "summary"`: a single SD or a vector of SDs (one per group)
#' }
#' @param rel Numeric. Reliability coefficient (e.g., Cronbach's alpha, omega, ICC).
#' Can be a single value or a vector matching the number of groups.
#' @param conf.level Numeric. Confidence level for SDD (default = 0.95).
#' @param group Optional. A vector of group labels (factor or character).
#' \itemize{
#'   \item Required in `mode = "score"` for subgroup analysis
#'   \item Optional in `mode = "summary"` (auto-generated if omitted)
#' }
#' @param mode Character. Either `"score"` or `"summary"`.
#' \itemize{
#'   \item `"score"`: computes SD from raw scores
#'   \item `"summary"`: uses provided SD values directly
#' }
#' @param z Numeric. Multiplier used for SDD calculation.
#' Default corresponds to a two-sided normal distribution:
#' \code{qnorm(1 - (1 - conf.level)/2)}.
#' @param digits Integer. Number of decimal places for output (default = 3).
#'
#' @details
#' The following formulas are used:
#'
#' \deqn{SEM = SD \times \sqrt{1 - rel}}
#' \deqn{SDD = \sqrt{2} \times z \times SEM}
#' \deqn{SDD_{std} = \frac{SDD}{SD}}
#'
#' Interpretation:
#' \itemize{
#'   \item \strong{SEM}: expected measurement error in raw score units, equal for all scores
#'   \item \strong{SDD}: smallest detectable difference between two individuals
#'   \item \strong{SDDstd}: smallest detectable difference expressed in SD units
#' }
#'
#' The SDD represents the minimum difference between two subjects that can be
#' interpreted as a real difference in true scores, given the selected confidence level.
#'
#' Lower SDD and SDDstd values indicate higher precision and better discrimination
#' between individuals.
#'
#' @return A data.frame with the following columns:
#' \itemize{
#'   \item group: group label
#'   \item SD: standard deviation
#'   \item rel: reliability
#'   \item SEM: standard error of measurement
#'   \item SDD: smallest detectable difference
#'   \item SDDstd: standardized SDD
#'   \item var.true.pct: percentage of true variance
#'   \item var.error.pct: percentage of error variance
#' }
#'
#' @examples
#' # Example 1: Summary input
#' scorePrecision(SD = 10, rel = 0.83, mode = "summary")
#'
#' # Example 2: Summary, multiple groups
#' scorePrecision(SD = c(10, 8), rel = c(0.83, 0.90), mode = "summary")
#'
#' # Example 3: Summary, raw scores, subgroups
#' scores <- c(10, 12, 9, 14, 11, 13)
#' group <- c("A", "A", "A", "B", "B", "B")
#' scorePrecision(SD = scores, rel = 0.85, group = group, mode = "score")
#'
#' # Example 4: Summary, same SD (like T scores)
#' scorePrecision(SD = c(10, 10, 10),
#' rel = c(.804, .800, .798),
#' mode = "summary",
#' conf.level = .95,
#' group = c("Arg", "Spain", "Peru"))
#'
#' # Example 5: Raw scores, total group
#' data(ctt_example)
#'
#' scorePrecision(SD = rowSums(ctt_example[, 2:7]), rel = .792, mode = "score")
#'
#' # Example 6: Raw scores, unique reliability subgroups
#' scorePrecision(SD = rowSums(ctt_example[, 2:7]),
#' rel = .800,
#' mode = "score",
#' group = ctt_example$sexo)
#'
#' # Example 7: Raw scores, different reliability, subgroups
#' scorePrecision(SD = rowSums(ctt_example[, 2:7]),
#' rel = c(.800, .841),
#' mode = "score",
#' group = ctt_example$sexo)
#'
#'@references
#' de Vet, H. C. W., Bouter, L. M., Bezemer, P. D., & Beurskens, A. J. (2021). Reproducibility
#' and responsiveness of evaluative outcome measures. Theoretical considerations illustrated by
#' an empirical example. \emph{Int J Technol Assess Health Care, 17}, 479–487. \doi{10.1017/S0266462301106148}
#'
#' Terluin, B., Knol, D.L., Terwee, C.B., & de Vet, H. C. W. (2009). Understanding Ferguson's delta:
#' time to say good-bye?. \emph{Health Qual Life Outcomes 7, 38}. \doi{10.1186/1477-7525-7-38}
#'
#' @export
scorePrecision <- function(
    SD,
    rel,
    conf.level = 0.95,
    group = NULL,
    mode = c("score", "summary"),
    z = stats::qnorm(1 - (1 - conf.level)/2),
    digits = 3
) {

  mode <- match.arg(mode)

  .stop <- function(...) stop(sprintf(...), call. = FALSE)

  # ---- validations ----
  if (!is.numeric(SD)) .stop("`SD` must be numeric.")
  if (!is.numeric(rel)) .stop("`rel` must be numeric.")
  if (!(conf.level > 0 && conf.level < 1)) .stop("`conf.level` must be in (0,1).")

  # ---- build SD by group ----
  if (mode == "score") {

    scores <- SD

    if (is.null(group)) {
      grp <- rep("Total", length(scores))
    } else {
      if (length(group) != length(scores)) {
        .stop("`group` must match length of scores.")
      }
      grp <- as.character(group)
    }

    glevels <- unique(grp)
    SDg <- vapply(glevels, function(g) stats::sd(scores[grp == g], na.rm = TRUE), numeric(1))
    names(SDg) <- glevels

  } else {

    SDg <- as.numeric(SD)

    if (is.null(group)) {
      names(SDg) <- paste0("G", seq_along(SDg))
    } else {
      if (length(group) != length(SDg)) {
        .stop("`group` must match length of SD.")
      }
      names(SDg) <- as.character(group)
    }
  }

  # ---- reliability handling ----
  if (length(rel) == 1) {
    relg <- rep(rel, length(SDg))
  } else if (length(rel) == length(SDg)) {
    relg <- rel
  } else {
    .stop("`rel` must be scalar or match number of groups.")
  }

  # ---- calculations ----
  SEM <- SDg * sqrt(1 - relg)
  SDD <- sqrt(2) * z * SEM
  SDDstd <- SDD / SDg

  Summary <- data.frame(
    group = names(SDg),
    SD = SDg,
    rel = relg,
    SEM = SEM,
    SDD = SDD,
    SDDstd = SDDstd,
    var.true.pct = 100 * relg,
    var.error.pct = 100 * (1 - relg)
  )

  Summary[] <- lapply(Summary, function(x) {
    if (is.numeric(x)) round(x, digits) else x
  })

  return(Summary)
}
