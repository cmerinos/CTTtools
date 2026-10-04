# CTTtools 0.3.1

## New features
* Function for Local Structural Equation Modeling (LSEM) for Reliability and Standard Error of Measurement, for unidimensional and continuos-item model

# CTTtools 0.3.0

## New features

* Added practical score precision indices based on reliability coefficients.
* Added confidence interval width estimation expressed in score units.
* Added true-score and error variance decomposition tools.
* Added Probability of Distinct Test Scores (PDTS) analysis.
* Expanded support for score precision, discrimination, and interpretation under Classical Test Theory.

## Internal changes

* Improved documentation and examples.
* Expanded use of the synthetic dataset `ctt_example`.
* Maintained clean R CMD check status with no errors, warnings, or notes.

# CTTtools 0.2.0

## New features

* Added Feldt reliability coefficient.
* Added Gilmer-Feldt congeneric reliability coefficient.
* Added stratified Gilmer-Feldt reliability estimation.
* Added Generalized Coefficient Alpha for Scale Scores.
* Added Composite Reliability and Validity According to Kane & Case (2004)
* Expanded support for congeneric measurement models.

## Internal changes

* Improved package structure and documentation.
* Expanded example dataset coverage: ctt_example.
* Maintained clean R CMD check status.

# CTTtools 0.1.0

## New features

* Initial package infrastructure.
* Added bootstrap confidence intervals for Cronbach's alpha.
* Added Gilmer-Feldt congeneric reliability coefficient with bootstrap confidence intervals.
* Added Angoff-Feldt reliability coefficient with confidence intervals and group comparisons.
* Added Qualls/Feldt-Raju reliability coefficient for tests composed of heterogeneous parts.
* Added synthetic example dataset for package examples, tests, and documentation.
* Added documentation generated with roxygen2.
* Added unit-testing infrastructure using testthat.

## Internal changes

* Configured Git and GitHub version control workflow.
* Created development branch (`dev`).
* Standardized function naming conventions.
* Reduced unnecessary package dependencies.
* Added package-level development infrastructure.
