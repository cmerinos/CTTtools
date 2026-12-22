
# CTTtools

## Extended Reliability, Precision, and Score Interpretation Methods

<!-- badges: start -->

[![R-CMD-check](https://github.com/cmerinos/CTTtools/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/cmerinos/CTTtools/actions/workflows/R-CMD-check.yaml)

<!-- badges: end -->

CTTtools provides methods that extend routine psychometric analyses
based primarily on Classical Test Theory (CTT) and related measurement
models. The package integrates procedures for reliability estimation,
dimensionality assessment, score precision evaluation, score
interpretation, conditional reliability analysis, composite-score
evaluation, transformed-score reliability, and assessment of the
practical consequences of measurement error.

The main goal of CTTtools is to help researchers move beyond reporting a
single reliability coefficient and obtain additional psychometric
evidence that can inform instrument development, score interpretation,
methodological research, and substantive conclusions.

## Why CTTtools?

Many psychometric analyses stop after reporting a reliability
coefficient such as coefficient alpha or omega. While informative, these
coefficients alone often do not answer practical questions such as:

- How precise are individual scores?
- How much observed variance reflects true-score variance?
- How often can two examinees be statistically distinguished?
- How sensitive are research conclusions to reliability
  misspecification?
- How reliable are transformed scores or weighted composites?
- Does reliability vary across levels of a moderator?
- How reliable are change scores?

CTTtools was developed to address these questions and to extend the
inferential potential of Classical Test Theory analyses. These
implementations can be useful for applied and experimental research.

## Installation

The development version can be installed from GitHub:

``` r
# install.packages("remotes")

remotes::install_github("cmerinos/CTTtools")
```

## Included Example Dataset

CTTtools includes a synthetic dataset designed for demonstrations,
tutorials, examples, and testing.

``` r
data(ctt_example)

str(ctt_example)
```

The dataset contains:

- Three correlated subscales
- Different response formats (3-, 4-, and 5-category items)
- Demographic variables
- Pretest-posttest item responses
- Structures suitable for reliability, precision, dimensionality, and
  change-score analyses

## Quick Example

Estimate Cronbach’s alpha and its bootstrap confidence interval.

``` r
library(CTTtools)

items <- ctt_example[paste0("A", 1:6)]

CronbachAlpha(items)
```

## Main Functionality

### Reliability Estimation

Classical and congeneric reliability estimation:

- AngoffFeldtRho()
- CronbachAlpha()
- FeldtRho()
- GilmerFeldtRho()
- HorstAlpha()
- QuallsRho()
- omegaHA()
- RajuBeta()

### Stratified Reliability

Reliability estimation for multidimensional and stratified tests:

- GilmerFeldtciStrat()

### Dimensionality Assessment

Bootstrap inference for eigenvalues for quick check of dimensionality:

- eigbootCI()

### Reliability Comparison and Consequences

Evaluation of the impact of reliability estimation choices:

- alphaOmegaDiscrep()
- compGFalpha()

### Composite and Transformed Scores

Reliability and validity of derived scores:

- KCcomposite()
- GalphaScaled()

### Score Precision

Functions for translating reliability into practically interpretable
quantities:

- scorePrecision()
- reliabwidth()
- trueScorePartition()

### Score Interpretation

Analysis of score distinguishability:

- PDTSctt()

### Change Scores

Reliability estimation for difference scores:

- rhoDifGUS()

### Conditional Reliability

Reliability as a function of continuous moderators:

- lsemReliability()

## Scope

CTTtools focuses on extending psychometric inference from reliability
estimates toward:

- Measurement precision
- True-score estimation
- Error-variance evaluation
- Composite-score construction
- Score differentiation
- Change-score analysis
- Consequences of measurement error for research conclusions
- Quick dimensionality assessment

## References

The implemented procedures are based on published psychometric methods
from the Classical Test Theory literature and related measurement
frameworks.

Users are encouraged to consult the original methodological references
associated with each function.

## Development Status

Current version:

``` text
0.4.0
```

The package is under active development and additional procedures for
reliability estimation, stratified reliability, measurement precision,
and research-design applications are planned for future releases.

## Author

**Cesar Merino-Soto**

## License

GPL (\>= 3)
