
<!-- README.md is generated from README.Rmd. Please edit that file -->

# adaptDiag <img src="man/figures/hex.png" alt="adaptDiag hex logo" width="175" height="200" align="right" />

<!-- badges: start -->

[![CRAN status](https://www.r-pkg.org/badges/version/adaptDiag)](https://CRAN.R-project.org/package=adaptDiag) [![CRAN downloads](https://cranlogs.r-pkg.org/badges/adaptDiag)](https://CRAN.R-project.org/package=adaptDiag) [![Codecov test coverage](https://codecov.io/gh/graemeleehickey/adaptDiag/graph/badge.svg)](https://app.codecov.io/gh/graemeleehickey/adaptDiag) [![R-CMD-check](https://github.com/graemeleehickey/adaptDiag/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/graemeleehickey/adaptDiag/actions/workflows/R-CMD-check.yaml) [![pkgdown](https://github.com/graemeleehickey/adaptDiag/actions/workflows/pkgdown.yaml/badge.svg)](https://graemeleehickey.github.io/adaptDiag/) [![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0) [![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable) <!-- badges: end -->

`adaptDiag` simulates Bayesian adaptive trials of a diagnostic test against a reference standard. A trial can require sensitivity, specificity, or both to exceed prespecified performance goals. At each eligible look, the trial can succeed, stop for binding futility, or continue enrolment. The design builds on the Goldilocks approach of Broglio et al. (2014).

## Installation

Install the released version from CRAN.

``` r
install.packages("adaptDiag")
```

The examples below use the development version, which adds exact prediction, minimum reference-negative counts, and Monte Carlo standard errors. Install it from [GitHub](https://github.com/graemeleehickey/adaptDiag).

``` r
# install.packages("remotes")
remotes::install_github("graemeleehickey/adaptDiag", build_vignettes = TRUE)
```

## Compare futility rules on the same trials

Suppose sensitivity and specificity must exceed 0.70 and 0.90, respectively. Both posterior probabilities must reach 0.985 at the same look. We simulate every planned look, including those after a potential stop. This small example illustrates the workflow. The thresholds have not been calibrated for this design.

``` r
library(adaptDiag)

fit <- multi_trial(
  sens_true = 0.824, spec_true = 0.963, prev_true = 0.20,
  endpoint = "both", sens_pg = 0.70, spec_pg = 0.90,
  succ_sens = 0.985, succ_spec = 0.985,
  prior_sens = c(0.1, 0.1), prior_spec = c(0.1, 0.1),
  prior_prev = c(0.1, 0.1), n_at_looks = c(200, 300, 400),
  method = "exact", n_trials = 100, seed = 1234L
)
```

Require at least 30 reference positives and 50 reference negatives before a decision. Compare no futility stopping with a rule that stops when the predictive probability of meeting both criteria at maximum enrolment falls below 5%.

``` r
without <- summarise_trials(
  fit, min_pos = 30, min_neg = 50, fut = 0, print_table = FALSE
)
with_futility <- summarise_trials(
  fit, min_pos = 30, min_neg = 50, fut = 0.05,
  details = TRUE, print_table = FALSE
)
comparison <- rbind(no_futility = without, futility = with_futility$summary)
comparison[, c("power", "power_mcse", "stop_futility", "n_avg", "n_avg_mcse")]
#>             power power_mcse stop_futility n_avg n_avg_mcse
#> no_futility  0.75 0.04351941          0.00   300   8.876254
#> futility     0.75 0.04351941          0.11   281   8.491826
with_futility$decisions
#>                    n
#> decision            200 300 400
#>   early win          39  22   0
#>   late win            0   0  14
#>   no stopping         0   0  14
#>   stop for futility   8   3   0
```

The default `method = "mc"` draws possible future results at each interim look. With `method = "exact"`, the package sums over the beta-binomial distributions. Both methods simulate the trials, so estimates of operating characteristics still have Monte Carlo uncertainty. Increase `n_trials` to improve precision.

Reuse `fit` when changing `fut`, `min_pos`, or `min_neg`. Rerun `multi_trial()` when changing success thresholds, priors, performance goals, or planned looks. For a fixed design, `binom_sample_size()` gives the required number of reference positives or negatives for a one-sided exact test.

## Vignettes

| Task | R command |
|:---|:---|
| [Evaluate a design requiring both sensitivity and specificity](https://graemeleehickey.github.io/adaptDiag/articles/julian.html) | `vignette("julian", package = "adaptDiag")` |
| [Calibrate and independently assess a success threshold](https://graemeleehickey.github.io/adaptDiag/articles/type1-error.html) | `vignette("type1-error", package = "adaptDiag")` |

## Reference

Broglio KR, Connor JT, Berry SM (2014). Not too big, not too small: a Goldilocks approach to sample size selection. *Journal of Biopharmaceutical Statistics*, **24**(3), 685–705. [doi:10.1080/10543406.2014.888569](https://doi.org/10.1080/10543406.2014.888569).
