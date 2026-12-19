
<!-- README.md is generated from README.Rmd. Please edit that file -->

# adaptDiag <img src="man/figures/hex.png" alt="adaptDiag hex logo" width="175" height="200" align="right" />

<!-- badges: start -->

[![CRAN status](https://www.r-pkg.org/badges/version/adaptDiag)](https://CRAN.R-project.org/package=adaptDiag) [![CRAN checks](https://badges.cranchecks.info/worst/adaptDiag.svg)](https://cran.r-project.org/web/checks/check_results_adaptDiag.html) [![CRAN downloads](https://cranlogs.r-pkg.org/badges/adaptDiag)](https://CRAN.R-project.org/package=adaptDiag) [![Codecov test coverage](https://codecov.io/gh/graemeleehickey/adaptDiag/graph/badge.svg)](https://app.codecov.io/gh/graemeleehickey/adaptDiag) [![R-CMD-check](https://github.com/graemeleehickey/adaptDiag/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/graemeleehickey/adaptDiag/actions/workflows/R-CMD-check.yaml) [![pkgdown](https://github.com/graemeleehickey/adaptDiag/actions/workflows/pkgdown.yaml/badge.svg)](https://graemeleehickey.github.io/adaptDiag/) [![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0) [![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)

<!-- badges: end -->

`adaptDiag` implements Bayesian adaptive designs for diagnostic accuracy studies. The objective is to demonstrate that sensitivity, specificity, or both exceed prespecified performance goals. The designs are based on the Goldilocks approach of Broglio et al. (2014).

At each interim analysis, the posterior probability of exceeding the performance goal determines whether the trial can stop for success. If the success criterion is not met, the trial can stop for futility on the basis of the predictive probability of success at the maximum sample size.

## Installation

The released version of `adaptDiag` is available from CRAN.

``` r
install.packages("adaptDiag")
```

The example below uses the development version, available from [GitHub](https://github.com/graemeleehickey/adaptDiag). This version includes exact calculation of predictive probabilities, a minimum number of reference negatives for a decision, and Monte Carlo standard errors for the operating characteristics.

``` r
# install.packages("remotes")
remotes::install_github("graemeleehickey/adaptDiag", build_vignettes = TRUE)
```

## Comparing futility rules

Suppose that sensitivity and specificity are co-primary endpoints, with performance goals of 0.70 and 0.90, respectively. Analyses are planned after 200, 300, and 400 participants. For the trial to succeed, the posterior probability of exceeding each goal must be at least 0.985 at the same analysis. These thresholds are illustrative and have not been calibrated for this design.

We simulate 100 trials at a true sensitivity of 0.824, specificity of 0.963, and prevalence of 20%. `multi_trial()` analyses the data at each planned look, irrespective of whether the trial would have stopped at an earlier analysis.

``` r
library(adaptDiag)

fit <- multi_trial(
  sens_true = 0.824,
  spec_true = 0.963,
  prev_true = 0.20,
  endpoint = "both",
  sens_pg = 0.70,
  spec_pg = 0.90,
  succ_sens = 0.985,
  succ_spec = 0.985,
  prior_sens = c(0.1, 0.1),
  prior_spec = c(0.1, 0.1),
  prior_prev = c(0.1, 0.1),
  n_at_looks = c(200, 300, 400),
  method = "exact",
  n_trials = 100,
  seed = 1234L
)
```

We use `summarise_trials()` to compare the same simulated trials with and without binding futility. Both designs require at least 30 reference positives and 50 reference negatives for a decision. With `fut = 0.05`, a trial that has not already succeeded stops for futility if the predictive probability of meeting both criteria at 400 participants is below 5%.

``` r
without <- summarise_trials(
  fit,
  min_pos = 30,
  min_neg = 50,
  fut = 0,
  print_table = FALSE
)
with_futility <- summarise_trials(
  fit,
  min_pos = 30,
  min_neg = 50,
  fut = 0.05,
  details = TRUE,
  print_table = FALSE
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

In this example, 11 of the 100 trials stop for futility. Mean enrolment falls from 300 to 281 participants. Estimated power is 75% under both rules, although 100 trials give limited precision.

With `method = "exact"`, the predictive probability is calculated by summing over the beta-binomial distributions. The default, `method = "mc"`, uses `n_mc` predictive draws per interim analysis. Both methods simulate the trial data, so the precision of the estimated operating characteristics still depends on `n_trials`.

The same `fit` can be used to vary `fut`, `min_pos`, and `min_neg`. Changes to the success thresholds, priors, performance goals, or analysis schedule require a new call to `multi_trial()`. For a fixed design, `binom_sample_size()` gives the required number of reference positives or negatives for a one-sided exact binomial test.

## Vignettes

| Vignette | R command |
|:---|:---|
| [Evaluating sensitivity and specificity for the GeneSearch assay](https://graemeleehickey.github.io/adaptDiag/articles/julian.html) | `vignette("julian", package = "adaptDiag")` |
| [Calibrating a success threshold for sensitivity](https://graemeleehickey.github.io/adaptDiag/articles/type1-error.html) | `vignette("type1-error", package = "adaptDiag")` |

## Reference

Broglio KR, Connor JT, Berry SM (2014). Not too big, not too small: a Goldilocks approach to sample size selection. *Journal of Biopharmaceutical Statistics*, **24**(3), 685–705. [doi:10.1080/10543406.2014.888569](https://doi.org/10.1080/10543406.2014.888569).
