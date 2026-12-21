# adaptDiag ![adaptDiag hex logo](reference/figures/hex.png)

`adaptDiag` implements Bayesian adaptive designs for diagnostic accuracy
studies. The objective is to demonstrate that sensitivity, specificity,
or both exceed prespecified performance goals. The designs are based on
the Goldilocks approach of Broglio et al. (2014).

At each interim analysis, the posterior probability of exceeding the
performance goal determines whether the trial can stop for success. If
the success criterion is not met, the trial can stop for futility on the
basis of the predictive probability of success at the maximum sample
size.

## Installation

The released version of `adaptDiag` is available from CRAN.

``` r

install.packages("adaptDiag")
```

The examples below use the development version, available from
[GitHub](https://github.com/graemeleehickey/adaptDiag). It includes
numerical operating characteristics, paired comparisons of stopping
rules, and searches for adaptive designs by simulation or numerical
calculation.

``` r

# install.packages("remotes")
remotes::install_github("graemeleehickey/adaptDiag", build_vignettes = TRUE)
```

## Comparing futility rules

Suppose that sensitivity and specificity are co-primary endpoints, with
performance goals of 0.70 and 0.90, respectively. Analyses are planned
after 200, 300, and 400 participants. For the trial to succeed, the
posterior probability of exceeding each goal must be at least 0.985 at
the same analysis. These thresholds are illustrative and have not been
calibrated for this design.

We simulate 100 trials at a true sensitivity of 0.824, specificity of
0.963, and prevalence of 20%.
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
analyses the data at each planned look, irrespective of whether the
trial would have stopped at an earlier analysis.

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

All rules require at least 30 reference positives and 50 reference
negatives for a decision. With `fut = 0.05`, a trial that has not
already succeeded stops for futility if the predictive probability of
meeting both criteria at 400 participants is below 5%.

``` r

comparison <- compare_rules(
  fit,
  fut = c(0, 0.05, 0.10, 0.20, 0.30),
  min_pos = 30,
  min_neg = 50
)
comparison[c("fut", "power", "stop_futility", "n_avg", "n_saved", "n_saved_mcse")]
#>    fut power stop_futility n_avg n_saved n_saved_mcse
#> 1 0.00  0.75          0.00   300       0     0.000000
#> 2 0.05  0.75          0.11   281      19     5.630903
#> 3 0.10  0.75          0.14   275      25     6.415732
#> 4 0.20  0.71          0.20   264      36     7.456270
#> 5 0.30  0.69          0.25   253      47     8.343025
```

The first row, with futility stopping disabled, is the reference for all
comparisons. At the 5% threshold, mean enrolment falls by 19
participants (paired Monte Carlo standard error 5.63). Both rules yield
75 successes in these 100 trials. A larger simulation is needed to
assess any loss of power.

With `method = "exact"`, the predictive probability is calculated by
summing over the beta-binomial distributions. The default,
`method = "mc"`, uses `n_mc` predictive draws per interim analysis. Both
methods simulate the trial data, so the precision of the estimated
operating characteristics still depends on `n_trials`.

The same `fit` can be used to vary `fut`, `min_pos`, and `min_neg`.
Changes to the success thresholds, priors, performance goals, or
analysis schedule require a new call to
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).
For a fixed design,
[`binom_sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/binom_sample_size.md)
gives the required number of reference positives or negatives for a
one-sided exact binomial test.

## Numerical operating characteristics

[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
evaluates the same design without simulating trial data. We calculate
power at three prevalences with binding futility and exact prediction.

``` r

oc <- operating_characteristics(
  sens_true = 0.824, spec_true = 0.963, prev_true = c(0.15, 0.20, 0.25),
  sens_pg = 0.70, spec_pg = 0.90, succ_sens = 0.985, succ_spec = 0.985,
  n_at_looks = c(200, 300, 400), min_pos = 30, min_neg = 50,
  fut = 0.05, method = "exact"
)
knitr::kable(
  oc[c("prev_true", "power", "early_success", "stop_futility", "n_avg")],
  digits = c(2, 4, 4, 4, 1)
)
```

| prev_true |  power | early_success | stop_futility | n_avg |
|----------:|-------:|--------------:|--------------:|------:|
|      0.15 | 0.5866 |        0.4427 |        0.2020 | 314.2 |
|      0.20 | 0.7102 |        0.5644 |        0.1375 | 289.5 |
|      0.25 | 0.8004 |        0.6520 |        0.0890 | 281.4 |

Under a null scenario, `power` gives the type I error rate. Set
`details = TRUE` for stopping probabilities at each analysis. With
`method = "mc"`, the function averages over the binomial distribution of
successful predictive draws. Neither method requires a seed. The result
includes a bound on the probability omitted by truncating the count
distributions.

## Inspecting the simulation results

[`summary()`](https://rdrr.io/r/base/summary.html) applies one set of
stopping rules. The broom methods return one row per operating
characteristic
([`tidy()`](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md)),
one per design
([`glance()`](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md)),
or one per trial and look
([`augment()`](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md)).
The intervals below quantify Monte Carlo uncertainty.

``` r

result <- summary(fit, min_pos = 30, min_neg = 50, fut = 0.05)
estimates <- tidy(result, conf.int = TRUE)
knitr::kable(estimates, digits = 4)
```

| term          | estimate | std.error | conf.low | conf.high |
|:--------------|---------:|----------:|---------:|----------:|
| power         |   0.7500 |    0.0435 |   0.6534 |    0.8312 |
| stop_futility |   0.1100 |    0.0314 |   0.0562 |    0.1883 |
| n_avg         | 281.0000 |    8.4918 | 264.1504 |  297.8496 |
| sens          |   0.8368 |    0.0058 |   0.8253 |    0.8484 |
| spec          |   0.9637 |    0.0014 |   0.9610 |    0.9664 |
| mean_pos      |  56.7200 |    1.8329 |  53.0832 |   60.3568 |

Use `plot(result)` to see when and why trials stop.
`ggplot2::autoplot(result)` returns a customisable figure. The plots
exclude observations after stopping. To study bias and 95% credible
interval coverage at stopping, use `estimate_bias(result)`.

## Planning and analysing a trial

| Task | Function |
|:---|:---|
| Vary prevalence, test accuracy, priors, or analysis schedules | [`sim_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/sim_grid.md) |
| Search for a common posterior threshold under specified null scenarios | [`calibrate_threshold()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md) |
| Compare adaptive schedules against a power target | [`sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md) |
| Tabulate the minimum correct classifications for each reference count | [`stopping_boundaries()`](https://graemeleehickey.github.io/adaptDiag/reference/stopping_boundaries.md) |
| Analyse an observed diagnostic table at a planned look | [`analyse_interim()`](https://graemeleehickey.github.io/adaptDiag/reference/analyse_interim.md) |

By default,
[`calibrate_threshold()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
and
[`sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
evaluate each design numerically with
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
and use exact prediction at interim analyses. Neither search requires a
seed. Calibration adds an upper bound on any omitted probability to the
calculated type I error. Sizing uses the calculated power as a lower
bound.

To simulate trials, set `evaluation = "simulation"` and supply a `seed`.
Both searches then use simultaneous one-sided binomial confidence limits
across the candidates and scenarios. With either approach, `fut > 0`
specifies binding futility.

The searches cover only the supplied scenarios. For co-primary
endpoints, include both partial nulls. Recheck type I error after
changing the schedule, as illustrated in the [GeneSearch
example](https://graemeleehickey.github.io/adaptDiag/articles/julian.html#exploring-other-thresholds-and-sample-sizes-at-20-prevalence).

## Vignettes

| Vignette | R command |
|:---|:---|
| [Evaluating sensitivity and specificity for the GeneSearch assay](https://graemeleehickey.github.io/adaptDiag/articles/julian.html) | [`vignette("julian", package = "adaptDiag")`](https://graemeleehickey.github.io/adaptDiag/articles/julian.md) |
| [Calibrating a success threshold for sensitivity](https://graemeleehickey.github.io/adaptDiag/articles/type1-error.html) | [`vignette("type1-error", package = "adaptDiag")`](https://graemeleehickey.github.io/adaptDiag/articles/type1-error.md) |

## Reference

Broglio KR, Connor JT, Berry SM (2014). Not too big, not too small: a
Goldilocks approach to sample size selection. *Journal of
Biopharmaceutical Statistics*, **24**(3), 685–705.
[doi:10.1080/10543406.2014.888569](https://doi.org/10.1080/10543406.2014.888569).
