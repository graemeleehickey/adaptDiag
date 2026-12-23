# adaptDiag ![adaptDiag hex logo](reference/figures/hex.png)

`adaptDiag` implements Bayesian adaptive designs for diagnostic accuracy
studies. The objective is to demonstrate that sensitivity, specificity,
or both exceed prespecified performance goals. The designs are based on
the Goldilocks approach of Broglio et al. (2014).

The package calculates power, type I error, stopping probabilities, and
mean sample size numerically or by simulation. It also calibrates
posterior success thresholds, compares analysis schedules, and analyses
observed interim results.

## Installation

The released version of `adaptDiag` is available from CRAN.

``` r

install.packages("adaptDiag")
```

The examples below require `adaptDiag` 0.2.0 or later.

## Numerical operating characteristics

Suppose that sensitivity and specificity are co-primary endpoints, with
performance goals of 0.70 and 0.90, respectively. Analyses are planned
after 200, 300, and 400 participants. For the trial to succeed, the
posterior probability of exceeding each goal must be at least 0.985 at
the same analysis. These thresholds are illustrative and have not been
calibrated for this design.

Decisions require at least 30 reference positives and 50 reference
negatives. At an eligible interim analysis without success, the trial
stops for futility if the predictive probability of meeting both
criteria at 400 participants is below 5%.

We use
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
to calculate power for two true sensitivities and three prevalences,
with specificity fixed at 0.963. By default,
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
uses
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
to sum over trial outcomes without simulating participants. Predictive
probabilities are calculated exactly using the beta-binomial
distributions.

``` r

library(adaptDiag)

oc <- oc_grid(
  sens_true = c(0.80, 0.824), spec_true = 0.963, prev_true = c(0.15, 0.20, 0.25),
  sens_pg = 0.70, spec_pg = 0.90, succ_sens = 0.985, succ_spec = 0.985,
  n_at_looks = c(200, 300, 400), min_pos = 30, min_neg = 50, fut = 0.05
)
at20 <- subset(oc, prev_true == 0.20 & sens_true == 0.824)
knitr::kable(
  oc[c("prev_true", "sens_true", "power", "early_success",
       "stop_futility", "n_avg")],
  col.names = c("Prevalence", "Sensitivity", "Power", "Early success",
                "Futility", "Mean N"),
  digits = c(2, 3, 4, 4, 4, 1)
)
```

| Prevalence | Sensitivity |  Power | Early success | Futility | Mean N |
|-----------:|------------:|-------:|--------------:|---------:|-------:|
|       0.15 |       0.800 | 0.4091 |        0.2970 |   0.3362 |  316.6 |
|       0.15 |       0.824 | 0.5866 |        0.4427 |   0.2020 |  314.2 |
|       0.20 |       0.800 | 0.5149 |        0.3882 |   0.2655 |  298.8 |
|       0.20 |       0.824 | 0.7102 |        0.5644 |   0.1375 |  289.5 |
|       0.25 |       0.800 | 0.6045 |        0.4592 |   0.2022 |  296.9 |
|       0.25 |       0.824 | 0.8004 |        0.6520 |   0.0890 |  281.4 |

At 20% prevalence and a sensitivity of 0.824, power is 71.02% and mean
enrolment is 289.5 participants. Under a null scenario, `power` gives
the type I error rate. Each row includes a bound on the probability
omitted by truncating the count distributions. For stopping
probabilities at each analysis, use
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
with `details = TRUE`.

For a design that uses Monte Carlo prediction, set `method = "mc"` and
specify the number of predictive draws per interim analysis (`n_mc`).
The numerical calculation averages over the binomial distribution of
successful draws. Neither prediction method requires a seed in
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md).

## Comparing futility rules

[`compare_rules()`](https://graemeleehickey.github.io/adaptDiag/reference/compare_rules.md)
uses the first rule as the reference within each scenario. Here we
compare four futility thresholds with no futility stopping. The default
evaluation is numerical.

``` r

rules <- compare_rules(
  sens_true = 0.824, spec_true = 0.963, prev_true = 0.20,
  sens_pg = 0.70, spec_pg = 0.90, succ_sens = 0.985, succ_spec = 0.985,
  n_at_looks = c(200, 300, 400), min_pos = 30, min_neg = 50,
  fut = c(0, 0.05, 0.10, 0.20, 0.30)
)
knitr::kable(
  rules[c("fut", "power", "power_change", "n_avg", "n_saved")],
  col.names = c("Futility threshold", "Power", "Change in power",
                "Mean N", "Mean N saved"),
  digits = c(2, 4, 4, 1, 1)
)
```

| Futility threshold |  Power | Change in power | Mean N | Mean N saved |
|-------------------:|-------:|----------------:|-------:|-------------:|
|               0.00 | 0.7213 |          0.0000 |  310.4 |          0.0 |
|               0.05 | 0.7102 |         -0.0110 |  289.5 |         20.9 |
|               0.10 | 0.6973 |         -0.0240 |  281.2 |         29.2 |
|               0.20 | 0.6657 |         -0.0556 |  267.5 |         42.9 |
|               0.30 | 0.6301 |         -0.0912 |  256.1 |         54.3 |

At the 5% threshold, mean enrolment falls by 20.9 participants and power
falls by 1.10 percentage points. The differences are calculated from the
marginal operating characteristics. To count how often the rules lead to
different decisions on the same trial, use paired simulation.

### Paired simulation

Both
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
and
[`compare_rules()`](https://graemeleehickey.github.io/adaptDiag/reference/compare_rules.md)
accept `evaluation = "simulation"` with a `seed` and `n_trials`.
Existing calls to
[`sim_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/sim_grid.md)
continue to simulate trials. To inspect individual trials or compare
further rules without repeating the simulation, pass the result of
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
to
[`compare_rules()`](https://graemeleehickey.github.io/adaptDiag/reference/compare_rules.md).

We simulate 100 trials at 20% prevalence to compare several futility
rules on the same data.
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
analyses the data at each planned look, irrespective of whether the
trial would have stopped at an earlier analysis.

``` r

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
  n_trials = 100,
  seed = 1234L
)
```

[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
and
[`sim_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/sim_grid.md)
use exact prediction by default. To reproduce simulations that used
Monte Carlo prediction, specify `method = "mc"` with the original `n_mc`
and seed. Both methods simulate trial data, so the precision of the
estimated operating characteristics depends on `n_trials`.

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

At the 5% threshold, mean enrolment falls by 19 participants (paired
Monte Carlo standard error 5.63). Both rules yield 75 successes in these
100 trials. This small simulation misses the reduction in power seen in
the numerical calculation.

The same `fit` can be used to vary `fut`, `min_pos`, and `min_neg`.
Changes to the success thresholds, priors, performance goals, or
analysis schedule require a new call to
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).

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
| Calculate operating characteristics across prevalences | [`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md) |
| Evaluate combinations of test accuracy, prevalence, priors, and schedules | [`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md) |
| Compare stopping rules within each scenario | [`compare_rules()`](https://graemeleehickey.github.io/adaptDiag/reference/compare_rules.md) |
| Simulate a grid of trials | [`sim_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/sim_grid.md) or `oc_grid(evaluation = "simulation", ...)` |
| Search for a common posterior threshold under specified null scenarios | [`calibrate_threshold()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md) |
| Compare adaptive schedules against a power target | [`sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md) |
| Calculate a fixed sample size for a one-sided exact binomial test | [`binom_sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/binom_sample_size.md) |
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

### Methodology

| Vignette | R command |
|:---|:---|
| [Adaptive sample size selection for diagnostic accuracy trials](https://graemeleehickey.github.io/adaptDiag/articles/technical-details.html) | [`vignette("technical-details", package = "adaptDiag")`](https://graemeleehickey.github.io/adaptDiag/articles/technical-details.md) |

### Study design

| Vignette | R command |
|:---|:---|
| [Evaluating sensitivity and specificity for the GeneSearch assay](https://graemeleehickey.github.io/adaptDiag/articles/julian.html) | [`vignette("julian", package = "adaptDiag")`](https://graemeleehickey.github.io/adaptDiag/articles/julian.md) |
| [Calibrating a success threshold for sensitivity](https://graemeleehickey.github.io/adaptDiag/articles/type1-error.html) | [`vignette("type1-error", package = "adaptDiag")`](https://graemeleehickey.github.io/adaptDiag/articles/type1-error.md) |
| [Planning a pancreatic cancer study with uncertain prevalence](https://graemeleehickey.github.io/adaptDiag/articles/pancreatic-cancer.html) | [`vignette("pancreatic-cancer", package = "adaptDiag")`](https://graemeleehickey.github.io/adaptDiag/articles/pancreatic-cancer.md) |

The GeneSearch vignette uses 80,000 paired trials to compare `adaptDiag`
with the R code in the Appendix to Broglio et al. (2014). The package
includes the paired outcomes and the code to analyse them. The original
simulation code is available in the paper.

The pancreatic cancer example compares fixed enrolment, blinded sample
size re-estimation, and an adaptive design with early stopping for
success or futility.

### Analysing observed results

| Vignette | R command |
|:---|:---|
| [Stopping for futility in RAPTOR-C19](https://graemeleehickey.github.io/adaptDiag/articles/raptor.html) | [`vignette("raptor", package = "adaptDiag")`](https://graemeleehickey.github.io/adaptDiag/articles/raptor.md) |
| [Assessing specificity when false positives are rare](https://graemeleehickey.github.io/adaptDiag/articles/galleri.html) | [`vignette("galleri", package = "adaptDiag")`](https://graemeleehickey.github.io/adaptDiag/articles/galleri.md) |

The RAPTOR-C19 example applies a hypothetical stopping rule to published
interim counts for two antigen tests. The Galleri example uses six false
positives among 1,254 participants without cancer to examine how the
prior and interim analysis affect the evidence required for success.

## Reference

Broglio KR, Connor JT, Berry SM (2014). Not too big, not too small: a
Goldilocks approach to sample size selection. *Journal of
Biopharmaceutical Statistics*, **24**(3), 685–705.
[doi:10.1080/10543406.2014.888569](https://doi.org/10.1080/10543406.2014.888569).
