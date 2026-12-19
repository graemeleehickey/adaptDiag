# Summarise operating characteristics and stopping decisions

Apply the success and binding futility rules to simulations from
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).
The same simulations can be used to compare futility thresholds and
minimum reference counts.

## Usage

``` r
summarise_trials(
  data,
  min_pos = 1,
  fut = 0,
  min_neg = 0,
  details = FALSE,
  print_table = TRUE
)
```

## Arguments

- data:

  A list returned by
  [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).

- min_pos, min_neg:

  Minimum numbers of reference positives and negatives required for a
  decision, including success at the final analysis. Both must be
  non-negative integers. The defaults are `min_pos = 1` and
  `min_neg = 0` for all designs. For specificity alone, consider setting
  `min_pos = 0` and specifying a positive `min_neg`.

- fut:

  Futility threshold in \\\[0, 1\]\\. At an eligible interim analysis,
  stop for futility if the predictive probability of success at the
  maximum sample size is strictly below `fut` and the success criterion
  has not been met. The default `fut = 0` disables futility stopping.

- details:

  If `TRUE`, return the decision counts and trial-level results in
  addition to the summary.

- print_table:

  If `TRUE` (the default), print the number of trials by decision and
  sample size.

## Value

By default, a data frame with one row and the following columns.

- `power` is the proportion of trials that succeed at an interim or
  final analysis.

- `stop_futility` is the proportion of trials stopped for futility.

- `n_avg` is the mean sample size at stopping.

- `sens` and `spec` are the means of the trial-specific posterior
  medians of sensitivity and specificity at stopping.

- `mean_pos` is the mean number of reference positives at stopping.

- `power_mcse`, `stop_futility_mcse`, and `n_avg_mcse` give the
  corresponding Monte Carlo standard errors. Each is the sample standard
  deviation across trials divided by the square root of the number of
  trials, or `NA` for one trial. For rare outcomes, the estimate can be
  zero if no events are observed.

With `details = TRUE`, the result is an `adapt_diag_summary` list
containing `summary` (the same data frame), `decisions` (counts by
decision and sample size), and `trials` (one row per trial at stopping,
including the decision). The `simulation` and `rules` components retain
the original simulation and stopping rules for
[trial_methods](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md)
and
[trial_plots](https://graemeleehickey.github.io/adaptDiag/reference/trial_plots.md).

## Details

The trial succeeds at the first analysis meeting the minimum reference
counts and all posterior probability thresholds. Success takes
precedence over futility. A trial stopped for futility is unsuccessful,
even if it would have succeeded later. A trial that fails to attain
either minimum count by the final analysis is also unsuccessful.

The proportion of successful trials estimates power under the
alternative and the type I error rate under a specified null scenario.
With co-primary endpoints, the null hypothesis holds if either
sensitivity or specificity is at or below its goal. Include scenarios
with one endpoint at its goal and the other well above its goal when
assessing type I error.

## Examples

``` r
fit <- multi_trial(
  sens_true = 0.90,
  spec_true = 0.95,
  prev_true = 0.20,
  n_at_looks = c(100, 200),
  n_trials = 20,
  method = "exact",
  seed = 123
)
result <- summarise_trials(
  fit,
  min_pos = 10,
  min_neg = 10,
  fut = 0.05,
  details = TRUE,
  print_table = FALSE
)
result$summary
#>   power stop_futility n_avg     sens      spec mean_pos power_mcse
#> 1   0.6           0.1   150 0.909881 0.9577555     29.7  0.1123903
#>   stop_futility_mcse n_avg_mcse
#> 1         0.06882472   11.47079
result$decisions
#>                    n
#> decision            100 200
#>   early win           8   0
#>   late win            0   4
#>   no stopping         0   6
#>   stop for futility   2   0
```
