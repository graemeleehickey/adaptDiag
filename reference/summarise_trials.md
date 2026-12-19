# Summarise operating characteristics and stopping decisions

Apply binding futility and success rules to simulations from
[`multi_trial`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).
Reuse the same trials to compare minimum case counts and futility
thresholds.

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

  Result of
  [`multi_trial`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).

- min_pos, min_neg:

  Minimum numbers of reference positives and negatives required for any
  decision, including final success. Both are non-negative integers.
  Defaults of 1 and 0 retain the original rule for all endpoints. For
  specificity alone, consider `min_pos = 0` and a positive `min_neg`.

- fut:

  Probability in \[0, 1\]. At an eligible interim look without success,
  stop for binding futility if the predictive probability of meeting the
  selected endpoint criteria at maximum enrolment is strictly below this
  value. Zero disables futility.

- details:

  If `TRUE`, also return the stopping table and the decision for each
  trial.

- print_table:

  If `TRUE`, print counts by decision and sample size.

## Value

By default a one-row data frame containing the following estimates.

- `power`:

  Proportion of trials achieving early or final success.

- `stop_futility`:

  Proportion stopping for binding futility.

- `n_avg`:

  Mean sample size at stopping.

- `sens`, `spec`:

  Means of the trial-specific posterior medians at stopping.

- `mean_pos`:

  Mean number of reference positives at stopping.

- `power_mcse`, `stop_futility_mcse`, `n_avg_mcse`:

  Monte Carlo standard errors based on the sample standard deviation
  across trials divided by the square root of the number of trials.
  These are `NA` for one trial. A zero estimate for a rare outcome does
  not establish that it is impossible.

With `details = TRUE`, the result is a list with `summary` (the same
data frame), `decisions` (counts by decision and planned sample size),
and `trials` (one row per trial at stopping, including the decision).

## Details

At the first eligible look meeting all selected posterior thresholds,
the trial succeeds. Success takes precedence over futility. A trial
stopped for futility is unsuccessful even if the simulated final results
would have met the success criteria. Trials still below either minimum
at the final look are unsuccessful.

For a sensitivity-only or specificity-only design the probability of
success under the corresponding null measures type I error for that
scenario. If both criteria must be met, the null holds whenever either
test property is at or below its goal. Examine partial nulls, including
cases where the other property is well above its goal.

## Examples

``` r
fit <- multi_trial(
  sens_true = 0.90, spec_true = 0.95, prev_true = 0.20,
  n_at_looks = c(100, 200), n_trials = 20, method = "exact", seed = 123
)
result <- summarise_trials(fit, min_pos = 10, min_neg = 10, fut = 0.05,
                           details = TRUE, print_table = FALSE)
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
