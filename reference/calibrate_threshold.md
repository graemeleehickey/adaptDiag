# Search for a posterior threshold or maximum adaptive sample size

`calibrate_threshold()` selects the lowest supplied common posterior
threshold whose upper limits for type I error are at most `alpha` in
every specified null scenario. `sample_size()` selects the smallest
supplied maximum enrolment whose lower limits for power reach the target
in every specified alternative scenario.

## Usage

``` r
calibrate_threshold(
  scenarios,
  thresholds,
  n_at_looks,
  ...,
  seed = NULL,
  alpha = 0.05,
  conf.level = 0.95,
  n_trials = 1000,
  endpoint = "both",
  sens_pg = 0.8,
  spec_pg = 0.8,
  min_pos = 1,
  min_neg = 0,
  fut = 0,
  method = c("exact", "mc"),
  evaluation = c("numerical", "simulation")
)

sample_size(
  scenarios,
  n_at_looks,
  ...,
  seed = NULL,
  power = 0.9,
  conf.level = 0.95,
  n_trials = 1000,
  endpoint = "both",
  sens_pg = 0.8,
  spec_pg = 0.8,
  succ_sens = 0.95,
  succ_spec = 0.95,
  min_pos = 1,
  min_neg = 0,
  fut = 0,
  method = c("exact", "mc"),
  evaluation = c("numerical", "simulation")
)
```

## Arguments

- scenarios:

  A data frame with numeric columns `sens_true`, `spec_true`, and
  `prev_true`. Each row is one scenario. An optional `scenario` column
  supplies unique labels. Supply null scenarios for calibration and
  alternatives for sizing.

- thresholds:

  Vector of candidate posterior probabilities. For joint success the
  same threshold applies to both endpoints.

- n_at_looks:

  For calibration, one vector of strictly increasing cumulative sample
  sizes. For sizing, a list of such schedules. When schedules have the
  same maximum, the first qualifying schedule in the supplied order
  takes priority. A single vector represents one schedule.

- ...:

  Further named arguments for all candidates. Both approaches accept
  `prior_sens`, `prior_spec`, `prior_prev`, and `n_mc`. Simulation also
  accepts `ncores`. Numerical evaluation also accepts `tol` and
  `joint_prediction`.

- seed:

  Integer seed required for simulation. Runs use consecutive seeds
  starting at `seed`, with scenarios varying fastest and candidates
  ordered from smallest to largest.

- alpha:

  Largest acceptable one-sided type I error probability.

- conf.level:

  Simultaneous one-sided confidence level across all simulated candidate
  and scenario combinations in this call.

- n_trials:

  Number of independent trials to simulate per candidate and scenario.

- endpoint:

  Use `"sens"` for sensitivity, `"spec"` for specificity, or `"both"`
  (the default) for co-primary endpoints. With co-primary endpoints,
  both success criteria must be met at the same analysis.

- sens_pg, spec_pg:

  Performance goals in \\\[0,1\]\\. For a single endpoint, the other
  goal and success threshold are ignored.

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

- method:

  Use `"exact"` (default) or `"mc"` for prediction at interim analyses.
  With numerical evaluation, `"mc"` averages over the distribution of
  the number of successful predictive draws without generating random
  numbers.

- evaluation:

  Use `"numerical"` (default) or `"simulation"`. Simulation requires a
  `seed`.

- power:

  Minimum acceptable power.

- succ_sens, succ_spec:

  Minimum posterior probabilities that sensitivity and specificity
  exceed their respective performance goals. Each threshold lies in
  \\\[0, 1\]\\ and applies at every analysis. A threshold of 0 is always
  met. A threshold of 1 is met only for a goal of 0, even if a posterior
  probability rounds to 1.

## Value

A list with the following components.

- `selected` gives the chosen threshold or maximum sample size. It is
  `NA` if no candidate qualifies.

- `selected_looks` gives the chosen schedule or `NULL` if none
  qualifies.

- `candidates` reports the largest upper limit for type I error or the
  smallest lower limit for power (`worst_limit`) and whether each
  candidate meets the target (`pass`).

- `results` gives the design and operating characteristics for each
  candidate and scenario. Use `candidate_id` to match the two tables.

- `target` and `evaluation` record the target probability and the
  approach used to evaluate candidates.

- `conf.level` and `tail_probability` give the simultaneous confidence
  level and tail probability per comparison for simulation. Both are
  `NULL` for numerical evaluation.

Calibration reports `type1_error` and `type1_error_upper`. Sizing
reports `power` and `power_lower`. Numerical results include
`truncation_bound`. Simulated results include the seed, number of
successes, and Monte Carlo standard errors.

## Details

Each candidate is evaluated with its own posterior criteria and planned
maximum. The first eligible success or binding futility stop determines
the outcome. Set `fut = 0` to ignore futility. For co-primary endpoints,
success requires both criteria at the same analysis. The null holds when
either true accuracy is at or below its performance goal. Include
relevant partial nulls and prevalences explicitly.

Numerical evaluation with
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
counts paths omitted by truncation as failures. Calibration uses
`min(1, type1_error + truncation_bound)` for each scenario, allowing
every omitted path to succeed. Sizing uses the calculated `power`
directly as a lower bound. Use a smaller `tol` (default `1e-12`) near a
target, or `tol = 0` to retain all paths where memory permits. Scenarios
with the same true sensitivity and specificity are evaluated together
across prevalences.

The reported numerical bounds account for truncation only. To allow for
rounding at equality, the search compares each bound with its target
\\p\\ using a tolerance of \\8\epsilon \min(p, 1-p)\\, where
\\\epsilon\\ is machine precision. This allowance does not change the
reported bounds.

To simulate trials, set `evaluation = "simulation"` and supply a `seed`.
If you omit `evaluation` and supply `seed`, `n_trials`, `conf.level`, or
`ncores`, the search warns that these arguments are ignored and proceeds
numerically.

With simulation, each limit is an exact one-sided binomial confidence
limit for the probability of success. For \\K\\ combinations, the tail
probability is \\(1-\mathrm{conf.level})/K\\. This Bonferroni adjustment
covers the search within a call. Few trials or many candidates can make
the limits too conservative for selection, even with zero observed
errors or failures.

The search evaluates every supplied candidate without assuming monotonic
power or type I error. Selection applies only to the supplied scenarios.
Sizing alone does not check type I error. Reassess both operating
characteristics for the selected schedule and threshold, using fresh
seeds for independent simulations.

## See also

[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md),
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md),
[`binom_sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/binom_sample_size.md)

## Examples

``` r
# Numerical calibration under two partial nulls, followed by sizing.
nulls <- data.frame(sens_true = c(0.8, 1), spec_true = c(1, 0.8), prev_true = 0.2)
cal <- calibrate_threshold(
  nulls, c(0.98, 0.999), c(50, 100, 200),
  min_pos = 5, min_neg = 10, fut = 0.05
)
cal$candidates
#>   candidate_id threshold worst_limit  pass
#> 1            1     0.980  0.13723211 FALSE
#> 2            2     0.999  0.01227247  TRUE
alt <- data.frame(sens_true = 0.995, spec_true = 0.995, prev_true = 0.2)
size <- sample_size(
  alt, list(c(50, 100), c(50, 100, 200)),
  succ_sens = cal$selected, succ_spec = cal$selected, fut = 0.05,
  min_pos = 5, min_neg = 10
)
size$results[c("max_n", "power", "power_lower", "n_avg")]
#> # A tibble: 2 × 4
#>   max_n power power_lower n_avg
#>   <dbl> <dbl>       <dbl> <dbl>
#> 1   100 0.775       0.775  95.2
#> 2   200 0.976       0.976 119. 

# A small illustrative simulation. Use more trials for design decisions.
sim <- calibrate_threshold(
  nulls, c(0.98, 0.999), c(50, 100, 200),
  min_pos = 5, min_neg = 10, fut = 0.05,
  evaluation = "simulation", n_trials = 250, seed = 51
)
sim$candidates
#>   candidate_id threshold worst_limit  pass
#> 1            1     0.980  0.21899020 FALSE
#> 2            2     0.999  0.03843512  TRUE
```
