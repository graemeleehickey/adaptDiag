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
  seed,
  alpha = 0.05,
  conf.level = 0.95,
  n_trials = 1000,
  endpoint = "both",
  sens_pg = 0.8,
  spec_pg = 0.8,
  min_pos = 1,
  min_neg = 0,
  fut = 0,
  method = c("exact", "mc")
)

sample_size(
  scenarios,
  n_at_looks,
  ...,
  seed,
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
  method = c("exact", "mc")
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

  Additional named arguments to
  [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
  for a single design, chosen from `prior_sens`, `prior_spec`,
  `prior_prev`, `n_mc`, and `ncores`.

- seed:

  Integer seed for the first run. Subsequent runs use consecutive seeds
  with scenarios varying fastest and candidates ordered from smallest to
  largest.

- alpha:

  Largest acceptable one-sided type I error probability.

- conf.level:

  Simultaneous one-sided confidence level across all candidate and
  scenario combinations in this call.

- n_trials:

  Number of independent trials to simulate. Must be a positive integer.

- endpoint:

  Use `"sens"` for sensitivity, `"spec"` for specificity, or `"both"`
  (the default) for co-primary endpoints. With co-primary endpoints,
  both success criteria must be met at the same analysis.

- sens_pg, spec_pg:

  Performance goals for sensitivity and specificity, each in \\\[0,
  1\]\\. For a single endpoint, the unused goal and success threshold
  are set to 1, giving zero probability of success for that endpoint.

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

  Predictive calculation, either `"exact"` (default) or `"mc"`. Both
  simulate trial outcomes. Use the same method for calibration, sizing,
  and independent assessment.

- power:

  Minimum acceptable power.

- succ_sens, succ_spec:

  Minimum posterior probabilities that sensitivity and specificity
  exceed their respective performance goals. Each threshold lies in
  \\\[0, 1\]\\ and applies at all interim and final analyses.

## Value

A list with the following components.

- `selected` gives the chosen threshold or maximum sample size. It is
  `NA` if no candidate qualifies.

- `selected_looks` gives the chosen schedule or `NULL` if none
  qualifies.

- `candidates` reports the least favourable confidence limit and whether
  each candidate meets the target.

- `results` gives one row per candidate and scenario. It records the
  design, seed, number of successes, operating characteristics, and
  one-sided confidence limit. Use `candidate_id` to match the two
  tables.

- `target`, `conf.level`, and `tail_probability` record the target
  probability, simultaneous confidence level, and tail probability per
  comparison.

For calibration, the results give the estimated type I error
(`type1_error`), its Monte Carlo standard error (`type1_error_mcse`),
and the upper limit (`type1_error_upper`). For sizing, the corresponding
columns are `power`, `power_mcse`, and `power_lower`.

## Details

Every candidate is simulated with its own posterior criteria and planned
maximum. The first eligible success or binding futility stop determines
the outcome. Each trial generates its reference counts using the
scenario prevalence. In joint designs success requires both criteria at
the same look. The null holds when either true accuracy is at or below
its performance goal. Only the supplied scenarios are assessed. Include
relevant partial nulls and prevalences explicitly.

Each limit is an exact one-sided binomial confidence limit for the
probability of success. For \\K\\ combinations, the tail probability is
\\(1-\mathrm{conf.level})/K\\. This Bonferroni adjustment covers the
search within a call. Few trials or many candidates can make the limits
too conservative for selection, even with zero observed errors or
failures.

The search evaluates every supplied candidate, without assuming
monotonic power or type I error. Sizing alone does not check type I
error. Reassess both type I error and power with fresh seeds for the
selected schedule and threshold, especially after changing the maximum
sample size or look schedule.

## Examples

``` r
# Small illustrative searches. Use many more trials for design decisions.
nulls <- data.frame(sens_true = c(0.8, 1), spec_true = c(1, 0.8), prev_true = 0.2)
cal <- calibrate_threshold(
  nulls, c(0.98, 0.999), c(50, 100, 200),
  min_pos = 5, min_neg = 10, fut = 0.05, n_trials = 250, seed = 51
)
cal$candidates
#>   candidate_id threshold worst_limit  pass
#> 1            1     0.980  0.21899020 FALSE
#> 2            2     0.999  0.03843512  TRUE
alt <- data.frame(sens_true = 0.995, spec_true = 0.995, prev_true = 0.2)
size <- sample_size(
  alt, list(c(50, 100), c(50, 100, 200)),
  succ_sens = 0.999, succ_spec = 0.999, fut = 0.05,
  min_pos = 5, min_neg = 10, n_trials = 150, seed = 61
)
size$results[c("max_n", "power", "power_lower", "n_avg")]
#> # A tibble: 2 × 4
#>   max_n power power_lower n_avg
#>   <dbl> <dbl>       <dbl> <dbl>
#> 1   100 0.747       0.669   95 
#> 2   200 1           0.976  113.
```
