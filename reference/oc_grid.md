# Evaluate a grid of diagnostic trial scenarios

Calculate operating characteristics for all combinations of test
accuracy, prevalence, design settings, and stopping rules. The default
uses
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
without simulating trials.

## Usage

``` r
oc_grid(
  sens_true,
  spec_true,
  prev_true,
  n_at_looks,
  ...,
  evaluation = c("numerical", "simulation"),
  seed = NULL,
  fut = 0,
  min_pos = 1,
  min_neg = 0
)
```

## Arguments

- sens_true, spec_true, prev_true:

  Numeric vectors of true sensitivity, specificity, and prevalence.
  Every combination is evaluated.

- n_at_looks:

  One vector of planned cumulative enrolments or a list of such
  schedules.

- ...:

  Additional fully named design arguments as in
  [`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
  or
  [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).
  Use vectors to vary scalar settings such as `endpoint`, `sens_pg`,
  `succ_sens`, or `method`. Supply a pair of shape parameters for each
  prior or a list of pairs to vary it. Numerical evaluation accepts
  `tol` and an optional `joint_prediction` function. Simulation accepts
  `n_trials` and `ncores`.

- evaluation:

  Use `"numerical"` (default) for numerical evaluation or `"simulation"`
  to simulate trial data with
  [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).

- seed:

  Integer seed for the first scenario, required for simulation only.
  Subsequent scenarios use consecutive seeds.

- fut, min_pos, min_neg:

  Vectors of stopping rules as in
  [`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md).
  Every combination is assessed for each scenario.

## Value

A tibble with one row per scenario and stopping rule. The schedule and
priors are list columns. Numerical results include a `scenario` number
and the summary from
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md),
including `truncation_bound`. With simulation the result is identical to
[`sim_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/sim_grid.md),
with a `simulation` number, seed, and Monte Carlo standard errors. Under
a null scenario, `power` is the type I error rate.

## Details

The prediction method is independent of the evaluation method. Exact
prediction is the default. With `method = "mc"`, numerical evaluation
averages over the variation from `n_mc` predictive draws without using
random numbers. Simulation generates the draws. Use
`method = c("exact", "mc")` to evaluate both.

Numerical evaluation calculates all prevalences together for each
combination of the other settings and stopping rules. With positive
`tol`, the retained count ranges can therefore differ slightly from
those in separate calculations. See
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
for the truncation bound and memory requirements.

Scenario order follows
[`expand.grid()`](https://rdrr.io/r/base/expand.grid.html) with
sensitivity varying fastest, followed by specificity, prevalence, the
analysis schedule, and further arguments in the order supplied. Within a
scenario, `fut` varies fastest, followed by `min_pos` and `min_neg`. All
rules in a simulated scenario use the same trials. Use
[`compare_rules()`](https://graemeleehickey.github.io/adaptDiag/reference/compare_rules.md)
for differences relative to the first rule.

## Examples

``` r
grid <- oc_grid(
  c(0.8, 0.9), 0.95, c(0.1, 0.2), list(c(25, 50), c(25, 50, 75)),
  min_pos = 5, fut = c(0, 0.05)
)
grid[c("scenario", "sens_true", "prev_true", "max_n", "fut", "power", "n_avg")]
#> # A tibble: 16 × 7
#>    scenario sens_true prev_true max_n   fut power n_avg
#>       <int>     <dbl>     <dbl> <dbl> <dbl> <dbl> <dbl>
#>  1        1       0.8       0.1    50  0    0.143  49.5
#>  2        1       0.8       0.1    50  0.05 0.143  47.8
#>  3        2       0.9       0.1    50  0    0.287  49.0
#>  4        2       0.9       0.1    50  0.05 0.287  48.0
#>  5        3       0.8       0.2    50  0    0.187  47.3
#>  6        3       0.8       0.2    50  0.05 0.187  38.2
#>  7        4       0.9       0.2    50  0    0.428  44.4
#>  8        4       0.9       0.2    50  0.05 0.427  39.3
#>  9        5       0.8       0.1    75  0    0.224  70.9
#> 10        5       0.8       0.1    75  0.05 0.224  59.9
#> 11        6       0.9       0.1    75  0    0.456  66.8
#> 12        6       0.9       0.1    75  0.05 0.456  60.2
#> 13        7       0.8       0.2    75  0    0.209  67.6
#> 14        7       0.8       0.2    75  0.05 0.208  45.8
#> 15        8       0.9       0.2    75  0    0.505  58.7
#> 16        8       0.9       0.2    75  0.05 0.501  48.3
oc_grid(0.9, 0.95, 0.2, c(25, 50), fut = 0.05,
        evaluation = "simulation", n_trials = 20, seed = 42)
#> # A tibble: 1 × 33
#>   simulation sens_true spec_true prev_true endpoint sens_pg spec_pg prior_sens
#>        <int>     <dbl>     <dbl>     <dbl> <chr>      <dbl>   <dbl> <list>    
#> 1          1       0.9      0.95       0.2 both         0.8     0.8 <dbl [2]> 
#> # ℹ 25 more variables: prior_spec <list>, prior_prev <list>, succ_sens <dbl>,
#> #   succ_spec <dbl>, n_at_looks <list>, n_mc <int>, n_trials <dbl>, seed <dbl>,
#> #   ncores <dbl>, method <chr>, min_pos <dbl>, min_neg <dbl>, fut <dbl>,
#> #   max_n <dbl>, successes <int>, early_success <dbl>, power <dbl>,
#> #   stop_futility <dbl>, n_avg <dbl>, sens <dbl>, spec <dbl>, mean_pos <dbl>,
#> #   power_mcse <dbl>, stop_futility_mcse <dbl>, n_avg_mcse <dbl>
```
