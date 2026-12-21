# Simulate a grid of diagnostic trial scenarios

This function retains the original simulation interface and is
equivalent to
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
with `evaluation = "simulation"`.

## Usage

``` r
sim_grid(
  sens_true,
  spec_true,
  prev_true,
  n_at_looks,
  ...,
  seed,
  fut = 0,
  min_pos = 1,
  min_neg = 0
)
```

## Arguments

- sens_true, spec_true, prev_true:

  Vectors of true sensitivity, specificity, and prevalence. Every
  combination is evaluated.

- n_at_looks:

  One vector of planned cumulative enrolments or a list of such vectors.

- ...:

  Further named arguments to
  [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).
  Supply vectors for alternative scalar settings and a list of pairs to
  vary a prior. Prediction is exact by default. Set `method = "mc"` for
  Monte Carlo prediction or `method = c("exact", "mc")` to include both
  methods in the grid.

- seed:

  Integer seed for the first simulation. Later simulations use
  consecutive seeds in grid order, with sensitivity varying fastest.
  Each row records its seed.

- fut, min_pos, min_neg:

  Vectors of stopping rules as in
  [`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md).
  The first value of each defines the reference rule.

## Value

A tibble with one row per combination, including design settings, the
simulation number, and the results from
[trial_methods](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md)
returned by
[`glance()`](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md).

## Details

Each combination of simulation settings is run once. All stopping rules
for that combination are applied to the same trials. Use
[`compare_rules()`](https://graemeleehickey.github.io/adaptDiag/reference/compare_rules.md)
for paired contrasts. Use
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
with the recorded seed and settings to recover individual trial data.

The grid always simulates trial data. The `method` argument controls
prediction at interim analyses. Supplying `n_mc` without `method` gives
one warning if any schedule includes an interim analysis. Prediction
remains exact and each combination retains its own seed. For numerical
evaluation of a grid use
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md).

## Examples

``` r
grid <- sim_grid(c(0.8, 0.9), 0.95, c(0.1, 0.2), c(50, 100),
                 n_trials = 20, seed = 42, fut = c(0, 0.05))
grid[c("simulation", "seed", "sens_true", "prev_true", "fut", "power", "n_avg")]
#> # A tibble: 8 × 7
#>   simulation  seed sens_true prev_true   fut power n_avg
#>        <int> <dbl>     <dbl>     <dbl> <dbl> <dbl> <dbl>
#> 1          1    42       0.8       0.1  0     0.3   90  
#> 2          1    42       0.8       0.1  0.05  0.3   67.5
#> 3          2    43       0.9       0.1  0     0.55  75  
#> 4          2    43       0.9       0.1  0.05  0.55  57.5
#> 5          3    44       0.8       0.2  0     0.1   97.5
#> 6          3    44       0.8       0.2  0.05  0.1   72.5
#> 7          4    45       0.9       0.2  0     0.6   80  
#> 8          4    45       0.9       0.2  0.05  0.6   67.5
```
