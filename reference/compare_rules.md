# Compare stopping rules for a diagnostic trial

Compare every combination of futility thresholds and reference-count
minima with the first combination. Supply design parameters by name to
calculate the differences numerically, or pass a simulation to compare
decisions on the same trials.

## Usage

``` r
compare_rules(
  fit = NULL,
  fut = 0,
  min_pos = 1,
  min_neg = 0,
  ...,
  sens_true = NULL,
  spec_true = NULL,
  prev_true = NULL,
  n_at_looks = NULL,
  evaluation = c("numerical", "simulation"),
  seed = NULL
)
```

## Arguments

- fit:

  Optional result of
  [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).
  Supplying `fit` selects paired simulation comparisons. In this case,
  supply only the stopping rules.

- fut, min_pos, min_neg:

  Vectors of stopping rules as in
  [`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md).
  The first value of each defines the reference rule.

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

- sens_true, spec_true, prev_true:

  Numeric vectors of true sensitivity, specificity, and prevalence.
  Every combination is evaluated.

- n_at_looks:

  One vector of planned cumulative enrolments or a list of such
  schedules.

- evaluation:

  Use `"numerical"` (default) for numerical evaluation or `"simulation"`
  to simulate trial data with
  [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).

- seed:

  Integer seed for the first scenario, required for simulation only.
  Subsequent scenarios use consecutive seeds.

## Value

With design inputs, the rows of
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
with `power_change`, `futility_change`, and `n_saved`. Numerical
comparisons also give `change_bound` and `n_saved_bound` for the errors
due to truncation.

Simulation gives paired Monte Carlo standard errors and the counts of
trials that gain or lose success relative to the reference (`gained` and
`lost`). These counts cannot in general be obtained from the marginal
probabilities. With `fit`, the original data frame of rules,
[`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
estimates, and paired comparisons is returned.

## Details

With design inputs, the reference is taken separately within each
scenario. The order of scenarios and rules is the same as in
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md).
With `evaluation = "simulation"`, each scenario is simulated once and
all its rules are applied to the same trials.

A positive `power_change` or `futility_change` denotes an increase in
the probability of success or futility relative to the reference. Under
a null scenario, `power_change` is the change in type I error. A
positive `n_saved` denotes lower mean enrolment.

Numerical evaluation uses differences of marginal probabilities and
means. Apart from floating-point error, the absolute error in a
probability difference is at most the sum of the two truncation bounds.
Multiplying this sum by maximum enrolment gives the corresponding bound
for `n_saved`. Both bounds are zero for the reference row.

## Examples

``` r
rules <- compare_rules(
  sens_true = 0.9, spec_true = 0.95, prev_true = c(0.2, 0.3),
  n_at_looks = c(50, 100), fut = c(0, 0.05, 0.10), min_pos = 5
)
rules[c("prev_true", "fut", "power", "power_change", "n_avg", "n_saved")]
#> # A tibble: 6 × 6
#>   prev_true   fut power power_change n_avg n_saved
#>       <dbl> <dbl> <dbl>        <dbl> <dbl>   <dbl>
#> 1       0.2  0    0.504      0        83.0    0   
#> 2       0.2  0.05 0.497     -0.00640  72.6   10.4 
#> 3       0.2  0.1  0.494     -0.0102   70.4   12.6 
#> 4       0.3  0    0.567      0        84.1    0   
#> 5       0.3  0.05 0.561     -0.00642  77.1    7.01
#> 6       0.3  0.1  0.552     -0.0158   74.0   10.0 

fit <- multi_trial(0.9, 0.95, 0.2, n_at_looks = c(50, 100),
                   n_trials = 20, seed = 42)
compare_rules(fit, fut = c(0, 0.05, 0.10), min_pos = c(5, 10))
#>    fut min_pos min_neg power stop_futility n_avg      sens      spec mean_pos
#> 1 0.00       5       0  0.50          0.00  80.0 0.9239410 0.9525820    15.90
#> 2 0.05       5       0  0.50          0.15  72.5 0.9116842 0.9545013    14.65
#> 3 0.10       5       0  0.45          0.30  65.0 0.9076767 0.9538830    12.90
#> 4 0.00      10       0  0.40          0.00  95.0 0.9101563 0.9530013    19.05
#> 5 0.05      10       0  0.40          0.10  90.0 0.9021903 0.9544541    18.10
#> 6 0.10      10       0  0.40          0.20  85.0 0.9016724 0.9554139    16.80
#>   power_mcse stop_futility_mcse n_avg_mcse power_change power_change_mcse
#> 1  0.1147079         0.00000000   5.619515         0.00        0.00000000
#> 2  0.1147079         0.08191780   5.706644         0.00        0.00000000
#> 3  0.1141329         0.10513150   5.256575        -0.05        0.05000000
#> 4  0.1123903         0.00000000   3.441236        -0.10        0.06882472
#> 5  0.1123903         0.06882472   4.588315        -0.10        0.06882472
#> 6  0.1123903         0.09176629   5.256575        -0.10        0.06882472
#>   futility_change futility_change_mcse n_saved n_saved_mcse gained lost
#> 1            0.00           0.00000000     0.0     0.000000      0    0
#> 2            0.15           0.08191780     7.5     4.095890      0    0
#> 3            0.30           0.10513150    15.0     5.256575      0    1
#> 4            0.00           0.00000000   -15.0     5.256575      0    2
#> 5            0.10           0.06882472   -10.0     6.882472      0    2
#> 6            0.20           0.09176629    -5.0     8.029551      0    2
```
