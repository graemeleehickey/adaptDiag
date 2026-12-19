# Compare stopping rules on the same trials

Apply every combination of the supplied futility thresholds and
reference-count minima to one simulation. The first combination is the
reference.

## Usage

``` r
compare_rules(fit, fut = 0, min_pos = 1, min_neg = 0)
```

## Arguments

- fit:

  A result of
  [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).

- fut, min_pos, min_neg:

  Vectors of stopping rules as in
  [`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md).
  The first value of each defines the reference rule.

## Value

A data frame with one row per rule, the operating characteristics from
[`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md),
paired contrasts and their Monte Carlo standard errors, and counts of
successes gained and lost relative to the reference.

## Details

Differences and their Monte Carlo standard errors use paired trial
outcomes. A positive `n_saved` denotes lower mean enrolment than the
reference. A positive `power_change` or `futility_change` denotes a
higher probability than the reference. Zero observed discordances do not
establish equivalence.

## Examples

``` r
fit <- multi_trial(0.9, 0.95, 0.2, n_at_looks = c(50, 100),
                   method = "exact", n_trials = 20, seed = 42)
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
