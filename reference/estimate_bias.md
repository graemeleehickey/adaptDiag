# Bias, root mean squared error, and coverage at stopping

Bias, root mean squared error, and coverage at stopping

## Usage

``` r
estimate_bias(x, ...)
```

## Arguments

- x:

  A simulation or detailed trial summary.

- ...:

  Stopping rules passed to
  [`summary()`](https://rdrr.io/r/base/summary.html) for a simulation.

## Value

A data frame with one row for sensitivity and one for specificity. Bias
is the mean estimate minus the true value. The reported Monte Carlo
standard errors are for bias and coverage.

## Details

All trials contribute once at their actual stopping look, including
trials ending in futility or with too few reference cases. Estimates are
posterior medians. Coverage is the proportion of equal-tailed 95%
credible intervals containing the true value, including equality. If a
reference group is empty its posterior is the prior.

## Examples

``` r
fit <- multi_trial(0.9, 0.95, 0.2, n_at_looks = c(50, 100),
                   method = "exact", n_trials = 20, seed = 42)
estimate_bias(fit, min_pos = 5, fut = 0.05)
#>   endpoint truth        bias   bias_mcse       rmse coverage coverage_mcse
#> 1     sens  0.90 0.011684228 0.019721424 0.08675413     0.90    0.06882472
#> 2     spec  0.95 0.004501339 0.005444694 0.02415598     0.85    0.08191780
```
