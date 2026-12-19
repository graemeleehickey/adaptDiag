# Inspect simulations and summarise operating characteristics

[`summary()`](https://rdrr.io/r/base/summary.html) applies stopping
rules to a simulation. The result is the same as
[`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
with `details = TRUE` and `print_table = FALSE`. Methods for a detailed
result reuse its stored rules.

## Usage

``` r
tidy(x, ...)

glance(x, ...)

augment(x, ...)

# S3 method for class 'adapt_diag_sim'
print(x, ...)

# S3 method for class 'adapt_diag_summary'
print(x, ...)

# S3 method for class 'adapt_diag_sim'
summary(object, min_pos = 1, fut = 0, min_neg = 0, ...)

# S3 method for class 'adapt_diag_summary'
summary(object, ...)

# S3 method for class 'adapt_diag_sim'
glance(x, ...)

# S3 method for class 'adapt_diag_summary'
glance(x, ...)

# S3 method for class 'adapt_diag_sim'
tidy(x, conf.int = FALSE, conf.level = 0.95, ...)

# S3 method for class 'adapt_diag_summary'
tidy(x, conf.int = FALSE, conf.level = 0.95, ...)

# S3 method for class 'adapt_diag_sim'
augment(x, ...)

# S3 method for class 'adapt_diag_summary'
augment(x, ...)
```

## Arguments

- ...:

  For simulations, additional arguments to
  [`summary()`](https://rdrr.io/r/base/summary.html) specify the
  stopping rules. Unused arguments to detailed summaries are rejected.

- object, x:

  A simulation from
  [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
  or its detailed summary.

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

- conf.int:

  Include pointwise confidence intervals for Monte Carlo estimates.

- conf.level:

  Confidence level for each interval.

## Value

Printing returns the input invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) returns an
`adapt_diag_summary`. The three broom methods return tibbles with one
row per operating characteristic (`tidy`), per design (`glance`), or per
trial and look (`augment`).

## Details

`tidy()` reports Monte Carlo standard errors across independent trials.
Optional intervals are exact binomial intervals for probabilities and
approximate Student t intervals for means. With one trial, standard
errors and intervals for means are missing. These intervals describe
simulation uncertainty. The trial-specific credible intervals are
available in `augment()`.

`glance()` includes the effective design, stopping rules, and operating
characteristics. The priors and look schedule occupy list columns. The
column `power` estimates the success probability, including under null
scenarios where it estimates type I error.

`augment()` keeps all planned looks. The last observed row for each
trial has `.stopped = TRUE`, including final non-success. For later
simulated looks `.after_stop = TRUE` and both `.eligible` and
`.decision` are missing.

## Examples

``` r
fit <- multi_trial(0.9, 0.95, 0.2, n_at_looks = c(50, 100),
                   n_trials = 20, method = "exact", seed = 42)
fit
#> Diagnostic trial simulation (both)
#> Trials: 20   Planned enrolment: 50, 100 
#> True sensitivity: 0.9   Specificity: 0.95   Prevalence: 0.2 
#> Sensitivity goal: 0.8   Posterior threshold: 0.95 
#> Specificity goal: 0.8   Posterior threshold: 0.95 
#> Prediction: exact 
#> Seed: 42 
result <- summary(fit, min_pos = 5, fut = 0.05)
result
#> Diagnostic trial simulation (both)
#> Trials: 20   Planned enrolment: 50, 100 
#> True sensitivity: 0.9   Specificity: 0.95   Prevalence: 0.2 
#> Sensitivity goal: 0.8   Posterior threshold: 0.95 
#> Specificity goal: 0.8   Posterior threshold: 0.95 
#> Prediction: exact 
#> Seed: 42 
#> Minimum positives: 5   Minimum negatives: 0   Futility: 0.05 
#> 
#>                    n
#> decision            50 100
#>   early win          8   0
#>   late win           0   2
#>   no stopping        0   7
#>   stop for futility  3   0
#> 
#>  power stop_futility n_avg      sens      spec mean_pos power_mcse
#>    0.5          0.15  72.5 0.9116842 0.9545013    14.65  0.1147079
#>  stop_futility_mcse n_avg_mcse
#>           0.0819178   5.706644
tidy(result, conf.int = TRUE)
#> # A tibble: 6 × 5
#>   term          estimate std.error conf.low conf.high
#>   <chr>            <dbl>     <dbl>    <dbl>     <dbl>
#> 1 power            0.5     0.115     0.272      0.728
#> 2 stop_futility    0.15    0.0819    0.0321     0.379
#> 3 n_avg           72.5     5.71     60.6       84.4  
#> 4 sens             0.912   0.0197    0.870      0.953
#> 5 spec             0.955   0.00544   0.943      0.966
#> 6 mean_pos        14.6     1.58     11.4       17.9  
glance(result)
#> # A tibble: 1 × 32
#>   sens_true spec_true prev_true endpoint sens_pg spec_pg prior_sens prior_spec
#>       <dbl>     <dbl>     <dbl> <chr>      <dbl>   <dbl> <list>     <list>    
#> 1       0.9      0.95       0.2 both         0.8     0.8 <dbl [2]>  <dbl [2]> 
#> # ℹ 24 more variables: prior_prev <list>, succ_sens <dbl>, succ_spec <dbl>,
#> #   n_at_looks <list>, n_mc <int>, n_trials <dbl>, seed <dbl>, ncores <dbl>,
#> #   method <chr>, min_pos <dbl>, min_neg <dbl>, fut <dbl>, max_n <dbl>,
#> #   successes <int>, early_success <dbl>, power <dbl>, stop_futility <dbl>,
#> #   n_avg <dbl>, sens <dbl>, spec <dbl>, mean_pos <dbl>, power_mcse <dbl>,
#> #   stop_futility_mcse <dbl>, n_avg_mcse <dbl>
head(augment(result)[c("trial", "n", ".eligible", ".decision", ".after_stop")])
#> # A tibble: 6 × 5
#>   trial     n .eligible .decision   .after_stop
#>   <int> <dbl> <lgl>     <chr>       <lgl>      
#> 1     1    50 TRUE      early win   FALSE      
#> 2     1   100 NA        NA          TRUE       
#> 3     2    50 TRUE      continue    FALSE      
#> 4     2   100 TRUE      no stopping FALSE      
#> 5     3    50 TRUE      early win   FALSE      
#> 6     3   100 NA        NA          TRUE       
```
