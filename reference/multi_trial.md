# Simulate Bayesian adaptive diagnostic trials

Simulate paired results for an index test and a reference standard. The
analysis is performed at every planned look, including those after a
potential stopping decision. Use
[`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
to compare stopping rules on the same simulated trials.

## Usage

``` r
multi_trial(
  sens_true,
  spec_true,
  prev_true,
  endpoint = "both",
  sens_pg = 0.8,
  spec_pg = 0.8,
  prior_sens = c(0.1, 0.1),
  prior_spec = c(0.1, 0.1),
  prior_prev = c(0.1, 0.1),
  succ_sens = 0.95,
  succ_spec = 0.95,
  n_at_looks,
  n_mc = 10000,
  n_trials = 1000,
  seed = NULL,
  ncores = 1L,
  method = c("exact", "mc")
)
```

## Arguments

- sens_true, spec_true:

  True sensitivity and specificity of the index test, each in \\\[0,
  1\]\\.

- prev_true:

  Prevalence, defined as the probability of a positive reference test,
  in \\\[0, 1\]\\.

- endpoint:

  Use `"sens"` for sensitivity, `"spec"` for specificity, or `"both"`
  (the default) for co-primary endpoints. With co-primary endpoints,
  both success criteria must be met at the same analysis.

- sens_pg, spec_pg:

  Performance goals for sensitivity and specificity, each in \\\[0,
  1\]\\. For a single endpoint, the unused goal and success threshold
  are set to 1, giving zero probability of success for that endpoint.

- prior_sens, prior_spec, prior_prev:

  Positive, finite shape parameters for the independent beta priors on
  sensitivity, specificity, and prevalence, respectively. Each pair
  defaults to `c(0.1, 0.1)`. See Details.

- succ_sens, succ_spec:

  Minimum posterior probabilities that sensitivity and specificity
  exceed their respective performance goals. Each threshold lies in
  \\\[0, 1\]\\ and applies at every analysis. A threshold of 0 is always
  met. A threshold of 1 is met only for a goal of 0, even if a posterior
  probability rounds to 1.

- n_at_looks:

  Strictly increasing vector of positive integers giving the cumulative
  sample size at each analysis. The last value is the maximum sample
  size. A single value specifies a fixed sample size.

- n_mc:

  Number of predictive draws per interim analysis. Must be a positive
  integer for Monte Carlo prediction. Ignored for exact prediction or a
  single analysis.

- n_trials:

  Number of independent trials to simulate. Must be a positive integer.

- seed:

  Optional integer seed for the simulations. The default `NULL` uses the
  current random number generator state.

- ncores:

  Maximum number of workers. The default is `1L` for sequential
  simulation. The number of workers cannot exceed `n_trials`.

- method:

  Use `"exact"` (default) to sum over the beta-binomial distributions or
  `"mc"` for Monte Carlo prediction. Both methods simulate the observed
  trial data. If an interim analysis is planned, supplying `n_mc`
  without `method` gives a warning and retains exact prediction.

## Value

An `adapt_diag_sim` list returned invisibly with the original `call`,
the argument values used (`args`), and a data frame (`sims`) with one
row per trial at each analysis. The columns of `sims` are described
below.

- `trial`, `stage`, and `n` identify the trial, analysis number, and
  cumulative sample size, respectively.

- `tp`, `tn`, `fp`, and `fn` give the cumulative numbers of true
  positives, true negatives, false positives, and false negatives.

- `pp_sens` and `pp_spec` are the posterior probabilities of exceeding
  the respective performance goals.

- `ppp_succ_sens`, `ppp_succ_spec`, and `ppp_succ_both` are the
  predictive probabilities of success for sensitivity, specificity, and
  both endpoints jointly. All three are `NA` at the final analysis.

- `sens_hat` and `spec_hat` are the posterior medians of sensitivity and
  specificity.

- `sens_CrI2.5` and `sens_CrI97.5` give the limits of the equal-tailed
  95% credible interval for sensitivity. `spec_CrI2.5` and
  `spec_CrI97.5` give the corresponding limits for specificity.

## Details

Both test results are assumed to be available for each participant at
analysis. Reference status follows a Bernoulli distribution with
probability `prev_true`. The probability of correct classification is
`sens_true` for reference positives and `spec_true` for reference
negatives.

Let \\\theta\\ denote sensitivity or specificity, and let \\x\\ of the
\\m\\ participants in the corresponding reference group be correctly
classified. With a \\\mathrm{Beta}(a,b)\\ prior, the posterior
distribution is \$\$\theta \mid x,m \sim \mathrm{Beta}(a+x,b+m-x).\$\$
The success criterion is \\P(\theta \> g \mid x,m) \ge c\\, where \\g\\
is the performance goal and \\c\\ is the posterior probability
threshold.

The default Beta(0.1, 0.1) prior assigns approximately 64% of its mass
below 0.01 or above 0.99. For comparison, the Jeffreys prior for a
binomial probability is Beta(0.5, 0.5), and the uniform prior is Beta(1,
1). The choice of prior is particularly important when a reference group
is small. If the group is empty, the posterior equals the prior.

## Predictive probability of success

Suppose that \\y\\ of the first \\n\\ participants are reference
positive and that a further \\r\\ participants would be recruited by the
final analysis. The predictive distribution of the number of additional
reference positives is \$\$K \mid y,n \sim
\mathrm{BetaBinomial}(r,a_0+y,b_0+n-y),\$\$ where \\a_0\\ and \\b_0\\
are the prior shape parameters for prevalence. Conditional on \\K=k\\,
the additional numbers of true positives and true negatives are
independent beta-binomial random variables with sizes \\k\\ and \\r-k\\
and the corresponding posterior shape parameters.

For each possible final denominator, the exact calculation identifies
the minimum number of correct classifications required for success. Let
\\S_k\\ and \\C_k\\ denote the conditional probabilities of meeting the
sensitivity and specificity criteria, respectively, given \\K=k\\. The
joint predictive probability of success at the maximum sample size is
\$\$\sum\_{k=0}^{r} P(K=k \mid y,n) S_k C_k.\$\$ As both endpoints
depend on the same reference count, multiplying the marginal predictive
probabilities generally gives a different result.

Within a simulation, exact prediction reuses the weights for a given
analysis and reference-positive count. It also reuses the conditional
probabilities when the number of errors for that endpoint is the same.
Each worker stores up to 64 MiB of numeric values in at most 32,768
entries, excluding R object overhead. The stored values are discarded
after the simulation.

Monte Carlo prediction uses paired draws from the same predictive
distributions. When there are enough draws to justify calculating the
success cutoffs in advance, each draw is assessed against the minimum
correct count for its final denominator. Otherwise the posterior
probabilities are calculated directly. Monte Carlo error near the
futility threshold can affect the stopping decision. Use the same method
and, where applicable, the same number of predictive draws when
calibrating and evaluating a design.

The prediction assumes recruitment continues to the maximum sample size,
irrespective of subsequent interim decisions. The minimum reference
counts specified in
[`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
determine when a decision can be made. Once attained, these minima
remain satisfied at all later analyses.

## Random number streams

Each simulated trial has its own random number stream. For a given seed
and random number generator settings, sequential and parallel
simulations give identical results. For parallel simulation, the
function starts a local socket cluster and closes it on completion.

## See also

[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
for numerical evaluation without simulation,
[`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
for stopping decisions,
[trial_methods](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md)
for summaries and broom methods,
[trial_plots](https://graemeleehickey.github.io/adaptDiag/reference/trial_plots.md)
for plots, and
[`compare_rules()`](https://graemeleehickey.github.io/adaptDiag/reference/compare_rules.md)
to compare stopping rules.

## Examples

``` r
fit <- multi_trial(
  sens_true = 0.90,
  spec_true = 0.95,
  prev_true = 0.20,
  n_at_looks = c(100, 200),
  n_trials = 10,
  seed = 123
)
head(fit$sims)
#>   stage   pp_sens   pp_spec ppp_succ_sens ppp_succ_spec ppp_succ_both tp  tn fp
#> 1     1 0.9089789 0.9999633     0.6275139     0.9999239    0.62746672 18  76  4
#> 2     2 0.9195026 1.0000000            NA            NA            NA 36 154  5
#> 3     1 0.5670859 0.9998892     0.0552518     0.9997235    0.05523725 21  70  4
#> 4     2 0.7541592 0.9999995            NA            NA            NA 36 147 10
#> 5     1 0.9910433 0.9999899     0.9597920     0.9999837    0.95977630 22  74  3
#> 6     2 0.9735772 1.0000000            NA            NA            NA 38 151  7
#>   fn  sens_hat sens_CrI2.5 sens_CrI97.5  spec_hat spec_CrI2.5 spec_CrI97.5   n
#> 1  2 0.9090265   0.7346552    0.9854032 0.9525762   0.8914779    0.9854141 100
#> 2  5 0.8823079   0.7612651    0.9568921 0.9699070   0.9356426    0.9893012 200
#> 3  5 0.8131811   0.6369765    0.9298513 0.9487069   0.8829376    0.9842020 100
#> 4  7 0.8408496   0.7129928    0.9290194 0.9375940   0.8926347    0.9684250 200
#> 5  1 0.9649498   0.8387010    0.9983272 0.9637589   0.9064130    0.9912259 100
#> 6  4 0.9091913   0.7983880    0.9716242 0.9570280   0.9179333    0.9815061 200
#>   trial
#> 1     1
#> 2     1
#> 3     2
#> 4     2
#> 5     3
#> 6     3
summarise_trials(fit, min_pos = 15, fut = 0.05)
#>              n
#> decision      100 200
#>   early win     6   0
#>   late win      0   2
#>   no stopping   0   2
#>   power stop_futility n_avg      sens      spec mean_pos power_mcse
#> 1   0.8             0   140 0.9339991 0.9548944       28  0.1333333
#>   stop_futility_mcse n_avg_mcse
#> 1                  0   16.32993

# Simulate the same trials with Monte Carlo prediction at the interim analysis.
mc <- multi_trial(
  0.90, 0.95, 0.20, n_at_looks = c(100, 200),
  n_trials = 10, seed = 123, method = "mc", n_mc = 10000
)
summarise_trials(mc, min_pos = 15, fut = 0.05)
#>              n
#> decision      100 200
#>   early win     6   0
#>   late win      0   2
#>   no stopping   0   2
#>   power stop_futility n_avg      sens      spec mean_pos power_mcse
#> 1   0.8             0   140 0.9339991 0.9548944       28  0.1333333
#>   stop_futility_mcse n_avg_mcse
#> 1                  0   16.32993
```
