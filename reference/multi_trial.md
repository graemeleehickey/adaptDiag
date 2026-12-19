# Simulate Bayesian adaptive diagnostic trials

Simulate a new diagnostic test against a reference standard and analyse
all planned looks, including those after a potential stop. Use
[`summarise_trials`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
to apply the stopping rules to the same simulated trials.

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
  method = c("mc", "exact")
)
```

## Arguments

- sens_true, spec_true:

  True sensitivity and specificity of the new test, each in \[0, 1\].

- prev_true:

  Probability of a positive reference test, in \[0, 1\].

- endpoint:

  Use `"sens"` for sensitivity, `"spec"` for specificity, or `"both"` to
  require both criteria at the same look.

- sens_pg, spec_pg:

  Performance goals in \[0, 1\]. For a single endpoint the unused goal
  and threshold are set to 1, and the corresponding probabilities of
  success are zero.

- prior_sens, prior_spec, prior_prev:

  Each is a pair of positive, finite shape parameters for an independent
  beta prior on sensitivity, specificity, or prevalence. The default
  Beta(0.1, 0.1) puts about 64% of its mass below 0.01 or above 0.99.
  The binomial Jeffreys prior is Beta(0.5, 0.5), and Beta(1, 1) is
  uniform. Assess sensitivity to the prior when a reference group is
  small or absent.

- succ_sens, succ_spec:

  Minimum posterior probabilities for sensitivity and specificity to
  exceed their respective goals, each in \[0, 1\]. The same thresholds
  apply at interim and final analyses.

- n_at_looks:

  Strictly increasing positive integer cumulative sample sizes. The last
  value gives the maximum sample size. Supply one value for a fixed
  design.

- n_mc:

  Positive integer number of predictive draws per interim look when
  `method = "mc"`. Ignored for exact prediction and fixed designs.

- n_trials:

  Positive integer number of independent trials.

- seed:

  Optional integer seed for the trial streams. The default `NULL` uses
  the current random number state.

- ncores:

  Number of workers. The default is one. At most one worker is used per
  trial.

- method:

  Use `"mc"` for Monte Carlo prediction or `"exact"` to sum over the
  beta-binomial distributions. Both methods simulate the observed trial
  data.

## Value

Invisibly, a list with the original `call`, effective `args`, and a data
frame `sims` containing one row per trial per look.

- `trial`, `stage`, `n`:

  Trial number, look number, and cumulative sample size.

- `tp`, `tn`, `fp`, `fn`:

  Cumulative true positive, true negative, false positive, and false
  negative counts.

- `pp_sens`, `pp_spec`:

  Current posterior probabilities of exceeding each goal.

- `ppp_succ_sens`, `ppp_succ_spec`, `ppp_succ_both`:

  Predictive probabilities of success for sensitivity, specificity, and
  both endpoints. All three are `NA` at the final look.

- `sens_hat`, `spec_hat`:

  Posterior medians of sensitivity and specificity.

- `sens_CrI2.5`, `sens_CrI97.5`, `spec_CrI2.5`, `spec_CrI97.5`:

  Limits of the equal-tailed 95% posterior credible intervals.

## Details

Each participant has both test results available at their scheduled
look. Reference status follows a Bernoulli distribution with probability
`prev_true`. The probability of correct classification is `sens_true`
for reference positives and `spec_true` for reference negatives.

For a test property \\\theta \sim \mathrm{Beta}(a,b)\\, let \\x\\ of
\\m\\ participants in the relevant reference group be correctly
classified. Then \$\$\theta \mid x,m \sim \mathrm{Beta}(a+x,b+m-x).\$\$
The endpoint criterion is met when \\P(\theta \> g \mid x,m) \ge c\\,
where \\g\\ is the goal and \\c\\ is the success threshold. If a group
is empty, the posterior equals the prior.

## Predictive probability of success

At a look with \\y\\ reference positives among \\n\\ participants and
\\r\\ participants remaining, the number of additional reference
positives follows \$\$K \mid y,n \sim
\mathrm{BetaBinomial}(r,a_0+y,b_0+n-y),\$\$ where \\a_0,b_0\\ are the
prevalence prior shapes. Given \\K=k\\, the additional true positive and
true negative counts are independent beta-binomial variables with sizes
\\k\\ and \\r-k\\ and the respective posterior shapes.

The exact calculation finds the minimum correct count for each possible
final denominator. If \\S_k\\ and \\C_k\\ are the conditional
probabilities of meeting the two criteria at maximum enrolment, the
joint predictive probability is \$\$\sum\_{k=0}^{r} P(K=k \mid y,n) S_k
C_k.\$\$ Multiplying the two marginal predictions generally gives a
different answer. Monte Carlo prediction estimates the same quantity
using paired draws. Simulation noise near the futility threshold can
change a stopping decision. Calibrate and evaluate the design using the
same method and draw count.

Predictions concern the endpoint criteria at the maximum sample size,
ignoring subsequent interim decisions. The minimum reference counts in
[`summarise_trials`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
determine when stopping is allowed. Once met, these minima remain
satisfied at later looks.

## Reproducibility

Each trial has its own random number stream. With a fixed seed and
random number generator settings, serial and parallel runs give the same
simulations. For multiple workers, the function starts and closes a
local socket cluster.

## Examples

``` r
fit <- multi_trial(
  sens_true = 0.90, spec_true = 0.95, prev_true = 0.20,
  n_at_looks = c(100, 200), n_trials = 10, seed = 123,
  method = "exact"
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
```
