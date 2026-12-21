# Analyse a cumulative diagnostic table at one look

Apply the stopping rules from
[`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
to an observed table. Supply cumulative counts at a planned look for a
trial still open at that look.

## Usage

``` r
analyse_interim(
  tp,
  tn,
  fp,
  fn,
  n_max,
  endpoint = "both",
  sens_pg = 0.8,
  spec_pg = 0.8,
  prior_sens = c(0.1, 0.1),
  prior_spec = c(0.1, 0.1),
  prior_prev = c(0.1, 0.1),
  succ_sens = 0.95,
  succ_spec = 0.95,
  min_pos = 1,
  min_neg = 0,
  fut = 0,
  method = c("exact", "mc"),
  n_mc = 10000,
  seed = NULL
)
```

## Arguments

- tp, tn, fp, fn:

  Non-negative integer counts of true positives, true negatives, false
  positives, and false negatives. The reference-positive denominator is
  `tp + fn`.

- n_max:

  Planned maximum total sample size, at least the sum of the four
  counts.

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

  Use `"exact"` (default) or `"mc"` for the predictive probability. Use
  the method and number of draws specified in the design.

- n_mc:

  Number of predictive draws per interim analysis. Must be a positive
  integer for Monte Carlo prediction. Ignored for exact prediction or a
  single analysis.

- seed:

  Optional integer seed for Monte Carlo prediction at this look.

## Value

A one-row data frame with the counts and estimates described in
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md),
the total `n`, an `eligible` indicator, and the `decision`. Predictions
are missing at maximum enrolment. A final `"no stopping"` decision
denotes a trial ending without success.

## Details

Success takes priority over futility. If either minimum is unmet, the
trial continues until the next look or ends unsuccessfully at the final
look. Predictions are for the posterior criteria at maximum enrolment,
before applying count minima or subsequent interim decisions. No
previous decisions are inferred from the table. The default Beta(0.1,
0.1) priors put most of their mass near zero and one. See
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
for the posterior and predictive distributions.

## Examples

``` r
analyse_interim(tp = 32, tn = 151, fp = 9, fn = 8, n_max = 400,
                sens_pg = 0.70, spec_pg = 0.90, succ_sens = 0.985,
                succ_spec = 0.985, min_pos = 30, min_neg = 50, fut = 0.05)
#>     pp_sens   pp_spec ppp_succ_sens ppp_succ_spec ppp_succ_both tp  tn fp fn
#> 1 0.9310259 0.9803587     0.4776913     0.7888152     0.3765535 32 151  9  8
#>    sens_hat sens_CrI2.5 sens_CrI97.5  spec_hat spec_CrI2.5 spec_CrI97.5   n
#> 1 0.8034887   0.6632399      0.90574 0.9450344   0.9025836    0.9733965 200
#>   eligible decision
#> 1     TRUE continue
```
