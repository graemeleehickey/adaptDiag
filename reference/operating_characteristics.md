# Numerical operating characteristics of an adaptive diagnostic trial

Calculate the probabilities of success, early success, futility, and
final failure, and the mean sample size, without simulating trials. The
same calculation can be used for a vector of prevalences.

## Usage

``` r
operating_characteristics(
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
  min_pos = 1,
  min_neg = 0,
  fut = 0,
  method = c("exact", "mc"),
  n_mc = 10000,
  details = FALSE,
  tol = 1e-12,
  joint_prediction = NULL
)
```

## Arguments

- sens_true, spec_true:

  True sensitivity and specificity of the index test, each in \\\[0,
  1\]\\.

- prev_true:

  A numeric vector of prevalences in \\\[0,1\]\\. Results follow the
  input order.

- endpoint:

  Use `"sens"` for sensitivity, `"spec"` for specificity, or `"both"`
  (the default) for co-primary endpoints. With co-primary endpoints,
  both success criteria must be met at the same analysis.

- sens_pg, spec_pg:

  Performance goals in \\\[0,1\]\\. For a single endpoint, the other
  performance goal and success threshold are ignored.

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

  Use `"exact"` (default) for exact predictive probabilities or `"mc"`
  to average over the variation from using `n_mc` predictive draws.
  Neither method uses random numbers.

- n_mc:

  Number of predictive draws per interim analysis for `method = "mc"`.
  Ignored with exact prediction or when there is no interim futility
  stopping.

- details:

  If `TRUE`, also return probabilities by analysis and, when `tol = 0`,
  the probability of success conditional on each possible final
  reference-positive count.

- tol:

  Maximum probability mass to omit in the calculation, in \\\[0,1)\\.
  Set to zero to retain the full support. Smaller values can increase
  running time and memory use.

- joint_prediction:

  Optional function for a nonstandard joint predictive probability with
  `endpoint = "both"`. See Details. The default uses the same joint
  criterion as
  [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).

## Value

A data frame with one row per `prev_true`. `power` is the probability of
success at any analysis (the type I error under a null scenario),
`early_success` is the probability of success before the final analysis,
`stop_futility` is the probability of stopping for futility, `failure`
is the probability of reaching the final analysis without success, and
`n_avg` is mean enrolment. `truncation_bound` bounds the omitted
probability.

With `details = TRUE`, a list containing `summary` (the data frame
above), `by_look` (unconditional probabilities of first stopping for
`success`, `stop_futility`, or `failure` at analysis `stage` and
enrolment `n`), and `conditional`. The latter is `NULL` unless
`tol = 0`, when it gives `power` conditional on each `n_pos` among the
participants who would be recruited through maximum enrolment,
irrespective of stopping.

## Details

The model, posterior criteria, and order of decisions are those of
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
and
[`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md).
Both minimum counts apply even at the final analysis. Success takes
precedence over futility. Set `fut = 0` to ignore futility
recommendations when assessing a non-binding rule.

At an eligible interim analysis without success, let \\q\\ be the
predictive probability of meeting the posterior criteria at maximum
enrolment. With `method = "exact"`, the trial stops if \\q\\ is strictly
below `fut`. With `method = "mc"`, the probability of stopping is \\P(X
/ B \< f)\\, where \\X\\ is binomial with size \\B\\ (`n_mc`) and
probability \\q\\, and \\f\\ denotes `fut`. This assumes fresh
independent predictive draws at each analysis.

For a nonstandard joint rule, `joint_prediction(weight, sens, spec)`
receives normalised weights for 0 through all remaining participants
being reference positive and two matrices of conditional success
probabilities. Rows follow the weights. Columns correspond to the
observed numbers of false negatives and false positives, respectively.
Return a matrix with one row per sensitivity column and one column per
specificity column. The usual calculation is
`crossprod(weight * sens, spec)`. See the GeneSearch vignette for an
example.

## Numerical calculation

The calculation tracks the distribution of classification errors on
continuing trial paths conditional on the current reference-positive
count. Given \\m\\ positives among \\n\\ participants, the last
participant is reference positive with probability \\m/n\\. At each look
the conditional stopping probabilities are averaged over the binomial
distribution of \\m\\ at each requested prevalence.

With positive `tol`, upper tails of the total numbers of reference
positives, false negatives, and false positives may be omitted. Each
count is non-decreasing, so the sum of the three final binomial tail
probabilities bounds the probability of ever leaving the retained range.
Omitted paths are counted as failures at maximum enrolment. Apart from
floating-point error, the error in each reported probability is at most
`truncation_bound`, and the error in mean sample size is at most this
bound times maximum enrolment.

With a single analysis, the calculation uses conditional binomial
probabilities directly and omits no tails. For adaptive designs, memory
use grows with the product of the retained count ranges. The function
limits the count array to eight million entries and checks the size of
the prediction and results tables before allocation. For very large
designs consider
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md).

## See also

[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md),
[`compare_rules()`](https://graemeleehickey.github.io/adaptDiag/reference/compare_rules.md),
[`calibrate_threshold()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md),
[`sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md),
[`stopping_boundaries()`](https://graemeleehickey.github.io/adaptDiag/reference/stopping_boundaries.md),
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md),
[`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)

## Examples

``` r
oc <- operating_characteristics(
  sens_true = 0.85, spec_true = 0.95, prev_true = c(0.15, 0.20, 0.25),
  sens_pg = 0.70, spec_pg = 0.90, succ_sens = 0.985, succ_spec = 0.985,
  n_at_looks = c(50, 100), min_pos = 10, fut = 0.05, details = TRUE
)
oc$summary
#>   prev_true      power early_success stop_futility   failure    n_avg
#> 1      0.15 0.09125771   0.005228316    0.09898972 0.8097526 94.78910
#> 2      0.20 0.11430661   0.015762098    0.25875272 0.6269407 86.27426
#> 3      0.25 0.12728140   0.029199462    0.37523262 0.4974860 79.77840
#>   truncation_bound
#> 1     6.969152e-14
#> 2     1.978711e-14
#> 3     4.326735e-13
oc$by_look
#>   prev_true stage   n     success stop_futility   failure
#> 1      0.15     1  50 0.005228316    0.09898972 0.0000000
#> 2      0.15     2 100 0.086029398    0.00000000 0.8097526
#> 3      0.20     1  50 0.015762098    0.25875272 0.0000000
#> 4      0.20     2 100 0.098544515    0.00000000 0.6269407
#> 5      0.25     1  50 0.029199462    0.37523262 0.0000000
#> 6      0.25     2 100 0.098081937    0.00000000 0.4974860

# Bound the sensitivity type I error across all prevalences, ignoring futility.
null <- operating_characteristics(
  0.70, 0.95, 0.20, endpoint = "sens", sens_pg = 0.70, succ_sens = 0.985,
  n_at_looks = c(50, 100), min_pos = 10, fut = 0, tol = 0, details = TRUE
)
max(null$conditional$power)
#> [1] 0.04807732
```
