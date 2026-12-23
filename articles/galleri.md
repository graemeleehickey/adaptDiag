# Assessing specificity when false positives are rare

Can six false positives among 1,254 participants without cancer
establish that specificity exceeds 99%? Using data from the Galleri
multi-cancer early detection test, we examine how the prior affects this
decision and what changes when we calibrate a study with an interim
analysis.

Klein et al. (2021, Figure 3A) reported 1,248 true negatives and six
false positives in the independent validation set of the Circulating
Cell-free Genome Atlas (CCGA) study. Non-cancer status was confirmed at
one year. We use only these 1,254 reference negatives. The 2,823
participants with cancer contributed to the assessment of sensitivity,
which is outside our example.

The 99% goal, priors, thresholds, and interim analysis are illustrative
choices for this vignette. We use the published final counts for the
first question. For the second, we evaluate a hypothetical new study
without assuming an order for the original observations.

## Does the observed table meet the goal?

Let specificity have a Beta(a, a) prior. With 1,248 correct
classifications and six errors, the posterior distribution is
Beta(1248 + a, 6 + a). We require a posterior probability of at least
0.975 that specificity exceeds 0.99.

We consider the `adaptDiag` default (a = 0.1), the Jeffreys prior (a =
0.5), and the uniform prior (a = 1). The first two concentrate more
probability near zero and one than the uniform prior. With only six
errors, even a small change in the second posterior shape can matter.

``` r

library(adaptDiag)

observed <- function(a) {
  result <- analyse_interim(
    tp = 0, fn = 0, tn = 1248, fp = 6, n_max = 1254,
    endpoint = "spec", min_pos = 0, min_neg = 1,
    spec_pg = 0.99, prior_spec = c(a, a), succ_spec = 0.975
  )
  boundary <- stopping_boundaries(
    1254, endpoint = "spec", spec_pg = 0.99,
    prior_spec = c(a, a), succ_spec = 0.975
  )
  allowed <- 1254 - tail(boundary$min_correct, 1)
  data.frame(
    a, posterior = result$pp_spec, allowed,
    success = result$decision == "late win",
    type1 = pbinom(allowed, 1254, 0.01)
  )
}
```

The analysis includes no reference positives, so we set `min_pos = 0`.
Setting `endpoint = "spec"` alone leaves the default requirement of one
reference positive in place. At the maximum sample size `"late win"`
denotes success.

``` r

single <- rbind(observed(0.1), observed(0.5), observed(1))
```

| Prior          | Posterior probability | Maximum errors | Success | Type I error |
|:---------------|----------------------:|---------------:|--------:|-------------:|
| Beta(0.1, 0.1) |                98.44% |              6 |     Yes |        3.32% |
| Beta(0.5, 0.5) |                97.79% |              6 |     Yes |        3.32% |
| Beta(1, 1)     |                96.70% |              5 |      No |        1.41% |

[`stopping_boundaries()`](https://graemeleehickey.github.io/adaptDiag/reference/stopping_boundaries.md)
gives the minimum number of true negatives. Subtracting this from 1,254
gives the maximum number of false positives compatible with success. The
observed six errors are exactly on the boundary for the first two
priors. The uniform prior allows only five.

At the null specificity of 99%, the number of false positives follows a
binomial distribution with probability 0.01. The last column gives the
probability of observing at most the allowed number of errors. With six
allowed, the one-sided type I error is 3.32%, above 2.5%. A posterior
threshold of 0.975 does not guarantee a one-sided error rate of 2.5%.

## Adding an interim analysis

Suppose we plan a new specificity study with an interim analysis after
627 confirmed reference negatives and a maximum of 1,254. We assume
independent test results with constant specificity. We can stop early
for success and use no futility rule. This design could be applied to a
bank of specimens with known reference status.

We want one-sided type I error at most 2.5% and evaluate power at 99.5%
specificity. We use `prev_true = 0` because every participant in this
analysis is a reference negative. The case fraction in CCGA does not
estimate prevalence in a screening population. The required `sens_true`
argument is ignored for a specificity-only study. With futility disabled
we need no predictions of future reference status.

For each prior we search posterior thresholds from 0.975 to 0.999 in
steps of 0.001. The lowest qualifying threshold must control the
probability of success **at either analysis**. With no futility
stopping, correcting any false positive cannot prevent success, so the
largest probability under the null occurs at 99% specificity.

``` r

compare_prior <- function(a) {
  prior <- c(a, a)
  null <- data.frame(sens_true = 1, spec_true = 0.99, prev_true = 0)
  search <- calibrate_threshold(
    scenarios = null, thresholds = (975:999) / 1000, alpha = 0.025,
    endpoint = "spec", spec_pg = 0.99, prior_spec = prior,
    n_at_looks = c(627, 1254), min_pos = 0, min_neg = 1, fut = 0
  )
  threshold <- search$selected
  chosen <- match(threshold, search$candidates$threshold)
  boundary <- stopping_boundaries(
    1254, endpoint = "spec", spec_pg = 0.99, prior_spec = prior,
    succ_spec = threshold
  )
  looks <- subset(boundary, n_ref %in% c(627, 1254))
  allowed <- looks$n_ref - looks$min_correct
  alt <- operating_characteristics(
    sens_true = 1, spec_true = 0.995, prev_true = 0, endpoint = "spec",
    spec_pg = 0.99, prior_spec = prior, succ_spec = threshold,
    n_at_looks = c(627, 1254), min_pos = 0, min_neg = 1, fut = 0
  )
  data.frame(
    a, original = search$results$type1_error[1], threshold,
    interim = allowed[1], final = allowed[2],
    error = search$results$type1_error[chosen],
    power = alt$power, early = alt$early_success, mean_n = alt$n_avg
  )
}
```

The vignette uses the results in `galleri-results.rda` by default. Set
`refresh: true` under `params` in the YAML header to recalculate both
comparisons when knitting.

``` r

designs <- rbind(compare_prior(0.1), compare_prior(0.5), compare_prior(1))
```

| Prior | Error at 0.975 | Threshold | Max FP at 627 | Max FP at 1,254 | Error after calibration |
|:---|---:|---:|---:|---:|---:|
| Beta(0.1, 0.1) | 6.85% | 0.985 | 1 | 5 | 2.39% |
| Beta(0.5, 0.5) | 4.09% | 0.978 | 1 | 5 | 2.39% |
| Beta(1, 1) | 2.39% | 0.975 | 1 | 5 | 2.39% |

Keeping the original threshold of 0.975 while adding an interim analysis
raises the type I error to 6.85% under the default prior. After
calibration the three posterior thresholds differ, yet they give **the
same decisions for every possible sequence** in this design.

- At 627 reference negatives, stop for success with at most one false
  positive.
- Otherwise, at 1,254 reference negatives, declare success with at most
  five false positives in total.

The identical boundaries are a consequence of these particular sample
sizes, priors, and candidate thresholds. For a different schedule we
would repeat the calibration. The published total of six errors would
miss the final boundary. We cannot tell from the aggregate data whether
the study would have stopped early.

## Checking the two boundaries directly

Let X and Y be the false positive counts in the first and second groups
of 627. For false positive probability q, the groups are independent
with the same binomial distribution. Success occurs if X is at most one,
or if X is between two and five and Y is at most 5-X. Counting only
these disjoint events avoids counting early successes twice.

``` r

two_looks <- function(q) {
  early <- pbinom(1, 627, q)
  x <- 2:5
  late <- sum(dbinom(x, 627, q) * pbinom(5 - x, 627, q))
  c(success = early + late, early = early, mean_n = 627 + 627 * (1 - early))
}
null <- two_looks(0.01)
alternative <- two_looks(0.005)

with(designs, stopifnot(
  all(interim == 1, final == 5),
  all(abs(error - null["success"]) < 1e-10),
  all(abs(power - alternative["success"]) < 1e-10),
  all(abs(early - alternative["early"]) < 1e-10),
  all(abs(mean_n - alternative["mean_n"]) < 1e-8)
))
```

| Specificity         | Success | Early success | Mean N |
|:--------------------|--------:|--------------:|-------:|
| 99.0% (null)        |   2.39% |         1.34% | 1245.6 |
| 99.5% (alternative) |  43.53% |        17.91% | 1141.7 |

At 99.5% specificity we expect about six false positives in 1,254
participants. With a final allowance of five, power is only 43.53% even
with an opportunity for early success. If we wanted 80% power, how many
reference negatives would we need for a single exact binomial test?

``` r

fixed <- binom_sample_size(alpha = 0.025, power = 0.80, p0 = 0.99, p1 = 0.995)
fixed
#> $successes
#> [1] 2455
#> 
#> $N
#> [1] 2470
```

The exact test requires at least 2455 true negatives among 2470
reference negatives, allowing 15 false positives. This is a fixed-sample
benchmark. The [sensitivity
example](https://graemeleehickey.github.io/adaptDiag/articles/type1-error.md)
shows how to assess candidate adaptive schedules against both error and
power requirements.

## Reference

Klein EA, Richards D, Cohn A, Tummala M, Lapham R, Cosgrove D, et
al. (2021). Clinical validation of a targeted methylation-based
multi-cancer early detection test using an independent validation set.
*Annals of Oncology*, **32**(9), 1167–1177.
[doi:10.1016/j.annonc.2021.05.806](https://doi.org/10.1016/j.annonc.2021.05.806).
