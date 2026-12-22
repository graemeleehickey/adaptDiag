# Calibrating a success threshold for sensitivity

In the [GeneSearch
example](https://graemeleehickey.github.io/adaptDiag/articles/julian.md),
sensitivity and specificity are co-primary endpoints. Here our sole
objective is to demonstrate that sensitivity exceeds 0.70. We require a
one-sided type I error rate of at most 5% and at least 90% power when
the true sensitivity is 0.824.

We anticipate 20% prevalence. Only participants with a positive
reference test contribute to the estimate of sensitivity, so we also
assess power at prevalences from 15% to 30%. We assume independent
observations and constant prevalence, sensitivity, and specificity. At
each analysis, we have results from both the new test and the reference
test for every participant enrolled so far.

The numerical calculations and simulations for the adaptive design are
computationally expensive, so the vignette uses saved results by
default. To repeat them, set `refresh: true` under `params` in the YAML
header and knit the vignette, which will update
`type1-error-results.rda`.

## Fixed sample size

For a one-sided exact binomial test at the 5% significance level,
[`binom_sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/binom_sample_size.md)
gives the required number of reference positives and the minimum number
of true positives for rejection.

``` r

library(adaptDiag)

ss <- binom_sample_size(
  alpha = 0.05,
  power = 0.90,
  p0 = 0.70,
  p1 = 0.824
)
ss
#> $successes
#> [1] 81
#> 
#> $N
#> [1] 104
```

The test rejects if at least 81 of the 104 reference positives are
correctly classified. At 20% prevalence, we would expect to recruit 520
participants to observe 104 reference positives. If we fix total
enrolment at 520, however, the number of reference positives is random.
We obtain unconditional power by averaging the conditional power over
the binomial distribution of this count.

``` r

fixed_power <- function(total) {
  pos <- 0:total
  # Reject above this count
  critical <- qbinom(0.95, pos, 0.70)
  conditional <- pbinom(
    critical, pos, 0.824, lower.tail = FALSE
  )
  sum(dbinom(pos, total, 0.20) * conditional)
}
fixed_power(520)
#> [1] 0.8869807
power_by_total <- sapply(1:600, fixed_power)
fixed_n <- min(which(power_by_total >= 0.90))
fixed_n
#> [1] 544
```

With 520 participants, power is 88.70%. The smallest fixed total sample
size giving at least 90% power is 544.

## Adaptive design

We compare two illustrative schedules. Both start at 250 participants,
with further analyses every 150 participants. At 15% prevalence,
enrolling another 150 participants would give us an average of 22.5
additional reference positives. Can we achieve 90% power by 850
participants, or do we need the additional analysis at 1,000?

| Number of analyses | Interim analyses        | Final analysis |
|-------------------:|:------------------------|---------------:|
|                  5 | 250, 400, 550, 700      |            850 |
|                  6 | 250, 400, 550, 700, 850 |          1,000 |

We use independent Beta(0.1, 0.1) priors for sensitivity, specificity,
and prevalence. We set the true specificity to 0.963 in the simulations.
Only sensitivity determines success.

### Stopping rules

For each schedule, we choose a single posterior probability threshold to
use at every analysis. We apply the following rules in order.

1.  **Count the reference positives.** If there are fewer than 35 at an
    interim analysis, continue recruitment. If there are fewer than 35
    at the final analysis, the trial ends without success.[^1]
2.  **Assess success.** Stop for success if the posterior probability
    that sensitivity exceeds 0.70 is at least the chosen threshold.
3.  **Check the sample size.** If we have reached the maximum without
    success, the trial ends.
4.  **Assess futility.** Stop if the predictive probability of meeting
    the success criterion at the maximum sample size is below 5%.
    Otherwise, continue to the next analysis.

![At each analysis check the minimum of 35 reference positives, then
assess success. Only an eligible interim analysis without success leads
to a futility assessment. The numbered rules give each
decision.](type1-error_files/figure-html/stopping-rules-1.png)

Futility is binding, so we always stop when the futility criterion is
met. We use [exact
prediction](https://graemeleehickey.github.io/adaptDiag/articles/technical-details.html#predicting-success-at-the-maximum-sample-size)
to calculate the predictive probability by summing over the possible
numbers of additional reference positives and true positives.

## Choosing the success threshold

For each schedule, we seek the lowest candidate threshold that keeps the
one-sided type I error rate at or below 5%. For this calculation we
ignore futility. This is conservative because stopping for futility can
only remove opportunities for success.

For illustration, we also require the same threshold to control type I
error in a **separate trial of specificity** with a performance goal of
0.90 and a minimum of 100 reference negatives. This additional
requirement can raise the threshold for sensitivity. Specificity plays
no part in the sensitivity trial’s stopping decisions.

### Upper bound on type I error

With futility disabled, correctly classifying more reference positives
can only help the trial succeed. Under the null hypothesis, success is
therefore most likely when the true sensitivity is 0.70.

Consider the schedule ending at 1,000 participants. We count reference
positives among all 1,000 potential participants, including those who
would never enrol if the trial stopped early. For each count from 0 to
1,000, we calculate the conditional probability of success at any
analysis. Given the count, all arrangements of the positives in the
recruitment sequence are equally likely, irrespective of prevalence.

The type I error rate is a weighted average of these 1,001 conditional
probabilities. At 15% prevalence the binomial weights concentrate around
150 positives, and at 20% they concentrate around 200. Only the weights
change. Since a weighted average cannot exceed its largest component,
the largest conditional probability bounds the type I error rate **at
all prevalences from 0% to 100%** under this model. The same argument
applies to reference negatives at a true specificity of 0.90.

In
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md),
`fut = 0` disables futility stopping. With `tol = 0` and
`details = TRUE`, the function returns the conditional probabilities for
all counts. The value of `prev_true` affects the weighted average but
has no effect on the bound.

Calculate the largest conditional probability of success

``` r

error_bound <- function(
  looks, threshold, endpoint, min_pos, min_neg
) {
  results <- operating_characteristics(
    sens_true = 0.70,
    spec_true = 0.90,
    prev_true = 0.20,
    endpoint = endpoint,
    sens_pg = 0.70,
    spec_pg = 0.90,
    succ_sens = threshold,
    succ_spec = threshold,
    n_at_looks = looks,
    min_pos = min_pos,
    min_neg = min_neg,
    fut = 0,
    tol = 0,
    details = TRUE
  )
  max(results$conditional$power)
}
```

### Thresholds for the two schedules

An extra analysis gives the trial another opportunity to declare
success. We therefore calculate the type I error bounds separately for
each schedule. Numerical summation with `tol = 0` introduces no
truncation or Monte Carlo error. We compare each unrounded bound
directly with 5%.

Find the lowest threshold that meets both error bounds for each schedule

``` r

candidates <- c(0.985, 0.986, 0.987, 0.988, 0.989, 0.990)
screen <- data.frame()
for (max_n in c(850, 1000)) {
  looks <- seq(250, max_n, by = 150)
  for (threshold in candidates) {
    sens <- error_bound(
      looks, threshold, "sens",
      min_pos = 35, min_neg = 0
    )
    spec <- error_bound(
      looks, threshold, "spec",
      min_pos = 0, min_neg = 100
    )
    row <- data.frame(
      max_n, threshold, sens, spec,
      bound = max(sens, spec)
    )
    screen <- rbind(screen, row)
  }
}

passing <- subset(screen, bound <= 0.05)
options_by_cap <- rbind(
  head(subset(passing, max_n == 850), 1),
  head(subset(passing, max_n == 1000), 1)
)
```

| Threshold | Sensitivity (850) | Specificity (850) | Sensitivity (1,000) | Specificity (1,000) |
|---:|---:|---:|---:|---:|
| 0.985 | 5.09% | 5.57% | 5.49% | 5.98% |
| 0.986 | 4.75% | 5.23% | 5.12% | 5.62% |
| 0.987 | 4.44% | 4.92% | 4.81% | 5.29% |
| 0.988 | 4.17% | 4.61% | 4.52% | 4.97% |
| 0.989 | 3.89% | 4.25% | 4.21% | 4.59% |
| 0.990 | 3.56% | 3.96% | 3.86% | 4.25% |

With **850 participants**, the lowest candidate that meets both criteria
is **0.987**. With **1,000 participants**, 0.987 still suffices for
sensitivity alone (bound 4.81%). The specificity bound of 5.29% is too
high to establish control at 5%, although the actual rate may be lower.
Raising the threshold to **0.988** brings both bounds below 5%.

## Choosing the maximum sample size

### Can we finish at 850 participants?

We return to the sensitivity trial. We use
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
to calculate power at 15% prevalence and a true sensitivity of 0.824,
using each schedule’s chosen threshold. Ignoring futility gives an upper
bound on power.

Calculate power without futility stopping for each schedule

``` r

ceilings <- oc_grid(
  sens_true = 0.824,
  spec_true = 0.963,
  prev_true = 0.15,
  endpoint = "sens",
  sens_pg = 0.70,
  succ_sens = unique(options_by_cap$threshold),
  n_at_looks = list(
    seq(250, 850, 150),
    seq(250, 1000, 150)
  ),
  min_pos = 35,
  min_neg = 0,
  fut = 0,
  tol = 0
)
# Retain the chosen threshold for each schedule.
power_bounds <- data.frame(
  max_n = ceilings$max_n,
  threshold = ceilings$succ_sens,
  power_ceiling = ceilings$power
)
options_by_cap <- merge(
  options_by_cap,
  power_bounds,
  by = c("max_n", "threshold")
)
by_size <- order(options_by_cap$max_n)
options_by_cap <- options_by_cap[by_size, ]
```

| Maximum enrolment | Threshold | Power at 15% prevalence without futility |
|------------------:|----------:|-----------------------------------------:|
|               850 |     0.987 |                                   89.59% |
|             1,000 |     0.988 |                                   93.43% |

Even without futility stopping, power reaches only 89.59% with 850
participants. We therefore need the additional analysis at 1,000 and the
corresponding threshold of 0.988.

### Power with binding futility

We use
[`sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
to check power at seven prevalences from 15% to 30% with binding
futility. To isolate the effect of adding the final analysis, we now use
0.988 for both schedules. The function calculates power numerically
using
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md).

``` r

prevalences <- seq(0.15, 0.30, by = 0.025)
```

``` r

sizing <- sample_size(
  scenarios = data.frame(
    sens_true = 0.824,
    spec_true = 0.963,
    prev_true = prevalences
  ),
  n_at_looks = list(
    seq(250, 850, 150),
    seq(250, 1000, 150)
  ),
  power = 0.90,
  endpoint = "sens",
  sens_pg = 0.70,
  succ_sens = 0.988,
  min_pos = 35,
  min_neg = 0,
  fut = 0.05,
  method = "exact"
)
```

Minimum power is 87.40% with 850 participants and 92.08% with 1,000.
Both minima occur at 15% prevalence.

We therefore select **a maximum of 1,000 participants and a success
threshold of 0.988**. We assess success at 250, 400, 550, 700, 850, and
1,000 participants and apply the 5% futility rule at the first five
analyses, subject to the minimum of 35 reference positives.

## Operating characteristics of the selected design

### Type I error and power at 20% prevalence

We use
[`compare_rules()`](https://graemeleehickey.github.io/adaptDiag/reference/compare_rules.md)
to calculate how often the trial succeeds with and without binding
futility. The probability of success is the type I error rate when the
true sensitivity is 0.70 and the power when it is 0.824. Both rules
allow early success.

``` r

futility <- compare_rules(
  sens_true = c(0.70, 0.824),
  spec_true = 0.963,
  prev_true = prevalences,
  endpoint = "sens",
  sens_pg = 0.70,
  succ_sens = 0.988,
  n_at_looks = seq(250, 1000, 150),
  min_pos = 35,
  min_neg = 0,
  fut = c(0, 0.05),
  method = "exact"
)
```

``` r

reference <- subset(
  futility, fut == 0 & prev_true == 0.20
)
binding <- subset(futility, fut == 0.05)
at20 <- subset(binding, prev_true == 0.20)
alternative <- subset(binding, sens_true == 0.824)
```

| Measure      | No futility | Binding futility | Absolute reduction | Mean N saved |
|:-------------|------------:|-----------------:|-------------------:|-------------:|
| Type I error |       4.34% |            4.21% |              0.13% |        528.5 |
| Power        |      98.02% |           97.07% |              0.95% |          9.0 |

At 20% prevalence, binding futility reduces power from 98.02% to 97.07%,
an absolute reduction of 0.95%. It saves an average of 9 participants
under the alternative and 528.5 under the null.

### Comparison with simulation

We use
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
to simulate 20,000 trials at each sensitivity with binding futility and
exact prediction. The table gives the numerical and simulated
probabilities of success, with two-sided 95% exact binomial confidence
intervals for the simulation estimates. The last two columns give the
numerical probability of stopping for futility and mean enrolment.

Summarise the simulated trials and calculate exact confidence intervals

``` r

assess <- function(fit, min_pos, min_neg) {
  out <- summarise_trials(
    fit,
    min_pos = min_pos,
    min_neg = min_neg,
    fut = 0.05,
    details = TRUE,
    print_table = FALSE
  )
  settings <- fit$args
  decision <- out$trials$decision
  wins <- sum(decision %in% c("early win", "late win"))
  ci <- binom.test(wins, settings$n_trials)$conf.int
  data.frame(
    endpoint = settings$endpoint,
    sensitivity = settings$sens_true,
    specificity = settings$spec_true,
    prevalence = settings$prev_true,
    threshold = settings$succ_sens,
    max_n = max(settings$n_at_looks),
    min_pos,
    min_neg,
    seed = settings$seed,
    trials = settings$n_trials,
    successes = wins,
    lower = ci[1],
    upper = ci[2],
    early = mean(decision == "early win"),
    out$summary
  )
}
```

``` r

looks <- seq(250, 1000, 150)

sensitivity_trial <- function(
  sensitivity, prevalence, trials, seed
) {
  fit <- multi_trial(
    sens_true = sensitivity,
    spec_true = 0.963,
    prev_true = prevalence,
    endpoint = "sens",
    sens_pg = 0.70,
    succ_sens = 0.988,
    prior_sens = c(0.1, 0.1),
    prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1),
    n_at_looks = looks,
    n_trials = trials,
    seed = seed,
    ncores = 4L
  )
  assess(fit, min_pos = 35, min_neg = 0)
}
```

``` r

single <- rbind(
  sensitivity_trial(0.70,  0.20, 20000L, seed = 61001L),
  sensitivity_trial(0.824, 0.20, 20000L, seed = 61002L)
)
```

| Sensitivity | Numerical |        Simulated (95% CI) | Futility | Mean N |
|------------:|----------:|--------------------------:|---------:|-------:|
|       0.700 |     4.21% |    4.29% (4.01% to 4.58%) |   92.48% |  449.8 |
|       0.824 |    97.07% | 97.25% (97.01% to 97.47%) |    1.95% |  419.2 |

The numerical probabilities of success lie within the corresponding
simulation intervals. At 20% prevalence and a true sensitivity of 0.824,
the adaptive trial succeeds early with probability 95.23%. Mean
enrolment is 419.2 participants, compared with 544 for the fixed design,
although the adaptive trial can recruit up to 1,000.

### Effect of prevalence on power

We use 20,000 trials at the lowest and anticipated prevalences (15% and
20%) to estimate power more precisely at these two values. We use 5,000
at each of the other five prevalences to limit the simulation time. The
third row reuses the results at 20%.

``` r

single_grid <- rbind(
  sensitivity_trial(0.824, 0.150, 20000L, seed = 63001L),
  sensitivity_trial(0.824, 0.175,  5000L, seed = 63002L),
  single[2, ],
  sensitivity_trial(0.824, 0.225,  5000L, seed = 63004L),
  sensitivity_trial(0.824, 0.250,  5000L, seed = 63005L),
  sensitivity_trial(0.824, 0.275,  5000L, seed = 63006L),
  sensitivity_trial(0.824, 0.300,  5000L, seed = 63007L)
)
```

``` r

# Pointwise one-sided 95% exact binomial lower limits
single_grid$power_lower <- with(
  single_grid,
  qbeta(0.05, successes, trials - successes + 1)
)
```

![Simulated sensitivity power and pointwise one-sided 95% lower limits
at seven prevalences. All lower limits exceed 90
percent.](type1-error_files/figure-html/single-plot-1.png)

The solid line joins the numerical power values, the points give the
simulation estimates, and the bars extend to the pointwise one-sided 95%
lower confidence limits. The smallest lower limit is 91.60% at 15%
prevalence. All seven lower limits exceed 90% (dashed line). These power
results apply to the seven prevalences evaluated.

## Calibration at seven prevalences for sensitivity alone

How much could we lower the threshold if we required type I error
control only for sensitivity at the seven planning prevalences? We
retain the maximum of 1,000 participants and assume binding futility. We
use
[`calibrate_threshold()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
to evaluate four candidates numerically at a true sensitivity of 0.70.

``` r

calibration <- calibrate_threshold(
  scenarios = data.frame(
    sens_true = 0.70,
    spec_true = 0.963,
    prev_true = prevalences
  ),
  thresholds = c(0.985, 0.986, 0.987, 0.988),
  n_at_looks = seq(250, 1000, 150),
  alpha = 0.05,
  endpoint = "sens",
  sens_pg = 0.70,
  min_pos = 35,
  min_neg = 0,
  fut = 0.05,
  method = "exact"
)
```

``` r

rates <- with(
  calibration$results,
  tapply(
    type1_error, list(prev_true, candidate), identity
  )
)
```

![Type I error at seven prevalences for four thresholds. Only 0.985
exceeds the 5% limit, at 17.5%, 20%, and 22.5% prevalence. All four
curves peak at 17.5%
prevalence.](type1-error_files/figure-html/calibration-plot-1.png)

The dashed line marks 5%. At a threshold of 0.985, the type I error rate
exceeds 5% at 17.5%, 20%, and 22.5% prevalence. The smallest candidate
that meets this narrower criterion is **0.986**, with a maximum type I
error rate of 4.77% at 17.5% prevalence.

Type I error rates at all seven prevalences

| Prevalence | 0.985 | 0.986 | 0.987 | 0.988 |
|:-----------|------:|------:|------:|------:|
| 15%        | 4.99% | 4.63% | 4.40% | 4.08% |
| 17.5%      | 5.13% | 4.77% | 4.50% | 4.21% |
| 20%        | 5.10% | 4.76% | 4.50% | 4.21% |
| 22.5%      | 5.05% | 4.71% | 4.48% | 4.14% |
| 25%        | 4.99% | 4.68% | 4.43% | 4.10% |
| 27.5%      | 4.94% | 4.64% | 4.37% | 4.07% |
| 30%        | 4.91% | 4.63% | 4.33% | 4.04% |
| Maximum    | 5.13% | 4.77% | 4.50% | 4.21% |

The selected threshold of **0.988** satisfies the more stringent
requirement for both separate trials across the full prevalence range,
even if investigators continue after a futility recommendation.

## Reference

Broglio KR, Connor JT, Berry SM (2014). Not too big, not too small: a
Goldilocks approach to sample size selection. *Journal of
Biopharmaceutical Statistics*, **24**(3), 685–705.
[doi:10.1080/10543406.2014.888569](https://doi.org/10.1080/10543406.2014.888569).

[^1]: The `stop.check()` function in the Appendix of Broglio et
    al. (2014, pp. 701–702) requires at least 35 histology positives for
    success even at the final analysis. Section 6 does not state this
    minimum.
