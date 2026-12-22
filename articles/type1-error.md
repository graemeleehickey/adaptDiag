# Calibrating a success threshold for sensitivity

In the [GeneSearch
example](https://graemeleehickey.github.io/adaptDiag/articles/julian.md),
sensitivity and specificity are co-primary endpoints. Here we consider a
trial with the single objective of demonstrating that sensitivity
exceeds 0.70. We require at least 90% power at a true sensitivity of
0.824, with a one-sided type I error rate of at most 5%. The anticipated
prevalence is 20%. As the number of reference positives determines the
information available for estimating sensitivity, we also consider
prevalences ranging from 15% to 30%.

We first calculate the sample size for a fixed design and then consider
an adaptive design with interim analyses for success and futility. We
assume independent observations, constant prevalence and test
performance, and complete paired test results at each analysis.

By default, the vignette uses saved results for the adaptive design. To
repeat the numerical calculations and simulations, set `refresh: true`
under `params` in the YAML header and knit the vignette. This updates
`type1-error-results.rda`.

## Fixed sample size

For a one-sided exact binomial test at the 5% significance level,
[`binom_sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/binom_sample_size.md)
gives the required number of reference positives and the minimum number
of true positives for rejection.

``` r

library(adaptDiag)
ss <- binom_sample_size(alpha = 0.05, power = 0.90, p0 = 0.70, p1 = 0.824)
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
  critical <- qbinom(0.95, pos, 0.70)  # Reject above this count
  conditional <- pbinom(critical, pos, 0.824, lower.tail = FALSE)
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

We consider an illustrative design with analyses after 250, 400, 550,
700, 850, and 1,000 participants. We use independent Beta(0.1, 0.1)
priors for sensitivity, specificity, and prevalence. We set specificity
to 0.963 in the simulations. Only sensitivity determines success.

1.  As in the original [GeneSearch
    design](https://graemeleehickey.github.io/adaptDiag/articles/julian.md),
    a decision requires at least 35 reference positives. If this minimum
    is not attained by the final analysis, the trial is unsuccessful.
2.  The trial succeeds if the posterior probability that sensitivity
    exceeds 0.70 is at least 0.988.
3.  At an eligible interim analysis without success, the trial stops for
    futility if the predictive probability of success at 1,000
    participants is below 0.05.
4.  Otherwise, recruitment continues to the next analysis. A trial that
    reaches the final analysis without meeting the success criterion is
    unsuccessful.

Futility is binding, so the trial stops whenever the futility criterion
is met. Both
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
and
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
use exact prediction by default. They sum over the possible numbers of
additional reference positives and true positives to calculate the
probability used for this decision. We use
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
to calculate power and type I error numerically and
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
to estimate them by simulation.

## Choice of threshold and maximum sample size

### Upper bound on type I error

We first ask whether the one-sided type I error rate is at most 5% at
any prevalence, even if recruitment continues after every futility
recommendation. Ignoring futility gives the trial every opportunity to
succeed. Among sensitivities at or below 0.70, success is then most
likely at 0.70. For the same reference results, correctly classifying
one more positive can only help the trial meet its success criterion.

Suppose we knew that exactly m of the 1,000 participants would be
reference positive if recruitment continued to the end. All arrangements
of those m positives are equally likely, whatever the prevalence. We can
therefore calculate the conditional probability of success for each m
once. Prevalence determines the weights given to those probabilities
when we average over m. The average cannot exceed the largest
conditional probability.

We also consider a separate trial of specificity with a goal of 0.90 and
a minimum of 100 reference negatives. For illustration, we seek a common
posterior threshold that would control type I error in either
single-endpoint trial. This extra requirement can raise the threshold
chosen for sensitivity. Specificity plays no part in the sensitivity
trial’s stopping decisions.

In
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md),
`fut = 0` switches off futility stopping. With `tol = 0` and
`details = TRUE`, `conditional` gives the probability of success for
every possible final number of reference positives, even those unlikely
at 20% prevalence. For a maximum of N participants, m positives imply
N-m negatives.

``` r

error_bound <- function(looks, threshold, endpoint, min_pos, min_neg) {
  results <- operating_characteristics(
    sens_true = 0.70, spec_true = 0.90, prev_true = 0.20,
    endpoint = endpoint, sens_pg = 0.70, spec_pg = 0.90,
    succ_sens = threshold, succ_spec = threshold,
    n_at_looks = looks, min_pos = min_pos, min_neg = min_neg,
    fut = 0, tol = 0, details = TRUE
  )
  max(results$conditional$power)
}
```

### Five or six analyses?

We compare five analyses ending at 850 participants with six ending at
1,000. In both cases, the first analysis is at 250 participants and
subsequent analyses are 150 participants apart. For each maximum sample
size, we select the smallest candidate threshold for which both error
bounds are at most 5%.

``` r

candidates <- c(0.985, 0.986, 0.987, 0.988, 0.989, 0.990)
screen <- data.frame()
for (max_n in c(850, 1000)) {
  looks <- seq(250, max_n, by = 150)
  for (threshold in candidates) {
    sens <- error_bound(looks, threshold, "sens", min_pos = 35, min_neg = 0)
    spec <- error_bound(looks, threshold, "spec", min_pos = 0, min_neg = 100)
    row <- data.frame(max_n, threshold, sens, spec, bound = max(sens, spec))
    screen <- rbind(screen, row)
  }
}

passing <- subset(screen, bound <= 0.05)
options_by_cap <- rbind(
  head(subset(passing, max_n == 850), 1),
  head(subset(passing, max_n == 1000), 1)
)
```

The table shows the upper bounds on type I error for the six analyses
ending at 1,000 participants.

``` r

shown <- subset(screen, max_n == 1000)
```

| Threshold | Sensitivity null | Specificity null |
|----------:|-----------------:|-----------------:|
|     0.985 |            5.49% |            5.98% |
|     0.986 |            5.12% |            5.62% |
|     0.987 |            4.81% |            5.29% |
|     0.988 |            4.52% |            4.97% |
|     0.989 |            4.21% |            4.59% |
|     0.990 |            3.86% |            4.25% |

A threshold of 0.987 would suffice for sensitivity alone. At this
threshold, the upper bound for specificity exceeds 5%, so we use 0.988
for the six analyses.

At 15% prevalence we expect the fewest reference positives in the range
considered. We use
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
to calculate power at this prevalence and a true sensitivity of 0.824.
Ignoring futility gives an upper bound on power. If this is below 90%,
the design cannot achieve 90% power with binding futility.

``` r

ceilings <- oc_grid(
  sens_true = 0.824, spec_true = 0.963, prev_true = 0.15,
  endpoint = "sens", sens_pg = 0.70,
  succ_sens = unique(options_by_cap$threshold),
  n_at_looks = list(seq(250, 850, 150), seq(250, 1000, 150)),
  min_pos = 35, min_neg = 0, fut = 0, tol = 0
)
# Retain the chosen threshold for each maximum sample size.
power_bounds <- data.frame(
  max_n = ceilings$max_n,
  threshold = ceilings$succ_sens,
  power_ceiling = ceilings$power
)
options_by_cap <- merge(options_by_cap, power_bounds, by = c("max_n", "threshold"))
options_by_cap <- options_by_cap[order(options_by_cap$max_n), ]
```

| Maximum N | Threshold | Largest error bound | Power upper bound at 15% |
|----------:|----------:|--------------------:|-------------------------:|
|       850 |     0.987 |               4.92% |                   89.59% |
|      1000 |     0.988 |               4.97% |                   93.43% |

With a maximum sample size of 850 and a threshold of 0.987, even the
upper bound on power is below 90%. Of these two designs, only the one
with a maximum of 1,000 participants and a threshold of 0.988 could meet
the power target. We next check whether it does so with binding
futility.

### Numerical searches at seven prevalences

How would the choice of threshold change if we required control of type
I error only at seven specified prevalences with binding futility? We
use
[`calibrate_threshold()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
at the sensitivity null boundary of 0.70. By default, both searches
evaluate each candidate numerically with
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
and use exact prediction at interim analyses. To evaluate candidates by
simulation, set `evaluation = "simulation"` and supply a `seed`.

``` r

prevalences <- seq(0.15, 0.30, by = 0.025)
calibration <- calibrate_threshold(
  data.frame(sens_true = 0.70, spec_true = 0.963, prev_true = prevalences),
  thresholds = c(0.985, 0.986, 0.987, 0.988),
  n_at_looks = seq(250, 1000, 150), alpha = 0.05,
  endpoint = "sens", sens_pg = 0.70, min_pos = 35, min_neg = 0,
  fut = 0.05, method = "exact"
)
```

| Threshold | Largest type I error |
|----------:|---------------------:|
|     0.985 |                5.13% |
|     0.986 |                4.77% |
|     0.987 |                4.50% |
|     0.988 |                4.21% |

With binding futility, 0.986 is the smallest candidate threshold that
controls the sensitivity trial’s type I error at all seven prevalences.
We retain 0.988 because it also satisfies the upper bounds for both
single-endpoint trials at any prevalence, even if investigators ignore
futility recommendations.

With the threshold fixed at 0.988, we use
[`sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
to compare maximum sample sizes of 850 and 1,000. We require at least
90% power at each of the seven prevalences.

``` r

sizing <- sample_size(
  data.frame(sens_true = 0.824, spec_true = 0.963, prev_true = prevalences),
  n_at_looks = list(seq(250, 850, 150), seq(250, 1000, 150)), power = 0.90,
  endpoint = "sens", sens_pg = 0.70, succ_sens = 0.988,
  min_pos = 35, min_neg = 0, fut = 0.05, method = "exact"
)
```

The minimum power is 87.40% with 850 participants and 92.08% with 1,000
participants. Only the design with six analyses meets the target.

## Operating characteristics at 20% prevalence

For the design with six analyses and a posterior threshold of 0.988,
[`calibrate_threshold()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
gives the type I error rate at a sensitivity of 0.70 and
[`sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
gives power at 0.824. We extract both numerical results at 20%
prevalence.

``` r

null <- subset(calibration$results, candidate == 0.988)
alternative <- subset(sizing$results, max_n == 1000)

null20 <- subset(null, prev_true == 0.20)
alt20 <- subset(alternative, prev_true == 0.20)

at20 <- data.frame(
  success = c(null20$type1_error, alt20$power),
  futility = c(null20$stop_futility, alt20$stop_futility),
  mean_n = c(null20$n_avg, alt20$n_avg)
)
```

At 20% prevalence, the one-sided type I error rate is 4.21% and power is
97.07%. Under the alternative, the probability of early success is
95.23% and mean enrolment is 419.2 participants.

For comparison, we simulate 20,000 trials at each sensitivity. The table
gives the numerical and simulated probabilities of success, with
two-sided 95% exact binomial confidence intervals for the simulation
estimates. The last two columns give the numerical probability of
stopping for futility and mean enrolment.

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
  wins <- sum(out$trials$decision %in% c("early win", "late win"))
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
    early = mean(out$trials$decision == "early win"),
    out$summary
  )
}
```

``` r

workers <- 4L
looks <- seq(250, 1000, 150)
threshold <- 0.988

sensitivity_trial <- function(sensitivity, prevalence, trials, seed) {
  fit <- multi_trial(
    sens_true = sensitivity,
    spec_true = 0.963,
    prev_true = prevalence,
    endpoint = "sens",
    sens_pg = 0.70,
    succ_sens = threshold,
    prior_sens = c(0.1, 0.1),
    prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1),
    n_at_looks = looks,
    n_trials = trials,
    seed = seed,
    ncores = workers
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

| Sensitivity | Trials | Numerical | Simulated |     95% interval | Futility | Mean N |
|------------:|-------:|----------:|----------:|-----------------:|---------:|-------:|
|       0.700 | 20,000 |     4.21% |     4.29% |   4.01% to 4.58% |   92.48% |  449.8 |
|       0.824 | 20,000 |    97.07% |    97.25% | 97.01% to 97.47% |    1.95% |  419.2 |

The numerical probabilities of success lie within the corresponding
simulation intervals. At 20% prevalence the adaptive design has higher
power and lower mean enrolment under the alternative than the fixed
design with 544 participants, although it allows recruitment of up to
1,000 participants.

### Effect of binding futility

We use
[`compare_rules()`](https://graemeleehickey.github.io/adaptDiag/reference/compare_rules.md)
to assess the effect of stopping for futility on type I error, power,
and mean enrolment. At each sensitivity and prevalence, we compare
stopping for futility (`fut = 0.05`) with continuing after every
futility recommendation (`fut = 0`). Both rules allow early success.

``` r

futility <- compare_rules(
  sens_true = c(0.70, 0.824), spec_true = 0.963,
  prev_true = seq(0.15, 0.30, by = 0.025),
  endpoint = "sens", sens_pg = 0.70, succ_sens = 0.988,
  n_at_looks = seq(250, 1000, 150), min_pos = 35, min_neg = 0,
  fut = c(0, 0.05), method = "exact"
)
```

``` r

reference <- subset(futility, fut == 0 & prev_true == 0.20)
binding <- subset(futility, fut == 0.05)
impact <- subset(binding, prev_true == 0.20)
```

| Scenario    | No futility | Binding futility | Change (pp) | Mean N saved |
|:------------|------------:|-----------------:|------------:|-------------:|
| Null        |       4.34% |            4.21% |       -0.13 |        528.5 |
| Alternative |      98.02% |           97.07% |       -0.95 |          9.0 |

At 20% prevalence, binding futility reduces mean enrolment by 9
participants under the alternative, with a reduction in power of 0.95
percentage points (pp). The first row shows the corresponding effect on
type I error.

## Effect of prevalence on power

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

# Pointwise one-sided 95% exact binomial lower limits for power
single_grid$power_lower <- with(
  single_grid, qbeta(0.05, successes, trials - successes + 1)
)
```

![Simulated sensitivity power and pointwise one-sided 95% lower limits
at seven prevalences. All lower limits exceed 90
percent.](type1-error_files/figure-html/single-plot-1.png)

The solid line joins the numerical power values, the points give the
simulation estimates, and the bars extend to the pointwise one-sided 95%
lower confidence limits. The smallest lower limit is 91.60% at 15%
prevalence. All seven lower limits exceed 90% (dashed line). The power
assessment is specific to the seven prevalences considered. The type I
error bound applies at any prevalence under the assumed model.
