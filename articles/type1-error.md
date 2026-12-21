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
  critical <- qbinom(0.95, pos, 0.70)
  conditional <- pbinom(critical, pos, 0.824, lower.tail = FALSE)
  sum(dbinom(pos, total, 0.20) * conditional)
}
fixed_power(520)
#> [1] 0.8869807
power_by_total <- vapply(1:600, fixed_power, numeric(1))
which(power_by_total >= 0.90)[1]
#> [1] 544
```

With 520 participants, power is 88.70%. The smallest fixed total sample
size giving at least 90% power is 544.

## Adaptive design

We consider analyses after 250, 400, 550, 700, 850, and 1,000
participants. Independent Beta(0.1, 0.1) priors are specified for
sensitivity, specificity, and prevalence. Specificity is simulated but
does not enter the decision rule.

1.  A decision requires at least 35 reference positives. If this minimum
    is not attained by the final analysis, the trial is unsuccessful.
2.  The trial succeeds if the posterior probability that sensitivity
    exceeds 0.70 is at least 0.988.
3.  At an eligible interim analysis without success, the trial stops for
    futility if the predictive probability of success at 1,000
    participants is below 0.05.
4.  Otherwise, recruitment continues to the next analysis. A trial that
    reaches the final analysis without meeting the success criterion is
    unsuccessful.

Futility is binding. We use exact prediction, the default in
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
and
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md).
Both functions sum over the possible numbers of additional reference
positives and true positives to calculate the predictive probability. We
calculate the operating characteristics numerically and check them by
simulation.

## Choice of threshold and maximum sample size

The [GeneSearch
example](https://graemeleehickey.github.io/adaptDiag/articles/julian.md)
retains the published schedule ending at 700 participants and examines a
minimum of 60 histology positives. Here we select a schedule for a
separate sensitivity-only trial with a minimum of 35 reference
positives.

### Upper bound on type I error

We bound the probability of success by ignoring futility and calculating
the probability of meeting the sensitivity criterion at least once with
35 or more reference positives.

For sensitivity, let m denote the number of reference positives among
all participants who would be recruited up to the maximum sample size.
Conditional on m, all arrangements of these reference positives in the
recruitment sequence are equally likely, irrespective of prevalence. For
any given arrangement, replacing an incorrect classification with a
correct one cannot prevent a crossing of the success boundary. The
crossing probability under the null hypothesis is therefore greatest at
a sensitivity of 0.70.

We calculate the crossing probability at 0.70 for each possible value of
m. At any prevalence, the unconditional crossing probability is a
weighted average of these probabilities. Their maximum therefore bounds
the type I error rate across all prevalences.

For comparison, we also calculate a bound for a specificity endpoint
with a performance goal of 0.90 and a minimum of 100 reference
negatives. We use the same argument, conditioning on the number of
reference negatives. Requiring a threshold to satisfy both bounds is
conservative for the sensitivity-only trial. Specificity does not enter
its stopping rules.

With `fut = 0`,
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
ignores futility. Setting `tol = 0` retains all final reference counts.
The `conditional` component gives the crossing probability for each
possible number of reference positives, including counts that would be
rare at the anticipated prevalence of 20%. For specificity, m reference
positives imply N-m reference negatives.

``` r

crossing <- function(looks, threshold, endpoint) {
  operating_characteristics(
    sens_true = 0.70, spec_true = 0.90, prev_true = 0.20,
    endpoint = endpoint, sens_pg = 0.70, spec_pg = 0.90,
    succ_sens = threshold, succ_spec = threshold,
    n_at_looks = looks, min_pos = if (endpoint == "sens") 35 else 0,
    min_neg = if (endpoint == "spec") 100 else 0,
    fut = 0, tol = 0, details = TRUE
  )$conditional
}
```

### Comparison of analysis schedules

We consider maximum sample sizes of 850 and 1,000, with the first
analysis at 250 participants and subsequent analyses every 150
participants. For each schedule, we select the smallest threshold on the
grid for which both bounds are at most 5%. The table gives the bounds
for the six analyses ending at 1,000 participants.

``` r

screen_design <- function(looks, threshold) {
  sens <- crossing(looks, threshold, "sens")[["power"]]
  spec <- crossing(looks, threshold, "spec")[["power"]]
  data.frame(max_n = max(looks), threshold, sens = max(sens), spec = max(spec))
}

candidates <- c(0.985, 0.986, 0.987, 0.988, 0.989, 0.990)
screen <- do.call(
  rbind,
  lapply(c(850, 1000), function(cap) {
    looks <- seq(250, cap, 150)
    do.call(rbind, lapply(candidates, function(t) screen_design(looks, t)))
  })
)
screen$bound <- with(screen, pmax(sens, spec))
passing <- subset(screen, bound <= 0.05)
options_by_cap <- passing[!duplicated(passing$max_n), ]
stopifnot(identical(options_by_cap$max_n, c(850, 1000)))
```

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

We next consider power at 15% prevalence and a true sensitivity of
0.824. Ignoring futility gives an upper bound on power. We use
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
to evaluate both schedules at each qualifying threshold and retain the
threshold selected for each schedule. As above, `tol = 0` retains all
counts.

``` r

ceilings <- oc_grid(
  sens_true = 0.824, spec_true = 0.963, prev_true = 0.15,
  endpoint = "sens", sens_pg = 0.70,
  succ_sens = unique(options_by_cap$threshold),
  n_at_looks = list(seq(250, 850, 150), seq(250, 1000, 150)),
  min_pos = 35, min_neg = 0, fut = 0, tol = 0
)
options_by_cap <- merge(
  options_by_cap,
  data.frame(max_n = ceilings$max_n, threshold = ceilings$succ_sens,
             power_ceiling = ceilings$power),
  by = c("max_n", "threshold")
)
options_by_cap <- options_by_cap[order(options_by_cap$max_n), ]
qualify <- subset(options_by_cap, power_ceiling >= 0.90)
stopifnot(nrow(qualify) > 0)
selected <- qualify[1, ]
```

| Maximum N | Threshold | Largest error bound | Power upper bound at 15% |
|----------:|----------:|--------------------:|-------------------------:|
|       850 |     0.987 |               4.92% |                   89.59% |
|      1000 |     0.988 |               4.97% |                   93.43% |

With a maximum sample size of 850 and a threshold of 0.987, even the
upper bound on power is below 90%. We therefore evaluate the full
stopping rules for a maximum of 1,000 participants and a posterior
probability threshold of 0.988. This comparison does not establish the
smallest feasible maximum sample size.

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

The smallest qualifying threshold is **0.986**. The search adds an upper
bound on any omitted probability to each calculated error rate. This
comparison covers only the seven prevalences. We retain **0.988** for
the stronger bound across all prevalences derived above.

With the threshold fixed at 0.988, we use
[`sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
to compare the two schedules. We require at least 90% power at each
prevalence, excluding any probability omitted from the calculation.

``` r

sizing <- sample_size(
  data.frame(sens_true = 0.824, spec_true = 0.963, prev_true = prevalences),
  n_at_looks = list(seq(250, 850, 150), seq(250, 1000, 150)), power = 0.90,
  endpoint = "sens", sens_pg = 0.70, succ_sens = 0.988,
  min_pos = 35, min_neg = 0, fut = 0.05, method = "exact"
)
```

The minimum power is 87.40% with 850 participants and 92.08% with 1,000
participants. Only the latter schedule meets the target.

## Operating characteristics at 20% prevalence

We extract the results for the chosen design from both searches. The
probability of success is the type I error at the null boundary and
power under the alternative.

``` r

null <- subset(calibration$results, candidate == 0.988)
names(null)[names(null) == "type1_error"] <- "power"
alternative <- subset(sizing$results, max_n == 1000)
measures <- c("prev_true", "power", "early_success", "stop_futility", "n_avg")
at20 <- subset(rbind(null[measures], alternative[measures]), prev_true == 0.20)
```

At 20% prevalence, the one-sided type I error rate is **4.21%** and
power is **97.07%**. Under the alternative, the probability of early
success is 95.23% and mean enrolment is 419.2 participants.

We simulate 20,000 trials at the null boundary and 20,000 under the
alternative, using independent random number streams. The two-sided 95%
exact binomial confidence intervals quantify Monte Carlo uncertainty in
the estimated probabilities of success.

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
  a <- fit$args
  wins <- sum(out$trials$decision %in% c("early win", "late win"))
  ci <- binom.test(wins, a$n_trials)$conf.int
  stopifnot(wins / a$n_trials == out$summary$power)
  data.frame(
    endpoint = a$endpoint,
    sensitivity = a$sens_true,
    specificity = a$spec_true,
    prevalence = a$prev_true,
    threshold = a$succ_sens,
    max_n = max(a$n_at_looks),
    min_pos,
    min_neg,
    seed = a$seed,
    trials = a$n_trials,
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
stopifnot(selected$threshold == threshold, selected$max_n == max(looks))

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

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
single <- rbind(
  sensitivity_trial(0.70, 0.20, 20000L, seed = 61001L),
  sensitivity_trial(0.824, 0.20, 20000L, seed = 61002L)
)
```

| Sensitivity | Trials | Numerical | Simulated |     95% interval | Futility | Mean N |
|------------:|-------:|----------:|----------:|-----------------:|---------:|-------:|
|       0.700 | 20,000 |     4.21% |     4.29% |   4.01% to 4.58% |   92.48% |  449.8 |
|       0.824 | 20,000 |    97.07% |    97.25% | 97.01% to 97.47% |    1.95% |  419.2 |

The numerical probabilities of success lie within the corresponding
simulation intervals. The final two columns give the numerical
probability of stopping for futility and mean enrolment. At 20%
prevalence the adaptive design has higher power and lower mean enrolment
under the alternative than the fixed design with 544 participants,
although it allows recruitment of up to 1,000 participants.

### Effect of binding futility

We use
[`compare_rules()`](https://graemeleehickey.github.io/adaptDiag/reference/compare_rules.md)
to assess the effect of stopping for futility on type I error, power,
and mean enrolment. The reference rule continues recruitment after every
futility recommendation. The comparison is numerical and uses a separate
reference for each combination of sensitivity and prevalence.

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

We simulate 20,000 trials at 15% and 20% prevalence and 5,000 at each of
the other five prevalences, reusing the primary results at 20%. For each
prevalence, we calculate a one-sided exact binomial lower confidence
limit for power. The Bonferroni adjustment uses a tail probability of
0.05/14 to give at least 95% simultaneous coverage across the seven
prevalences in the sensitivity-only and
[GeneSearch](https://graemeleehickey.github.io/adaptDiag/articles/julian.md)
simulations.

``` r

# Reuse the primary power result at 20% and simulate the remaining points.
power_grid <- function(primary, simulate, first_seed) {
  prevalence <- seq(0.15, 0.30, by = 0.025)
  grid <- do.call(
    rbind,
    lapply(seq_along(prevalence), function(i) {
      p <- prevalence[i]
      if (p == 0.20) {
        return(primary)
      }
      simulate(
        prevalence = p,
        trials = if (p == 0.15) 20000L else 5000L,
        seed = first_seed + i
      )
    })
  )
  # One-sided exact lower limits, simultaneous across both designs.
  grid$power_lower <- with(
    grid,
    qbeta(0.05 / 14, successes, trials - successes + 1)
  )
  grid
}
```

``` r

single_grid <- power_grid(
  single[2, ],
  function(...) {
    sensitivity_trial(0.824, ...)
  },
  first_seed = 63000L
)
```

Check the numerical results against the simulations

``` r

check_oc <- function(sim, oc) {
  stopifnot(
    all(sim$prevalence == oc$prev_true),
    all(abs(sim$power - oc$power) < 5 * sim$power_mcse),
    all(abs(sim$n_avg - oc$n_avg) < 5 * sim$n_avg_mcse),
    all(abs(sim$stop_futility - oc$stop_futility) < 5 * sim$stop_futility_mcse)
  )
}
stopifnot(
  all.equal(binding$power[binding$sens_true == 0.70], null$power),
  all.equal(binding$power[binding$sens_true == 0.824], alternative$power)
)
check_oc(single, at20)
check_oc(single_grid, alternative)
stopifnot(all(single_grid$power_lower >= 0.90), all(null$power <= selected$sens))
```

![Simulated sensitivity power and simultaneous lower limits at seven
prevalences. All lower limits exceed 90
percent.](type1-error_files/figure-html/single-plot-1.png)

The solid line joins the numerical power values, the points give the
simulation estimates, and the bars extend to the simultaneous lower
confidence limits. The smallest lower limit is 91.39% at 15% prevalence.
All seven lower limits exceed 90% (dashed line). The power assessment is
specific to the seven prevalences considered. The type I error bound
applies at any prevalence under the assumed model.
