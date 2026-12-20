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

Futility is binding. With `method = "exact"`,
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
calculates the predictive probability by summing over the possible
numbers of additional reference positives and true positives. We use
simulation to estimate the operating characteristics of the design.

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
the type I error rate across all prevalences. The
[recursion](#calculation) at the end of the vignette gives these
probabilities directly.

For comparison, we also calculate a bound for a specificity endpoint
with a performance goal of 0.90 and a minimum of 100 reference
negatives. We use the same argument, conditioning on the number of
reference negatives. Requiring a threshold to satisfy both bounds is
conservative for the sensitivity-only trial. Specificity does not enter
its stopping rules.

### Comparison of analysis schedules

We consider maximum sample sizes of 850 and 1,000, with the first
analysis at 250 participants and subsequent analyses every 150
participants. For each schedule, we select the smallest threshold on the
grid for which both bounds are at most 5%. The table gives the bounds
for the six analyses ending at 1,000 participants.

| Threshold | Sensitivity null | Specificity null |
|----------:|-----------------:|-----------------:|
|     0.985 |            5.49% |            5.98% |
|     0.986 |            5.12% |            5.62% |
|     0.987 |            4.81% |            5.29% |
|     0.988 |            4.52% |            4.97% |
|     0.989 |            4.21% |            4.59% |
|     0.990 |            3.86% |            4.25% |

We next consider power at 15% prevalence. Averaging the corresponding
crossing probability at a true sensitivity of 0.824 over the binomial
distribution of the final reference-positive count gives an upper bound
on power. This calculation ignores binding futility.

| Maximum N | Threshold | Largest error bound | Power upper bound at 15% |
|----------:|----------:|--------------------:|-------------------------:|
|       850 |     0.987 |               4.92% |                   89.59% |
|      1000 |     0.988 |               4.97% |                   93.43% |

With a maximum sample size of 850 and a threshold of 0.987, even the
upper bound on power is below 90%. We therefore evaluate the full
stopping rules for a maximum of 1,000 participants and a posterior
probability threshold of 0.988. This comparison does not establish the
smallest feasible maximum sample size.

## Operating characteristics at 20% prevalence

We simulate 20,000 trials at the null boundary and 20,000 under the
alternative, using independent random number streams. The two-sided 95%
exact binomial confidence intervals quantify Monte Carlo uncertainty in
the estimated probabilities of success.

``` r

library(adaptDiag)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
workers <- 4L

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

looks <- seq(250, 1000, 150)
threshold <- 0.988
```

``` r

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
    method = "exact",
    n_trials = trials,
    seed = seed,
    ncores = workers
  )
  assess(fit, min_pos = 35, min_neg = 0)
}

single <- rbind(
  sensitivity_trial(0.70, 0.20, 20000L, seed = 61001L),
  sensitivity_trial(0.824, 0.20, 20000L, seed = 61002L)
)
```

| Sensitivity | Trials | Success |     95% interval | Futility | Mean N |
|------------:|-------:|--------:|-----------------:|---------:|-------:|
|       0.700 |  20000 |   4.29% |   4.01% to 4.58% |   92.45% |  449.5 |
|       0.824 |  20000 |  97.25% | 97.01% to 97.47% |    1.79% |  418.4 |

At a sensitivity of 0.70, the estimated type I error rate is 4.29%,
compared with the upper bound of 4.52% across all prevalences. At a
sensitivity of 0.824, estimated power is 97.25% and 95.41% of all trials
succeed at an interim analysis. Mean enrolment under the alternative is
418.4 participants, compared with 544 for the fixed design. The adaptive
design allows up to 1,000 participants and has higher power at 20%
prevalence.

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

![Simulated sensitivity power and simultaneous lower limits at seven
prevalences. All lower limits exceed 90
percent.](type1-error_files/figure-html/single-plot-1.png)

The points give the power estimates and the bars extend to the
simultaneous lower confidence limits. The smallest lower limit is 91.39%
at 15% prevalence. All seven lower limits exceed 90% (dashed line). The
power assessment is specific to the seven prevalences considered. The
type I error bound applies at any prevalence under the assumed model.

## Reproducing the calculations

The recursion keeps track of the probability of having crossed the
boundary and the distribution of classification errors among the
remaining trial paths. Conditional on m reference positives among n
participants, the probability that participant n is reference positive
is m/n. For specificity, the same calculation applies to reference
negatives.

``` r

# Maximum number of errors allowed by the posterior criterion at each m.
error_limit <- function(n_max, goal, threshold) {
  vapply(
    0:n_max,
    function(m) {
      errors <- 0:m
      pp <- pbeta(goal, 0.1 + (m - errors), 0.1 + errors, lower.tail = FALSE)
      sum(pp >= threshold) - 1L
    },
    integer(1)
  )
}

# Condition on the final reference count and ignore the other endpoint.
# Without futility, the crossing probability bounds the chance of success.
crossing <- function(looks, goal, threshold, minimum, truth = goal) {
  limit <- error_limit(max(looks), goal, threshold)
  if (max(limit) < 0) {
    return(numeric(max(looks) + 1L))
  }

  # Rows index reference counts and columns index classification errors.
  # Once errors exceed every limit, the path cannot contribute to a crossing.
  e <- 0:max(limit)
  n <- looks[1]
  alive <- outer(0:n, e, function(m, x) dbinom(x, m, 1 - truth))
  hit <- numeric(n + 1L)

  for (look in looks) {
    while (n < look) {
      n <- n + 1L
      w <- (0:n) / n
      # Given m in the group, participant n belongs to it with probability m/n.
      # If so, add one error with probability 1 - truth.
      hit <- (1 - w) * c(hit, 0) + w * c(0, hit)
      shifted <- cbind(0, alive[, seq_len(length(e) - 1L), drop = FALSE])
      added <- truth * alive + (1 - truth) * shifted
      alive <- (1 - w) * rbind(alive, 0) + w * rbind(0, added)
    }
    allowed <- ifelse(0:n >= minimum, limit[1:(n + 1L)], -1L)
    win <- outer(allowed, e, ">=")
    hit <- hit + rowSums(alive * win)
    alive[win] <- 0
  }
  hit
}
```

``` r

# Illustrative marginal error bounds for the sensitivity-only vignette.
screen_design <- function(looks, threshold) {
  sens <- crossing(looks, 0.70, threshold, minimum = 35)
  spec <- crossing(looks, 0.90, threshold, minimum = 100)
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

# The sensitivity-only trial requires at least 35 reference positives.
# This gives an upper bound on power before applying binding futility.
options_by_cap$power_ceiling <- mapply(
  function(cap, threshold) {
    p <- crossing(
      seq(250, cap, 150),
      0.70,
      threshold,
      minimum = 35,
      truth = 0.824
    )
    sum(dbinom(0:cap, cap, 0.15) * p)
  },
  options_by_cap$max_n,
  options_by_cap$threshold
)
qualify <- subset(options_by_cap, power_ceiling >= 0.90)
stopifnot(nrow(qualify) > 0)
selected <- qualify[1, ]
print(screen)
print(options_by_cap)
```

To reproduce both examples, install `adaptDiag` 0.1.1.9000, Rcpp, and a
C++ compiler for the GeneSearch calculation. Run
`Rscript data-raw/vignette-sims.R` from the repository root. Set
`workers` to the number of cores to use. Both vignettes read the code
and results from `vignettes/vignette-sims.rda`, which also records the
seeds, R session information, and checksums of the package R files.
