# Calibrating a success threshold for sensitivity

This single-endpoint example adapts the [GeneSearch
design](https://graemeleehickey.github.io/adaptDiag/articles/julian.md),
which required both sensitivity and specificity. We want at least 90%
power to demonstrate that sensitivity exceeds 0.70, with a one-sided
type I error of at most 5%. The planning assumptions are a true
sensitivity of 0.824 and a prevalence of 20%. We also check power at
seven prevalences from 15% to 30%. We assume independent recruitment,
constant prevalence and test performance, and paired results for every
participant at each analysis.

**The selected design has six analyses and a maximum of 1,000
participants.** At 20% prevalence, estimated power is 97.25% and mean
enrolment under the alternative is 418.4. The upper bound on type I
error is 4.52% across prevalences.

## Fixed sample size benchmark

Start with a single one-sided exact binomial test at the 5% level.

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

With exactly 104 reference positives, at least 81 true positives are
required. Enrolling until the 104th reference positive gives an expected
total of 520 participants. Fixing the total at that value instead leaves
the denominator random. Conditional power varies with the reference
count and can decrease when the critical count increases.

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

A fixed total of 520 gives 88.70% power. The first fixed total attaining
90% power is 544. This benchmark uses a one-sided exact binomial test.

## Decision rules

Analyse the accumulating data at 250, 400, 550, 700, 850, and 1,000
participants. Use independent Beta(0.1, 0.1) priors for sensitivity,
specificity, and prevalence. Only sensitivity contributes to the success
criterion.

1.  Require at least 35 reference positives before making any decision.
    If fewer than 35 are available at the last analysis, the trial is
    unsuccessful.
2.  Declare success if the posterior probability that sensitivity
    exceeds 0.70 is at least 0.988.
3.  Otherwise, at an interim analysis, stop for binding futility if the
    predictive probability of meeting the success criterion at 1,000 is
    below 0.05.
4.  If neither rule applies, continue to the next analysis or declare
    failure at 1,000.

The package calculates the predictive probability by summing over future
reference counts and correctly classified positives using
`method = "exact"`. We still simulate the observed trials to assess the
complete stopping rule.

## Choose the threshold and maximum sample size

We use a common schedule and posterior threshold for this design and the
[co-primary
design](https://graemeleehickey.github.io/adaptDiag/articles/julian.md).
This allows a direct comparison of the two sets of decision rules. Both
designs require at least 35 reference positives. The co-primary design
also requires at least 100 reference negatives and success on both
endpoints at the same analysis.

### Bound the type I error

First ignore futility. For each endpoint, retain its own minimum
reference count and ignore any requirement for the other endpoint.
Success in the actual trial implies that the relevant endpoint crossed
its posterior threshold at least once under these less restrictive
rules.

For sensitivity, condition on the number of reference positives among
all participants who would be recruited by the maximum sample size.
Given that number, their positions in the recruitment sequence are
uniformly distributed. The probability of crossing can therefore be
calculated without specifying prevalence. At a fixed sequence of
reference results, a correct classification in place of an error can
only increase the chance of crossing. Thus the largest probability under
the sensitivity null occurs at 0.70.

We calculate the crossing probability at 0.70 for every possible final
positive count and take the maximum. The unconditional probability at
any prevalence is a weighted average of those conditional probabilities
and cannot exceed this maximum. Repeat the calculation for specificity
at 0.90 using reference negatives. For the joint claim, at least one
endpoint is null, so the larger of its two bounds suffices. The
[calculation below](#calculation) uses no simulation.

### Screen the two schedules

Start at 250 and analyse every additional 150 participants. For each
maximum sample size, select the lowest threshold on the grid for which
both endpoint bounds are at most 5%. The table shows the bounds for the
six analyses ending at 1,000.

| Threshold | Sensitivity null | Specificity null |
|----------:|-----------------:|-----------------:|
|     0.985 |            5.49% |            5.98% |
|     0.986 |            5.12% |            5.62% |
|     0.987 |            4.81% |            5.29% |
|     0.988 |            4.52% |            4.97% |
|     0.989 |            4.21% |            4.59% |
|     0.990 |            3.86% |            4.25% |

Next consider power at 15% prevalence, where fewer reference positives
are expected. Calculate the probability of crossing the sensitivity
threshold with at least 35 reference positives under the alternative,
averaging over the binomial distribution of the final positive count.
Ignoring futility and all specificity requirements gives an upper bound
on power for either design.

| Maximum N | Threshold | Largest error bound | Power upper bound at 15% |
|----------:|----------:|--------------------:|-------------------------:|
|       850 |     0.987 |               4.92% |                   89.59% |
|      1000 |     0.988 |               4.97% |                   93.43% |

At the lowest common threshold that passes the error check for 850
participants, even the upper bound on power falls short of 90%. With
1,000, the bound leaves room for the loss in power from binding
futility. We therefore evaluate the complete rules at 1,000 with a
threshold of 0.988. This comparison does not establish the smallest
possible maximum sample size.

## Confirm the operating characteristics

The following code uses fresh random number streams for the null and
alternative. Each trial contributes one decision at its stopping time.
The two-sided 95% exact binomial intervals describe Monte Carlo
uncertainty in the success proportions.

``` r

library(adaptDiag)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
workers <- 4L
looks <- seq(250, 1000, 150)
threshold <- 0.988

assess <- function(fit, min_pos, min_neg) {
  out <- summarise_trials(fit, min_pos = min_pos, min_neg = min_neg,
                          fut = 0.05, details = TRUE, print_table = FALSE)
  a <- fit$args
  wins <- sum(out$trials$decision %in% c("early win", "late win"))
  ci <- binom.test(wins, a$n_trials)$conf.int
  stopifnot(wins / a$n_trials == out$summary$power)
  data.frame(
    endpoint = a$endpoint, sensitivity = a$sens_true, specificity = a$spec_true,
    prevalence = a$prev_true, threshold = a$succ_sens, max_n = max(a$n_at_looks),
    min_pos, min_neg, seed = a$seed, trials = a$n_trials, successes = wins,
    lower = ci[1], upper = ci[2], early = mean(out$trials$decision == "early win"),
    out$summary
  )
}
```

``` r

sensitivity_trial <- function(sensitivity, prevalence, trials, seed) {
  fit <- multi_trial(
    sens_true = sensitivity, spec_true = 0.963, prev_true = prevalence,
    endpoint = "sens", sens_pg = 0.70, succ_sens = threshold,
    prior_sens = c(0.1, 0.1), prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1), n_at_looks = looks,
    method = "exact", n_trials = trials, seed = seed, ncores = workers
  )
  assess(fit, min_pos = 35, min_neg = 0)
}

single <- rbind(
  sensitivity_trial(0.70,  0.20, 20000L, seed = 61001L),
  sensitivity_trial(0.824, 0.20, 20000L, seed = 61002L)
)
```

| Sensitivity | Trials | Success |     95% interval | Futility | Mean N |
|------------:|-------:|--------:|-----------------:|---------:|-------:|
|       0.700 |  20000 |   4.29% |   4.01% to 4.58% |   92.45% |  449.5 |
|       0.824 |  20000 |  97.25% | 97.01% to 97.47% |    1.79% |  418.4 |

The simulated type I error is 4.29% at the null boundary. Under the
alternative, 95.41% of all trials succeed early. Mean enrolment is below
the fixed benchmark, although the adaptive design can recruit up to
1,000 and has higher power at 20% prevalence.

## Power across prevalences

We use 20,000 trials at 15% and 20% prevalence and 5,000 at each
remaining point. We reuse the primary result at 20%. For both designs
combined, we calculate simultaneous 95% lower confidence limits for
power using one-sided exact binomial limits with tail probability
0.05/14. The adjustment covers seven prevalence points for each of the
two designs.

``` r

# Reuse the primary power result at 20% and simulate the remaining points.
power_grid <- function(primary, simulate, first_seed) {
  prevalence <- seq(0.15, 0.30, by = 0.025)
  grid <- do.call(rbind, lapply(seq_along(prevalence), function(i) {
    p <- prevalence[i]
    if (p == 0.20) return(primary)
    simulate(prevalence = p, trials = if (p == 0.15) 20000L else 5000L,
             seed = first_seed + i)
  }))
  # One-sided exact lower limits, simultaneous across both designs.
  grid$power_lower <- with(grid, qbeta(0.05 / 14, successes, trials - successes + 1))
  grid
}
```

``` r

single_grid <- power_grid(single[2, ], function(...) {
  sensitivity_trial(0.824, ...)
}, first_seed = 63000L)
```

![Simulated sensitivity power and simultaneous lower limits at seven
prevalences. All lower limits exceed 90
percent.](type1-error_files/figure-html/single-plot-1.png)

The points show estimated power. The lower ends of the bars give the
simultaneous lower limits. The smallest limit is 91.39% at 15%
prevalence. All seven exceed the dashed 90% target. The power assessment
applies to the evaluated points, whereas the type I error bound holds
for every prevalence under the stated model.

## Reproduce the calculations

The following recursion tracks the probability of having crossed at a
previous analysis and the distribution of errors among paths still
eligible to cross. Conditional on m reference positives among n
participants, the latest participant is reference positive with
probability m/n. The same update applies to reference negatives when
evaluating specificity.

``` r

# Maximum number of errors allowed by the posterior criterion at each m.
error_limit <- function(n_max, goal, threshold) {
  vapply(0:n_max, function(m) {
    errors <- 0:m
    pp <- pbeta(goal, 0.1 + (m - errors), 0.1 + errors, lower.tail = FALSE)
    sum(pp >= threshold) - 1L
  }, integer(1))
}

# Ignore futility and the complementary endpoint. Given m members of the
# reference group at the last look, return the probability of ever crossing.
crossing <- function(looks, goal, threshold, minimum, truth = goal) {
  limit <- error_limit(max(looks), goal, threshold)
  if (max(limit) < 0) return(numeric(max(looks) + 1L))

  # Rows index reference counts, columns index classification errors.
  # Once errors exceed every limit, the path cannot contribute to a crossing.
  e <- 0:max(limit)
  n <- looks[1]
  alive <- outer(0:n, e, function(m, x) dbinom(x, m, 1 - truth))
  hit <- numeric(n + 1L)

  for (look in looks) {
    while (n < look) {
      n <- n + 1L
      w <- (0:n) / n
      # Given m at n, the latest participant belongs to the group with
      # probability m/n. If so, add one error with probability 1 - truth.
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

screen_design <- function(looks, threshold) {
  sens <- crossing(looks, 0.70, threshold, minimum = 35)
  spec <- crossing(looks, 0.90, threshold, minimum = 100)
  data.frame(max_n = max(looks), threshold,
             sens = max(sens), spec = max(spec))
}

candidates <- c(0.985, 0.986, 0.987, 0.988, 0.989, 0.990)
screen <- do.call(rbind, lapply(c(850, 1000), function(cap) {
  looks <- seq(250, cap, 150)
  do.call(rbind, lapply(candidates, function(t) screen_design(looks, t)))
}))
screen$bound <- with(screen, pmax(sens, spec))
passing <- subset(screen, bound <= 0.05)
options_by_cap <- passing[!duplicated(passing$max_n), ]
stopifnot(identical(options_by_cap$max_n, c(850, 1000)))

# Both designs require a sensitivity crossing with at least 35 positives.
# This gives an upper bound on power before applying binding futility.
options_by_cap$power_ceiling <- mapply(function(cap, threshold) {
  p <- crossing(seq(250, cap, 150), 0.70, threshold, minimum = 35, truth = 0.824)
  sum(dbinom(0:cap, cap, 0.15) * p)
}, options_by_cap$max_n, options_by_cap$threshold)
qualify <- subset(options_by_cap, power_ceiling >= 0.90)
stopifnot(nrow(qualify) > 0)
selected <- qualify[1, ]
print(screen)
print(options_by_cap)
```

The tables and figure use saved results from `adaptDiag` 0.1.1.9000. The
code shown here comes from the script that generated them. With this
version installed, run `Rscript data-raw/vignette-sims.R` from the
package source directory to regenerate both vignettes’ results. The file
`vignettes/vignette-sims.rda` contains the calibration results, scenario
summaries, seeds, generating code, R session information, and checksums
of the package R files. Change `workers` to use fewer cores.
