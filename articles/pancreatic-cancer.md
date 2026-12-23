# Planning a pancreatic cancer study with uncertain prevalence

How much should a diagnostic study be allowed to grow if fewer
participants than expected have the disease? Stark and Zapf (2020)
considered computed tomography (CT) for pancreatic cancer, using biopsy
as the reference standard. Planning at 30% prevalence gave 1,367
participants. At 10% prevalence their calculation required 3,870.

We reconstruct their sample sizes, then compare three designs. The
**fixed design** recruits 1,367 participants. **Blinded re-estimation**
revises this number using only biopsy results. A **Bayesian adaptive
design** uses both CT and biopsy results to decide whether to stop or
continue to a prespecified maximum. We use the same interim sample size
for the two adaptive designs.

These are planning scenarios. The Bayesian design and the comparison of
operating characteristics are our own. By default this vignette reads
`pancreatic-cancer-results.rda`. Set `refresh: true` under `params` in
the YAML header to repeat the calculations and 140,000 trial simulations
when knitting.

## Reconstructing the published sample sizes

The study must demonstrate both sensitivity above 75% and specificity
above 60%. We seek 80% joint power at 81% sensitivity and 66%
specificity. We use the upper tail of a two-sided 5% test for each
endpoint and assess one-sided type I error against 2.5%. Participants
are independent with constant prevalence, sensitivity, and specificity
within each scenario. Both results are available at each analysis.

Stark and Zapf (Section 2) initially allow for 90% power on each
endpoint. At 30% prevalence this gives a total of 1,693 in their
conventional calculation. Their alternative calculation allows different
marginal powers. For a given total sample size we insert the expected
biopsy-positive and biopsy-negative counts into their normal
approximation and multiply the two powers. We solve for the total giving
80%, round each reference count up, and then round up the larger implied
total.

``` r

library(adaptDiag)

prevalence <- c(0.10, 0.20, 0.30, 0.40, 0.47, 0.50, 0.60)
published <- c(3870, 1940, 1367, 1185, 1165, 1178, 1325)

normal_power <- function(n, goal, truth) {
  z <- sqrt(n) * (truth - goal) - qnorm(0.975) * sqrt(goal * (1 - goal))
  pnorm(z / sqrt(truth * (1 - truth)))
}

plan_n <- function(p) {
  fraction <- c(p, 1 - p)
  joint <- function(n) {
    normal_power(n * p, 0.75, 0.81) * normal_power(n * (1 - p), 0.60, 0.66)
  }
  n <- uniroot(function(n) joint(n) - 0.80, c(0, 1000 / min(fraction)))$root
  required <- ceiling(n * fraction)
  ceiling(max(required / fraction))
}

planned <- vapply(prevalence, plan_n, numeric(1))
stopifnot(all(planned == published))
```

| Prevalence | Published N | Calculated N | Power for sensitivity | Power for specificity |
|---:|---:|---:|---:|---:|
| 10% | 3870 | 3870 | 80.11% | 100.00% |
| 20% | 1940 | 1940 | 80.21% | 99.85% |
| 30% | 1367 | 1367 | 82.48% | 97.07% |
| 40% | 1185 | 1185 | 87.83% | 91.16% |
| 47% | 1165 | 1165 | 92.15% | 86.87% |
| 50% | 1178 | 1178 | 93.92% | 85.25% |
| 60% | 1325 | 1325 | 98.42% | 81.30% |

The totals reproduce Table 1 and the 30% planning value in Section 2.3.
The marginal powers above use the rounded totals. At low prevalence,
sensitivity determines recruitment because biopsy positives are scarce.
By 60% prevalence, specificity is the limiting endpoint. At 47%, the
value highlighted by the authors, the required sample size is 202
smaller than originally planned.

## Fixed enrolment and blinded re-estimation

We use the one-time reassessment in Section 3 of Stark and Zapf. After
684 participants (half the original plan, rounded up), we replace the
planning prevalence by the observed proportion of biopsy positives. All
pilot participants contribute to the final analysis. The CT results
remain masked until recruitment ends.

We impose an illustrative limit of 6,000 participants on re-estimation
and use that limit if the pilot contains only one reference group. In
both designs we require the lower limits of the two 95% logit confidence
intervals to exceed their goals (equation 10). With no errors the logit
is undefined, so we use the exact binomial lower limit. An empty group
cannot pass.

Calculate the revised sample sizes and average over the biopsy results

For each possible pilot count we sum over the binomial distribution of
additional biopsy positives. Conditional on both final reference counts,
the numbers of correct classifications are independent binomials. We
average their joint success probability over the pilot distribution.
This accounts for random denominators, which the initial normal
approximation replaces by their expectations.

``` r

pilot <- 684
cap <- 6000
m <- 0:pilot
revised <- rep(cap, length(m))
inside <- m > 0 & m < pilot
target <- vapply(m[inside] / pilot, plan_n, numeric(1))
revised[inside] <- pmin(cap, pmax(pilot, target))

cap_probability <- vapply(prevalence, function(p) {
  sum(dbinom(m[revised == cap], pilot, p))
}, numeric(1))

# Probability that the lower 95% confidence limit exceeds the goal
logit_power <- function(n, goal, truth) {
  if (n == 0) return(0)
  x <- seq_len(n)  # Zero correct classifications can never pass.
  lower <- rep(0.025^(1 / n), n)
  i <- x < n
  se <- sqrt(1 / x[i] + 1 / (n - x[i]))
  lower[i] <- plogis(qlogis(x[i] / n) - qnorm(0.975) * se)
  sum(dbinom(x[lower > goal], n, truth))
}

# Tabulate once for each possible reference group size, starting at zero.
rejection <- function(goal, truth) {
  vapply(0:cap, logit_power, numeric(1), goal = goal, truth = truth)
}
se_alt <- rejection(0.75, 0.81)
sp_alt <- rejection(0.60, 0.66)
se_null <- rejection(0.75, 0.75)
sp_null <- rejection(0.60, 0.60)

conditional <- function(pos, neg, weight) {
  c(power = sum(weight * se_alt[pos + 1] * sp_alt[neg + 1]),
    sens_null = sum(weight * se_null[pos + 1]),
    spec_null = sum(weight * sp_null[neg + 1]))
}

evaluate <- function(p) {
  pos <- 0:1367
  fixed <- conditional(pos, 1367 - pos, dbinom(pos, 1367, p))
  after_pilot <- function(i) {
    extra <- revised[i] - pilot
    added <- 0:extra
    total <- m[i] + added
    conditional(total, revised[i] - total, dbinom(added, extra, p))
  }
  weights <- dbinom(m, pilot, p)
  blinded <- drop(vapply(seq_along(m), after_pilot, numeric(3)) %*% weights)
  rbind(fixed = c(fixed, mean_n = 1367),
        blinded = c(blinded, mean_n = sum(weights * revised)))
}

reference <- lapply(prevalence, evaluate)
fixed <- do.call(rbind, lapply(reference, function(x) x["fixed", ]))
blinded <- do.call(rbind, lapply(reference, function(x) x["blinded", ]))
```

| Prevalence | Fixed power | Blinded power | Blinded mean N | At 6,000 |
|-----------:|------------:|--------------:|---------------:|---------:|
|        10% |      35.21% |        80.17% |         3922.7 |   0.065% |
|        20% |      63.34% |        80.10% |         1951.4 | \<0.001% |
|        30% |      79.83% |        80.02% |         1373.0 | \<0.001% |
|        40% |      86.75% |        79.86% |         1188.6 | \<0.001% |
|        47% |      87.37% |        79.91% |         1168.4 | \<0.001% |
|        50% |      86.74% |        79.87% |         1181.2 | \<0.001% |
|        60% |      81.22% |        80.00% |         1330.9 | \<0.001% |

At 10% prevalence, power falls to 35.21% with fixed enrolment.
Re-estimation restores it to 80.17% by increasing mean recruitment to
3,923. At 47% prevalence it reduces mean recruitment to 1,168. Power
stays close to 80% across these scenarios, although the normal
approximation does not guarantee that every value reaches 80%.

## A Bayesian design with a fixed maximum

Suppose the study can recruit at most 1,693 participants, the
conventional total reported by Stark and Zapf. At 684 participants we
now examine the paired CT and biopsy results. We use independent
Beta(0.1, 0.1) priors for sensitivity, specificity, and prevalence and
require at least one biopsy positive and one biopsy negative for a
decision.

1.  Stop for success when both posterior probabilities of exceeding
    their goals reach 0.99 at the same analysis.
2.  Otherwise, stop for futility when the predictive probability of
    meeting both criteria at 1,693 is below 5%. We treat futility as
    binding.
3.  If neither condition holds, continue to 1,693 and apply the same
    success criteria.

### Checking the one-sided error rate

Even if every futility recommendation were ignored, success would
require meeting both criteria at 684 or 1,693. For a fixed set of
reference results, more correct classifications can only help. We
therefore set the endpoint under test at its goal and the other at 100%.
Adding the two fixed-analysis probabilities gives an upper bound for
each partial null because some trials could satisfy the criteria at both
analyses.

``` r

at_look <- function(n, sensitivity, specificity) {
  operating_characteristics(
    sens_true = sensitivity, spec_true = specificity, prev_true = prevalence,
    endpoint = "both", sens_pg = 0.75, spec_pg = 0.60,
    prior_sens = c(0.1, 0.1), prior_spec = c(0.1, 0.1),
    succ_sens = 0.99, succ_spec = 0.99, n_at_looks = n,
    min_pos = 1, min_neg = 1
  )$power
}
sens_bound <- at_look(684, 0.75, 1) + at_look(1693, 0.75, 1)
spec_bound <- at_look(684, 1, 0.60) + at_look(1693, 1, 0.60)
```

| Design   | Sensitivity null | Specificity null |
|:---------|-----------------:|-----------------:|
| Fixed    |            2.38% |            2.46% |
| Blinded  |            2.37% |            2.48% |
| Bayesian |            2.43% |            2.07% |

The table gives the largest **upper bounds** over the seven prevalences
for each partial null. For the fixed and blinded designs we bound joint
rejection by the probability of rejecting the individual null, averaged
over the same reference counts. All bounds are below 2.5% on this grid.
The [sensitivity
example](https://graemeleehickey.github.io/adaptDiag/articles/type1-error.md)
illustrates a different bound that applies across all prevalences for a
single endpoint.

### Simulating power and recruitment

With large samples and appreciable error rates on both endpoints,
tracking every combination of counts would exceed the memory limit of
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
for this two-analysis design. We simulate 20,000 trials per prevalence
instead. Within each trial `method = "exact"` sums the predictive
probabilities without Monte Carlo sampling.

``` r

adaptive_trial <- function(prevalence, seed) {
  fit <- multi_trial(
    sens_true = 0.81, spec_true = 0.66, prev_true = prevalence,
    endpoint = "both", sens_pg = 0.75, spec_pg = 0.60,
    succ_sens = 0.99, succ_spec = 0.99,
    prior_sens = c(0.1, 0.1), prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1), n_at_looks = c(684, 1693),
    method = "exact", n_trials = 20000L, seed = seed
  )
  result <- summarise_trials(
    fit, min_pos = 1, min_neg = 1, fut = 0.05,
    details = TRUE, print_table = FALSE
  )
  final <- subset(fit$sims, n == 1693)
  data.frame(
    prevalence, seed, trials = nrow(final),
    early = mean(result$trials$decision == "early win"),
    final_only = mean(final$pp_sens >= 0.99 & final$pp_spec >= 0.99),
    result$summary
  )
}
```

``` r

adaptive <- do.call(rbind, Map(adaptive_trial, prevalence, 81001:81007))
```

| Prevalence |  Power |  MCSE | Early success | Futility | Mean N |
|-----------:|-------:|------:|--------------:|---------:|-------:|
|        10% | 35.43% | 0.34% |        10.82% |   17.39% | 1408.4 |
|        20% | 62.91% | 0.34% |        19.16% |    8.50% | 1413.9 |
|        30% | 79.73% | 0.28% |        26.12% |    4.70% | 1382.0 |
|        40% | 87.10% | 0.24% |        30.09% |    3.42% | 1354.9 |
|        47% | 87.89% | 0.23% |        31.85% |    3.20% | 1339.3 |
|        50% | 86.65% | 0.24% |        30.96% |    3.23% | 1348.0 |
|        60% | 80.53% | 0.28% |        28.75% |    4.42% | 1358.3 |

MCSE is the Monte Carlo standard error of estimated power. At 30%
prevalence we estimate 79.73% power (MCSE 0.28 percentage points). This
is close to the target, with insufficient precision to claim that power
reaches 80%. The largest Monte Carlo standard error of mean enrolment is
3.4 participants.

### Checking the simulation at each analysis

[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
generates outcomes even after a stopping criterion is met. We can
therefore compare success at each analysis in isolation with the
corresponding numerical probability. The final-only calculation ignores
all interim decisions.

``` r

check_look <- function(estimate, n) {
  exact <- at_look(n, 0.81, 0.66)
  (estimate - exact) / sqrt(exact * (1 - exact) / adaptive$trials)
}
differences <- c(
  check_look(adaptive$early, 684),
  check_look(adaptive$final_only, 1693)
)
max(abs(differences))
#> [1] 1.611529
```

The output gives the largest absolute difference across the 14
comparisons in Monte Carlo standard errors. This checks classification
and recruitment at the two sample sizes separately. The adaptive result
also depends on predictive stopping.

## Comparing the designs

![Joint power and mean enrolment for the fixed, blinded, and Bayesian
designs. At low prevalence only blinded re-estimation maintains power
near 80 percent, at the cost of much higher
recruitment.](pancreatic-cancer_files/figure-html/design-plot-1.png)

The points represent the seven scenarios. The dotted line marks the
power target. The power curves for fixed enrolment and Bayesian stopping
almost coincide. At the planning prevalence of 30%, their respective
powers are 79.83% and 79.73%, with mean enrolments of 1,367 and 1,382.

At 47% prevalence, estimated Bayesian power is 87.89% with mean
enrolment of 1,339. Blinded re-estimation uses about 171 fewer
participants on average, with power close to 80%. The designs differ in
their recruitment limits and success criteria as well as the information
used at interim.

At 10% prevalence, even recruiting all 1,693 participants yields only
about 169 biopsy positives on average. The option to stop early cannot
compensate for this shortage. If 10% is plausible and 80% power is
essential, the proposed maximum needs to be reconsidered. The
[GeneSearch
example](https://graemeleehickey.github.io/adaptDiag/articles/julian.md)
shows how to assess alternative schedules against explicit power and
type I error targets.

## Reference

Stark M, Zapf A (2020). Sample size calculation and re-estimation based
on the prevalence in a single-arm confirmatory diagnostic accuracy
study. *Statistical Methods in Medical Research*, **29**(10), 2958–2971.
[doi:10.1177/0962280220913588](https://doi.org/10.1177/0962280220913588).
