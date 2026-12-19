# Evaluating sensitivity and specificity for the GeneSearch assay

Julian et al. (2008) evaluated the GeneSearch Breast Lymph Node assay
for intraoperative detection of sentinel lymph node metastases in
patients with early-stage breast cancer. Histology was the reference
standard. We first consider the design described by Broglio et
al. (2014, Section 6) and then illustrate how to recalibrate the design
with sensitivity and specificity as co-primary endpoints.

The objective is to demonstrate that sensitivity exceeds 0.70 and
specificity exceeds 0.90. We require at least 90% power to meet both
criteria at a true sensitivity of 0.824 and specificity of 0.963, with a
one-sided type I error rate of at most 5%. The anticipated prevalence is
20%.

## The design reported by Broglio et al.

The first analysis was planned after 200 participants, with subsequent
analyses every 50 participants up to a maximum of 700. Success required
both posterior probabilities of exceeding the respective performance
goals to be at least 0.985. The R code in the Appendix requires at least
35 histology-positive participants for a decision, with no minimum
number of histology negatives. It specifies independent Beta(0.1, 0.1)
priors for sensitivity, specificity, and prevalence, and uses 10,000
predictive draws to assess futility.

Broglio et al. (2014, Section 6) report an overall type I error rate
below 5%. The prevalence and combinations of sensitivity and specificity
used for that assessment are not given in Section 6. We therefore
examine two illustrative partial nulls at prevalences of 10% and 20%. In
each case, one parameter is at its performance goal and the other is 1.
The table gives our calculations for these scenarios.

| Prevalence | Se = 0.70, Sp = 1 | Se = 1, Sp = 0.90 |
|-----------:|------------------:|------------------:|
|     10.00% |             4.51% |             4.19% |
|     20.00% |             5.79% |             5.93% |

For both partial nulls, the type I error rate is below 5% at 10%
prevalence and above 5% at 20% prevalence. At lower prevalence, the
requirement for 35 reference positives can delay the first eligible
analysis. The results at 20% prevalence show that the published rules do
not control the type I error rate over the full joint null hypothesis.

We calculate the probability of reaching each analysis for each possible
reference count and number of classification errors on the endpoint at
its null boundary. The other endpoint has no observed errors, although
its predictive distribution still allows for future errors.

If the joint predictive probability of success is q, the number of
successful predictions in 10,000 draws follows a
\mathrm{Binomial}(10000, q) distribution. For the table, we average over
this distribution using the futility rule in the Appendix, which stops
the trial at 500 or fewer successful predictions. The strict inequality
in Section 6 corresponds to 499 or fewer. Both conventions give the same
percentages to two decimal places in these scenarios.

## Revised design and decision rules

We assume independent observations, constant prevalence and test
performance, and complete paired test results at each analysis. We
retain the independent Beta(0.1, 0.1) priors.

Analyses are planned after 250, 400, 550, 700, 850, and 1,000
participants. A decision requires at least 35 reference positives and
100 reference negatives, including at the final analysis. The minimum
for specificity is particularly relevant at high prevalence, when
relatively few participants are reference negative.

Let D denote the data available at an eligible analysis. For the trial
to succeed, both posterior probability criteria must be met at the same
analysis.

P(\mathrm{Se} \> 0.70 \mid D) \ge 0.988 \quad \text{and} \quad
P(\mathrm{Sp} \> 0.90 \mid D) \ge 0.988.

If the success criteria are not met at an eligible interim analysis, the
trial stops for futility when the predictive probability of meeting both
criteria at 1,000 participants is below 0.05. Futility is binding. A
trial reaching the final analysis without meeting both minimum counts
and both posterior probability criteria is unsuccessful.

Conditional on the number of additional reference positives, the future
numbers of true positives and true negatives are independent. With
`method = "exact"`,
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
multiplies the two conditional probabilities of success and averages the
product over the predictive distribution of the number of additional
reference positives. Multiplying the two marginal probabilities would
ignore their dependence on the same reference counts.

## Type I error with co-primary endpoints

The joint null hypothesis holds if sensitivity is at most 0.70 or
specificity is at most 0.90 (Stark and Zapf, 2020). Setting both
parameters equal to their performance goals examines only one point in
this null space. We also consider the two partial nulls, with one
parameter at its goal and the other above its goal.

Suppose that sensitivity is at most 0.70. Even with perfect specificity,
a successful trial must cross the sensitivity boundary at least once
with 35 or more reference positives. The probability of this crossing,
ignoring futility and both requirements for specificity, is therefore an
upper bound on the probability of joint success. The same argument
applies when specificity is at most 0.90, retaining the minimum of 100
reference negatives.

The [calibration
vignette](https://graemeleehickey.github.io/adaptDiag/articles/type1-error.md)
calculates the crossing probability for each endpoint at its null
boundary, conditional on the final number in the corresponding reference
group. Taking the maximum over all possible counts gives an upper bound
valid at any prevalence under the assumed model. Since joint success
requires both criteria to be met, the larger of the two bounds covers
the entire joint null hypothesis.

| Threshold | Sensitivity null | Specificity null | Joint error bound |
|----------:|-----------------:|-----------------:|------------------:|
|     0.985 |            5.49% |            5.98% |             5.98% |
|     0.986 |            5.12% |            5.62% |             5.62% |
|     0.987 |            4.81% |            5.29% |             5.29% |
|     0.988 |            4.52% |            4.97% |             4.97% |
|     0.989 |            4.21% |            4.59% |             4.59% |
|     0.990 |            3.86% |            4.25% |             4.25% |

With a maximum sample size of 1,000, the lowest threshold on the grid
satisfying the 5% criterion is 0.988. The corresponding upper bound is
4.97%. An upper bound exceeding 5% does not establish that the type I
error rate exceeds 5%. For the five-analysis schedule ending at 850, the
lowest threshold satisfying the criterion was 0.987. At this threshold,
even the upper bound on power at 15% prevalence was below 90%.

## Operating characteristics at 20% prevalence

We simulate trials independently under the alternative and five null
scenarios. In four of the null scenarios, one parameter is at its
performance goal and the other is either 1 or its value under the
alternative. In the fifth, both parameters are at their goals. The
two-sided 95% exact binomial confidence intervals quantify Monte Carlo
uncertainty in the estimated probabilities of success.

``` r

library(adaptDiag)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
workers <- 4L
looks <- seq(250, 1000, 150)
threshold <- 0.988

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

joint_trial <- function(sensitivity, specificity, prevalence, trials, seed) {
  fit <- multi_trial(
    sens_true = sensitivity,
    spec_true = specificity,
    prev_true = prevalence,
    endpoint = "both",
    sens_pg = 0.70,
    spec_pg = 0.90,
    succ_sens = threshold,
    succ_spec = threshold,
    prior_sens = c(0.1, 0.1),
    prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1),
    n_at_looks = looks,
    method = "exact",
    n_trials = trials,
    seed = seed,
    ncores = workers
  )
  assess(fit, min_pos = 35, min_neg = 100)
}

joint <- rbind(
  joint_trial(0.824, 0.963, 0.20, 20000L, seed = 72001L),
  joint_trial(0.70, 1.00, 0.20, 20000L, seed = 72002L),
  joint_trial(1.00, 0.90, 0.20, 20000L, seed = 72003L),
  joint_trial(0.70, 0.963, 0.20, 10000L, seed = 72004L),
  joint_trial(0.824, 0.90, 0.20, 10000L, seed = 72005L),
  joint_trial(0.70, 0.90, 0.20, 20000L, seed = 72006L)
)
```

### Power and enrolment

| Trials |  Power |     95% interval | Early success | Futility | Mean N |
|-------:|-------:|-----------------:|--------------:|---------:|-------:|
|  20000 | 97.07% | 96.83% to 97.30% |        95.20% |    1.95% |    426 |

Of the 20,000 trials simulated under the alternative, 19,414 meet both
criteria, giving an estimated joint power of 97.07%. Mean enrolment is
426 participants (Monte Carlo standard error 1.4), with a mean of 85.2
reference positives at stopping.

### Type I error

| Sensitivity | Specificity | Trials | Type I error |   95% interval | Mean N |
|------------:|------------:|-------:|-------------:|---------------:|-------:|
|       0.700 |       1.000 |  20000 |        4.27% | 3.99% to 4.56% |  449.3 |
|       1.000 |       0.900 |  20000 |        4.21% | 3.94% to 4.50% |  451.2 |
|       0.700 |       0.963 |  10000 |        4.17% | 3.79% to 4.58% |  444.0 |
|       0.824 |       0.900 |  10000 |        3.27% | 2.93% to 3.64% |  432.6 |
|       0.700 |       0.900 |  20000 |        0.06% | 0.03% to 0.10% |  297.5 |

The estimated type I error rates are 4.27% at the sensitivity boundary
with perfect specificity and 4.21% at the specificity boundary with
perfect sensitivity. When both parameters are at their performance
goals, the estimate is only 0.06%. Considering this scenario alone would
understate the type I error rate under the partial nulls.

## Effect of prevalence on power

As prevalence increases, more observations contribute to the estimation
of sensitivity and fewer to the estimation of specificity. We simulate
20,000 trials at 15% and 20% prevalence and 5,000 at each of the other
five prevalences, reusing the primary results at 20%. The one-sided
exact binomial lower confidence limits use a Bonferroni adjustment with
tail probability 0.05/14, giving at least 95% simultaneous coverage
across the seven prevalences and both designs.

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

joint_grid <- power_grid(
  joint[1, ],
  function(...) {
    joint_trial(0.824, 0.963, ...)
  },
  first_seed = 74000L
)
```

![Estimated joint power and simultaneous lower confidence limits at
seven prevalences. Every lower limit exceeds 90
percent.](julian_files/figure-html/prevalence-plot-1.png)

The points give the joint power estimates and the bars extend to the
simultaneous lower confidence limits. The smallest lower limit is 91.51%
at 15% prevalence, above the 90% target (dashed line). This assessment
is specific to the seven prevalences, the assumed sensitivity and
specificity, and the stated prediction method.

## Reproducing the calculations

The function `published_error()` in `data-raw/vignette-sims.R` computes
the two partial-null probabilities for the original rules. It uses the
beta-binomial predictive distribution, including the possibility of no
additional reference positives. The calculation discards less than
10^{-10} total probability per scenario.

To reproduce both examples, install `adaptDiag` 0.1.1.9000 and run
`Rscript data-raw/vignette-sims.R` from the package source directory.
Set `workers` to the number of cores to use. Both vignettes read the
code and results from `vignettes/vignette-sims.rda`, which also records
the seeds, R session information, and checksums of the package R files.

## References

Broglio KR, Connor JT, Berry SM (2014). Not too big, not too small: a
Goldilocks approach to sample size selection. *Journal of
Biopharmaceutical Statistics*, **24**(3), 685–705.
[doi:10.1080/10543406.2014.888569](https://doi.org/10.1080/10543406.2014.888569).

Julian TB, Blumencranz P, Deck K, Whitworth P, Berry DA, Berry SM, et
al. (2008). Novel intraoperative molecular test for sentinel lymph node
metastases in patients with early-stage breast cancer. *Journal of
Clinical Oncology*, **26**(20), 3338–3345.
[doi:10.1200/JCO.2007.14.0665](https://doi.org/10.1200/JCO.2007.14.0665).

Stark M, Zapf A (2020). Sample size calculation and re-estimation based
on the prevalence in a single-arm confirmatory diagnostic accuracy
study. *Statistical Methods in Medical Research*, **29**(10), 2958–2971.
[doi:10.1177/0962280220913588](https://doi.org/10.1177/0962280220913588).
