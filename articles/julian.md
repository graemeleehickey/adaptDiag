# Evaluating sensitivity and specificity for the GeneSearch assay

Julian et al. (2008) evaluated an intraoperative assay for sentinel
lymph node metastases in patients with early-stage breast cancer.
Broglio et al. (2014, Section 6) describe the adaptive design of this
trial. Here we consider a new design for the same endpoints. We want at
least 90% power to demonstrate **both sensitivity above 0.70 and
specificity above 0.90**, while controlling the one-sided type I error
at 5%.

For the revised design at 20% prevalence, estimated joint power is
**97.07%** and mean enrolment under the alternative is 426. The type I
error bound is 4.97%, including when only one endpoint is at its goal
and the other has perfect performance.

## The design reported by Broglio et al.

The trial had planned analyses from 200 to 700 participants in steps of
50. Both posterior probabilities of exceeding the respective goals had
to reach 0.985. The Appendix of Broglio et al. requires at least 35
histology positives, sets no minimum for negatives, and uses 10,000
predictive draws for futility. Section 6 reports overall type I error
below 5% but does not specify the prevalence or the combinations of
sensitivity and specificity used for that assessment.

To see why these assumptions matter, we evaluate the published rules at
two illustrative prevalences, using the independent Beta(0.1, 0.1)
priors in the Appendix. We set one endpoint at its goal and the other
at 1. The table gives our partial-null calculations. The authors did not
tabulate these scenarios.

| Prevalence | Se = 0.70, Sp = 1 | Se = 1, Sp = 0.90 |
|-----------:|------------------:|------------------:|
|     10.00% |             4.51% |             4.19% |
|     20.00% |             5.79% |             5.93% |

Both probabilities are below 5% at 10% prevalence and above 5% at 20%.
With fewer reference positives, the 35-positive minimum can postpone the
first eligible analysis. The reported control is consistent with some
scenarios, but the published rules do not ensure control over the full
joint null at 20% prevalence.

We enumerate the probabilities of reaching each analysis with a given
reference count and number of classification errors on the null
endpoint. The other endpoint has no observed errors, although its
posterior still allows future errors. For a predictive probability q of
joint success, the number of successful predictions follows a
\mathrm{Binomial}(10000, q) distribution. We integrate over this count
using the Appendix code’s futility rule of 500 or fewer successes. The
text in Section 6 uses a strict inequality. Both conventions give the
same percentages to two decimal places here.

## Revised design and decision rules

Compare the GeneSearch Breast Lymph Node assay with histology. Assume
independent recruitment, constant prevalence and test performance, and
paired test results for every participant at each analysis. Under the
alternative, sensitivity is 0.824 and specificity is 0.963. Assign
sensitivity, specificity, and prevalence independent Beta(0.1, 0.1)
priors.

Analyse the data at 250, 400, 550, 700, 850, and 1,000 participants.
Require at least 35 reference positives and 100 reference negatives
before making any decision, including final success. The latter minimum
protects against declaring success on very few reference negatives when
prevalence is high.

Both posterior conditions must hold at the **same eligible analysis**.

P(\mathrm{Se} \> 0.70 \mid D) \ge 0.988 \quad \text{and} \quad
P(\mathrm{Sp} \> 0.90 \mid D) \ge 0.988.

If the trial has not succeeded at an eligible interim analysis, stop for
binding futility if the predictive probability of meeting both
conditions at 1,000 is below 0.05. Otherwise continue. A trial that
reaches 1,000 without meeting both minimum counts and both posterior
criteria is unsuccessful.

For this revised design, `method = "exact"` replaces the 10,000
predictive draws. At each interim analysis,
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
calculates both probabilities of success conditional on each possible
number of future reference positives. It multiplies them within each
split and averages over the predictive distribution of the split.
Multiplying the two marginal predictions would ignore their shared
dependence on the reference counts.

## Control type I error under the partial nulls

The joint null hypothesis holds if sensitivity is at most 0.70 **or**
specificity is at most 0.90 (Stark and Zapf, 2020). A trial with both
endpoints at their goals addresses only one configuration of this null.
In a partial null, the other endpoint can be well above its goal.

Consider first sensitivity at or below 0.70. Even if specificity is
perfect, joint success requires the sensitivity criterion to hold at
least once with 35 or more reference positives. Ignoring futility, the
specificity criterion, and the minimum number of reference negatives can
only increase the probability of such a crossing. The corresponding
argument applies to specificity at or below 0.90, retaining the minimum
of 100 negatives.

The [calibration
vignette](https://graemeleehickey.github.io/adaptDiag/articles/type1-error.md)
calculates each crossing probability at the null boundary conditional on
the final number in the relevant reference group. It takes the maximum
over all possible counts, which bounds type I error at every prevalence
under the assumed sampling model. At each threshold the larger of the
two bounds covers the entire joint null. We do not add the two
probabilities because a joint success requires both criteria.

| Threshold | Sensitivity null | Specificity null | Joint error bound |
|----------:|-----------------:|-----------------:|------------------:|
|     0.985 |            5.49% |            5.98% |             5.98% |
|     0.986 |            5.12% |            5.62% |             5.62% |
|     0.987 |            4.81% |            5.29% |             5.29% |
|     0.988 |            4.52% |            4.97% |             4.97% |
|     0.989 |            4.21% |            4.59% |             4.59% |
|     0.990 |            3.86% |            4.25% |             4.25% |

The lowest threshold on this grid that satisfies the bound is 0.988. A
bound above 5% at a lower threshold is inconclusive about the actual
error rate. For the five-analysis schedule ending at 850, the lowest
common threshold meeting the bound was 0.987. At 15% prevalence its
power was below 90% even without futility. We therefore evaluate the
six-analysis schedule ending at 1,000.

## Confirm the operating characteristics

Use independent simulations at 20% prevalence for the alternative, four
partial nulls, and the double null. The partial nulls pair an endpoint
at its goal with either perfect performance or the planned alternative
on the other endpoint. All scenarios use the same stopping rules. The
two-sided 95% exact binomial intervals describe Monte Carlo uncertainty.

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

joint_trial <- function(sensitivity, specificity, prevalence, trials, seed) {
  fit <- multi_trial(
    sens_true = sensitivity, spec_true = specificity, prev_true = prevalence,
    endpoint = "both", sens_pg = 0.70, spec_pg = 0.90,
    succ_sens = threshold, succ_spec = threshold,
    prior_sens = c(0.1, 0.1), prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1), n_at_looks = looks,
    method = "exact", n_trials = trials, seed = seed, ncores = workers
  )
  assess(fit, min_pos = 35, min_neg = 100)
}

joint <- rbind(
  joint_trial(0.824, 0.963, 0.20, 20000L, seed = 72001L),
  joint_trial(0.70,  1.00,  0.20, 20000L, seed = 72002L),
  joint_trial(1.00,  0.90,  0.20, 20000L, seed = 72003L),
  joint_trial(0.70,  0.963, 0.20, 10000L, seed = 72004L),
  joint_trial(0.824, 0.90,  0.20, 10000L, seed = 72005L),
  joint_trial(0.70,  0.90,  0.20, 20000L, seed = 72006L)
)
```

### Power and enrolment

| Trials |  Power |     95% interval | Early success | Futility | Mean N |
|-------:|-------:|-----------------:|--------------:|---------:|-------:|
|  20000 | 97.07% | 96.83% to 97.30% |        95.20% |    1.95% |    426 |

Under the alternative, 19414 trials meet both criteria. Mean enrolment
has a Monte Carlo standard error of 1.4 participants. The mean number of
reference positives at stopping is 85.2.

### Type I error

| Sensitivity | Specificity | Trials | Type I error |   95% interval | Mean N |
|------------:|------------:|-------:|-------------:|---------------:|-------:|
|       0.700 |       1.000 |  20000 |        4.27% | 3.99% to 4.56% |  449.3 |
|       1.000 |       0.900 |  20000 |        4.21% | 3.94% to 4.50% |  451.2 |
|       0.700 |       0.963 |  10000 |        4.17% | 3.79% to 4.58% |  444.0 |
|       0.824 |       0.900 |  10000 |        3.27% | 2.93% to 3.64% |  432.6 |
|       0.700 |       0.900 |  20000 |        0.06% | 0.03% to 0.10% |  297.5 |

With perfect specificity and sensitivity at its goal, the simulated type
I error is 4.27%. With perfect sensitivity and specificity at its goal,
it is 4.21%. Looking only at the double null would give 0.06% and
understate the risk of a false joint claim.

## Power across prevalences

As prevalence increases, more observations inform sensitivity and fewer
inform specificity. We use 20,000 trials at 15% and 20% prevalence and
5,000 at each remaining point. We reuse the primary result at 20%. The
one-sided exact binomial lower limits use a tail probability of 0.05/14
to give simultaneous 95% coverage across all seven points in both
vignettes.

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

joint_grid <- power_grid(joint[1, ], function(...) {
  joint_trial(0.824, 0.963, ...)
}, first_seed = 74000L)
```

![Estimated joint power and simultaneous lower confidence limits at
seven prevalences. Every lower limit exceeds 90
percent.](julian_files/figure-html/prevalence-plot-1.png)

The points show estimated joint power. The lower ends of the bars give
the simultaneous lower limits. The smallest limit is 91.51% at 15%
prevalence, above the dashed 90% target. The power assessment is
specific to these prevalences and the stated alternative. Reassess power
if the anticipated performance, reference population, or prediction
method changes.

## Reproduce the calculations

The function `published_error()` in `data-raw/vignette-sims.R` computes
the two partial-null probabilities for the original rules. It uses the
beta-binomial predictive distribution, including the possibility of no
additional reference positives. The calculation discards less than
10^{-10} total probability per scenario.

The tables and figure use saved results from `adaptDiag` 0.1.1.9000. The
code shown here comes from the script that generated them. With this
version installed, run `Rscript data-raw/vignette-sims.R` from the
package source directory to regenerate both vignettes’ results. The file
`vignettes/vignette-sims.rda` contains the calibration results, scenario
summaries, seeds, generating code, R session information, and checksums
of the package R files. Change `workers` to use fewer cores.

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
