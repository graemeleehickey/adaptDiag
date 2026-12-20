# Evaluating sensitivity and specificity for the GeneSearch assay

Julian et al. (2008) evaluated the GeneSearch Breast Lymph Node assay
for intraoperative detection of sentinel lymph node metastases in
patients with early-stage breast cancer. Histology was the reference
standard. We first consider the design described by Broglio et
al. (2014, Section 6) and then assess the effect of increasing the
minimum number of histology positives from 35 to 60.

The objective is to demonstrate that sensitivity exceeds 0.70 and
specificity exceeds 0.90. We require at least 90% power to meet both
criteria at a true sensitivity of 0.824 and specificity of 0.963, with a
one-sided type I error rate of at most 5%. The [revised
design](#revised-design) meets these targets at the anticipated
prevalence of 20%. We also assess power and type I error at prevalences
from 15% to 30%.

## The design reported by Broglio et al.

The first analysis was planned after 200 participants, with subsequent
analyses every 50 participants up to a maximum of 700. Success required
both posterior probabilities of exceeding the respective performance
goals to be at least 0.985 at the same analysis. The R code in the
Appendix requires at least 35 histology-positive participants for a
decision, with no minimum number of histology negatives. It specifies
independent Beta(0.1, 0.1) priors for sensitivity, specificity, and
prevalence. At an eligible interim analysis, the trial stops for
futility if the predictive probability of joint success at 700
participants is at most 5%.

Broglio et al. (2014, Section 6) report an overall type I error rate
below 5%. They do not give the prevalence or the combinations of
sensitivity and specificity used for that assessment. We consider two
partial nulls. Under the sensitivity null, sensitivity is 0.70 and
specificity is 1. Under the specificity null, sensitivity is 1 and
specificity is 0.90. In either case, declaring joint success at any
analysis is a type I error.

### Comparison with the Appendix R code

We ran `sim.trial()` from the Appendix using VGAM and compared it with
`adaptDiag` on 20,000 simulated trials per scenario. Each pair used the
same participants and test results. The two Monte Carlo (MC)
implementations used separate sets of 10,000 predictive draws at each
eligible interim analysis. We also ran `adaptDiag` with exact prediction
on the same trials. Here, “exact” refers to the predictive probability
of success at 700 participants. We still estimate the type I error rate
by simulation.

| Prevalence | Null | Appendix (95% CI) | adaptDiag MC | adaptDiag exact | Numerical |
|---:|:---|---:|---:|---:|---:|
| 10% | Sensitivity | 4.505% (4.22–4.80%) | 4.510% | 4.505% | 4.509% |
| 10% | Specificity | 4.155% (3.88–4.44%) | 4.155% | 4.155% | 4.190% |
| 20% | Sensitivity | 5.970% (5.65–6.31%) | 5.980% | 5.980% | 5.788% |
| 20% | Specificity | 5.795% (5.48–6.13%) | 5.795% | 5.805% | 5.926% |

**Under both partial nulls, the one-sided type I error rate was below 5%
at 10% prevalence and above 5% at 20% prevalence.** The pointwise 95%
exact binomial confidence intervals for the Appendix estimates exclude
5% in all four scenarios. The last column gives a separate numerical
calculation that averages over the possible trial outcomes and the Monte
Carlo sampling used to assess futility. All four values lie within the
corresponding intervals.

The largest absolute difference between the Appendix and `adaptDiag` MC
was 0.010 percentage points. The two implementations disagreed on joint
success in 9 of 80,000 pairs. In each case, one stopped for futility and
the other continued to a later success.

The Appendix stops for futility at 500 or fewer successful predictions
in 10,000 draws. Section 6 and `adaptDiag` use a strict inequality,
corresponding to 499 or fewer. Applying the inclusive rule to the same
`adaptDiag` predictions changed the stopping sample size in 68 trials
without changing any success decisions.

### Why does the type I error depend on prevalence?

The analyses are scheduled by total enrolment. At each analysis,
however, the denominators for sensitivity and specificity are the
numbers of histology positives and negatives, respectively. These counts
determine how many classification errors each endpoint can tolerate and
still meet its posterior probability criterion. The unconditional type I
error rate averages over the possible sequences of reference counts,
whose probabilities depend on prevalence.

The effect is particularly marked at the first analysis. At prevalence
p, the number of histology positives among the first 200 participants
follows a \mathrm{Binomial}(200, p) distribution. The probability of
having at least 35 positives is therefore **0.08% at 10% prevalence**
and **83.44% at 20% prevalence**.

The minimum of 35 positives applies under **both** partial nulls. Even
with perfect sensitivity, a trial cannot declare success on the strength
of the specificity results before this minimum is met. At 20%
prevalence, more trials are eligible for early stopping. Each additional
eligible analysis provides an opportunity to meet both success criteria
by chance. An early success counts even if the criteria would no longer
be met at 700 participants.

![Cumulative probability of joint success by enrolment under each
partial null. At 20% prevalence errors accrue earlier and exceed 5% by
the final analysis. Both curves at 10% end below
5%.](julian_files/figure-html/cumulative-error-1.png)

The curves show the proportion of all Appendix trials in each scenario
that had declared joint success by each analysis. The dashed line marks
5%. Under the sensitivity null, for example, the cumulative type I error
rate at 300 participants was 0.42% at 10% prevalence and 3.35% at 20%
prevalence.

The type I error rate need not increase with prevalence in general.
Higher prevalence also reduces the number of participants contributing
to specificity, and earlier eligibility allows earlier stopping for
futility. The results at 20% prevalence are sufficient to show that the
published rules do not control the one-sided type I error rate at 5%
over the full joint null hypothesis.

## A minimum of 60 histology positives

We change one feature of the Appendix design. A decision now requires at
least **60 histology-positive participants**. There is no minimum number
of histology negatives. We assume independent observations, constant
prevalence and test performance, and complete paired test results at
each analysis.

1.  Analyse the accumulating data after 200 participants and every 50
    thereafter, up to 700. If there are fewer than 60 histology
    positives, continue to the next analysis or declare failure at 700.
2.  At an eligible analysis, declare success if both posterior
    probabilities of exceeding the performance goals are at least 0.985.
3.  If the success criteria are unmet at an eligible interim analysis,
    stop for futility if at most 500 of 10,000 predictions meet both
    criteria at 700. Otherwise, continue recruitment. At 700, declare
    failure if either criterion is unmet.

The independent Beta(0.1, 0.1) priors are unchanged. At 20% prevalence,
the probability of reaching the minimum by the first analysis drops from
83.44% to 0.05%. By 300 participants, 52.30% of recruitment sequences
contain at least 60 histology positives.

## Operating characteristics at 20% prevalence

The joint null hypothesis holds if sensitivity is at most 0.70 or
specificity is at most 0.90 (Stark and Zapf, 2020). We calculate the
probability of joint success under the alternative and at both partial
nulls. We average over the possible trial outcomes and the 10,000
predictive draws at each interim analysis. These numerical results do
not have Monte Carlo sampling error.

| Scenario         | Success | Early success | Futility | Mean N |
|:-----------------|--------:|--------------:|---------:|-------:|
| Alternative      | 92.353% |        91.06% |    6.00% |  391.8 |
| Sensitivity null |  4.537% |         4.37% |   94.29% |  381.5 |
| Specificity null |  4.710% |         4.53% |   94.19% |  380.7 |

At 20% prevalence, **joint power is 92.35%**. The one-sided type I error
rates are 4.54% with sensitivity of 0.70 and perfect specificity, and
4.71% with perfect sensitivity and specificity of 0.90. Mean enrolment
under the alternative is 391.8 participants.

### What if futility is non-binding?

Ignoring every futility recommendation gives an upper bound on the
probability of success. For any fixed sequence of histology results,
changing an incorrect classification to a correct one cannot prevent a
joint crossing of the posterior boundaries when futility is ignored. The
largest crossing probability under either component of the null
therefore occurs with that endpoint at its goal and the other endpoint
perfect.

At 20% prevalence, the two crossing probabilities are 4.68% and 4.85%.
Their maximum bounds the one-sided type I error rate over the full joint
null hypothesis **at this prevalence**.

## Power and type I error across prevalences

We evaluate the same rules from 15% to 30% prevalence in increments of
0.1 percentage points. The table shows selected values. The two null
columns give one-sided type I error rates. Mean enrolment is under the
alternative.

| Prevalence | Joint power | Sensitivity null | Specificity null | Mean N |
|-----------:|------------:|-----------------:|-----------------:|-------:|
|      15.0% |      84.19% |           3.840% |           3.823% |  481.5 |
|      17.5% |      89.06% |           4.241% |           4.318% |  431.6 |
|      20.0% |      92.35% |           4.537% |           4.710% |  391.8 |
|      22.5% |      94.69% |           4.787% |           5.038% |  359.6 |
|      25.0% |      96.30% |           4.999% |           5.346% |  333.0 |
|      27.5% |      97.38% |           5.176% |           5.636% |  311.2 |
|      30.0% |      98.11% |           5.333% |           5.886% |  293.1 |

**The design does not meet the targets throughout the range.** With
binding futility, joint power reaches 90% and both partial-null error
rates remain at or below 5% at the grid points from 18.2% through 22.1%.
We compare unrounded probabilities with the targets. For example, at
22.2% prevalence the specificity-null error rate is 5.0007%.

![Power increases from 84% to 98% across prevalences of 15% to 30%. The
specificity-null error crosses 5% first, followed by the
sensitivity-null error.](julian_files/figure-html/prevalence-plot-1.png)

The dashed lines mark the targets. At 15% prevalence, only 105 histology
positives are expected by 700 participants. Even without futility
stopping, joint power is only 85.17%. At higher prevalence, more trials
are eligible for early success. The specificity-null error first exceeds
5% at 22.2% on the grid, followed by the sensitivity-null error at
25.1%. Both exceed 5% at 30% prevalence.

## Checking the design with `adaptDiag`

With `method = "exact"`,
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
conditions on the number of additional histology positives, multiplies
the two conditional probabilities of meeting the posterior criteria, and
averages over the predictive distribution of this count. We stop for
futility when the resulting probability is strictly below 0.05. This
avoids the variability of 10,000 predictive draws. Across the grid, the
largest absolute difference from the Appendix calculation is 0.013
percentage points for power and 0.002 percentage points for type I
error. Both approaches identify the same grid points meeting the
targets.

We also simulate the design at 20% prevalence, including less favourable
values of the other endpoint and the scenario in which both parameters
are at their performance goals.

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

joint_trial <- function(sensitivity, specificity, prevalence, trials, seed) {
  fit <- multi_trial(
    sens_true = sensitivity,
    spec_true = specificity,
    prev_true = prevalence,
    endpoint = "both",
    sens_pg = 0.70,
    spec_pg = 0.90,
    succ_sens = 0.985,
    succ_spec = 0.985,
    prior_sens = c(0.1, 0.1),
    prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1),
    n_at_looks = seq(200, 700, 50),
    method = "exact",
    n_trials = trials,
    seed = seed,
    ncores = workers
  )
  assess(fit, min_pos = 60, min_neg = 0)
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

| Sensitivity | Specificity | Trials | Success |     95% interval | Mean N |
|------------:|------------:|-------:|--------:|-----------------:|-------:|
|       0.824 |       0.963 |  20000 |  92.30% | 91.92% to 92.66% |  391.6 |
|       0.700 |       1.000 |  20000 |   4.49% |   4.20% to 4.78% |  381.3 |
|       1.000 |       0.900 |  20000 |   4.83% |   4.54% to 5.14% |  380.6 |
|       0.700 |       0.963 |  10000 |   4.38% |   3.99% to 4.80% |  383.0 |
|       0.824 |       0.900 |  10000 |   4.06% |   3.68% to 4.47% |  375.7 |
|       0.700 |       0.900 |  20000 |   0.14% |   0.10% to 0.21% |  332.7 |

The pointwise 95% exact binomial intervals quantify simulation
uncertainty. The numerical results with exact prediction for the
alternative and the two partial nulls fall within the corresponding
intervals in the first three rows. When both parameters are at their
performance goals, the estimated probability of joint success is only
0.145%. Assessing that scenario alone would understate the type I error
rate under the partial nulls.

## Reproducing the calculations

The paired comparison with 35 histology positives used `adaptDiag`
0.1.1.9000 and VGAM 0.8-3. The trial outcomes, settings, seeds, and R
session information are in `vignettes/broglio-pairs.rds`. To repeat it,
save the Appendix code through `sim.trial()` as `Appendix.R` and run
`Rscript data-raw/broglio-pairs.R Appendix.R` from the repository root.
The script also identifies a transcription in the package history and
supports the newer VGAM function name `rbetabinom.ab()`.

For the revised design, `joint_probabilities()` in
`data-raw/vignette-sims.R` tracks the probabilities of reaching each
analysis with each possible pair of false-negative and false-positive
counts, conditional on the number of histology positives. Given m
positives among n participants, the conditional probability that
participant n is positive is m/n. This allows the same calculation to be
used at every prevalence. At each analysis we average the probabilities
of stopping over the binomial distribution of m and carry the continuing
trials forward. The excluded tails account for less than 10^{-11}
probability per scenario.

For an eligible interim analysis without success, let q be the
probability that a predictive draw meets both criteria at 700
participants. Under the Appendix rule we calculate the probability of
stopping for futility as P(X \leq 500) for X \sim
\mathrm{Binomial}(10000, q). The Appendix replaces zero additional
histology positives with one when predicting sensitivity, leaving the
number of negatives unchanged. We retain this convention for the
Appendix results. The numerical check for the original design in
`published_error()` and the `adaptDiag` calculations allow zero
additional positives.

To regenerate the results, install `adaptDiag` 0.1.1.9000, Rcpp, and a
C++ compiler. Run `Rscript data-raw/vignette-sims.R` from the repository
root. The script also checks simulated power at seven prevalences
against the numerical results for exact prediction. The vignettes read
the saved code, results, and session details from
`vignettes/vignette-sims.rda`.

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
