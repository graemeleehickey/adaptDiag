# Evaluating sensitivity and specificity for the GeneSearch assay

Julian et al. (2008) evaluated an intraoperative assay for sentinel
lymph node metastases in patients with early-stage breast cancer. Using
this setting, we illustrate an adaptive design motivated by Broglio et
al. (2014). The design assumptions below are illustrative. Our aim is to
assess the proposed decision rules, including whether a 0.985 posterior
threshold controls the probability of a false success.

## Design and decision rules

Compare the GeneSearch Breast Lymph Node assay with histology. Assume
that paired test results are available for everyone at each analysis.
Under the alternative, set sensitivity to 0.824, specificity to 0.963,
and prevalence to 0.20. Assign sensitivity, specificity, and prevalence
independent Beta(0.1, 0.1) priors. Each puts substantial mass near zero
and one, so sensitivity to prior choice deserves particular attention
when few participants are reference positive.

Start at 200 participants and analyse every additional 50 through 700.
Require at least 30 reference positives for a decision, including final
success. Use no minimum number of reference negatives in this example.
The trial succeeds when both posterior conditions hold at the same
eligible look.

P(\mathrm{Se} \> 0.70 \mid D) \ge 0.985 \quad \text{and} \quad
P(\mathrm{Sp} \> 0.90 \mid D) \ge 0.985.

If these conditions are unmet at an eligible interim look, stop for
binding futility when the predictive probability of meeting both
conditions at 700 is below 0.05. Otherwise continue. A trial without
success by the final look is unsuccessful.

The number of future reference positives determines how many future
observations inform each endpoint. With `method = "exact"`,
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
calculates the two probabilities of success conditional on each possible
reference count, multiplies them within that split, and averages over
the predictive distribution of the count. Multiplying the marginal
predictions would ignore their shared denominator structure.

## Simulate the alternative and null scenarios

We use the same analysis settings for all scenarios. Each simulation
generates all looks. The summary then applies the minimum counts and
binding futility rule. The 95% intervals quantify Monte Carlo
uncertainty across simulated trials.

``` r

library(adaptDiag)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
workers <- 4L

summarise_design <- function(fit, min_pos) {
  s <- summarise_trials(fit, min_pos = min_pos, min_neg = 0,
                        fut = 0.05, print_table = FALSE)
  n <- fit$args$n_trials
  wins <- round(n * s$power)
  ci <- binom.test(wins, n)$conf.int
  data.frame(
    seed = fit$args$seed, trials = n, successes = wins,
    lower = ci[1], upper = ci[2], s
  )
}
```

``` r

joint_trial <- function(sensitivity, specificity, prevalence, trials, seed) {
  fit <- multi_trial(
    sens_true = sensitivity, spec_true = specificity, prev_true = prevalence,
    endpoint = "both", sens_pg = 0.70, spec_pg = 0.90,
    prior_sens = c(0.1, 0.1), prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1), succ_sens = 0.985, succ_spec = 0.985,
    n_at_looks = seq(200, 700, 50), method = "exact",
    n_trials = trials, seed = seed, ncores = workers
  )
  data.frame(sensitivity, specificity, prevalence,
             summarise_design(fit, min_pos = 30))
}
```

``` r

alternative <- joint_trial(0.824, 0.963, 0.20, trials = 5000L, seed = 3456L)
nulls <- rbind(
  joint_trial(0.70, 0.90, 0.20, trials = 10000L, seed = 4567L),
  joint_trial(0.70, 1.00, 0.20, trials = 10000L, seed = 5678L),
  joint_trial(1.00, 0.90, 0.20, trials = 10000L, seed = 6789L)
)
```

### Power and enrolment

| Trials |  Power |     95% interval | Futility | Mean N | Mean positives |
|-------:|-------:|-----------------:|---------:|-------:|---------------:|
|   5000 | 91.42% | 90.61% to 92.18% |    7.12% |  323.7 |           64.8 |

The simulated power is 91.42% under the stated alternative. Mean
enrolment is 323.7 participants, with Monte Carlo standard error 1.96.
These results must be considered alongside type I error.

### Type I error for the joint claim

When success requires both endpoints, the null hypothesis is that
sensitivity is at most 0.70 **or** specificity is at most 0.90 (Stark
and Zapf, 2020). Setting both endpoints to their goals examines only one
point of this null. We also set one endpoint at its goal while the other
has perfect true performance. These boundary scenarios make it easier to
meet the other criterion.

| Sensitivity | Specificity | Successes | Type I error |   95% interval | Mean N |
|------------:|------------:|----------:|-------------:|---------------:|-------:|
|        0.70 |        0.90 |        22 |        0.22% | 0.14% to 0.33% |  223.9 |
|        0.70 |        1.00 |       592 |        5.92% | 5.47% to 6.40% |  307.1 |
|        1.00 |        0.90 |       645 |        6.45% | 5.98% to 6.95% |  305.7 |

Each row uses 10,000 trials. When both endpoints are at their goals,
only 0.22% of trials succeed. When only one endpoint is at its goal, the
estimates are 5.92% and 6.45%. **Both partial-null intervals lie above
5%.** The proposed thresholds do not provide the intended control. These
examples do not identify the worst case over every prevalence and
endpoint combination.

The [threshold calibration
vignette](https://graemeleehickey.github.io/adaptDiag/articles/type1-error.md)
demonstrates screening and independent confirmation for a single
endpoint. For the joint design, assess each candidate across both
partial nulls and plausible prevalences. Reassess power with the
selected thresholds.

## Sensitivity to prevalence

Use common random numbers across the following grid to compare power at
different prevalences. This exploration retains the original thresholds,
so it describes the uncalibrated design.

``` r

prevalence <- seq(0.15, 0.30, by = 0.025)
grid <- do.call(rbind, lapply(prevalence, function(p) {
  joint_trial(0.824, 0.963, p, trials = 2000L, seed = 7890L)
}))
```

![Power increases over the prevalence grid from 15 to 30 percent.
Vertical lines show pointwise 95 percent Monte Carlo
intervals.](julian_files/figure-html/prevalence-plot-1.png)

The vertical lines are pointwise 95% binomial intervals. Each point uses
2,000 trials with a different seed from the primary power calculation.
Higher prevalence gives more reference positives for estimating
sensitivity and fewer reference negatives for estimating specificity.
Power increases over this particular range. That pattern need not hold
for other assumptions or higher prevalences.

## Reproduce the simulations

The tables and figure use saved results from `adaptDiag` 0.1.1.9000. The
simulation chunks above come from the same script that generated the
results. With this package version installed, run
`Rscript data-raw/vignette-sims.R` from the package source directory to
rebuild the results for both vignettes. The file
`vignettes/vignette-sims.rda` contains the scenario summaries, seeds,
generating code, R session information, and checksums of the package R
files. Change `workers` to use fewer cores.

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
