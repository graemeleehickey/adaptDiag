# Evaluating sensitivity and specificity for the GeneSearch assay

Julian et al. (2008) evaluated the GeneSearch Breast Lymph Node assay
for intraoperative detection of sentinel lymph node metastases in
patients with early-stage breast cancer. Histology was the reference
standard. We first consider the design described by Broglio et
al. (2014, Section 6) and then assess the effect of increasing the
minimum number of histology positives from 35 to 60.

The objective is to demonstrate that sensitivity exceeds 0.70 **and**
specificity exceeds 0.90. We require at least 90% power to meet both
criteria at a true sensitivity of 0.824 and specificity of 0.963, with a
one-sided type I error rate of at most 5%.

By default, the vignette uses the results saved in `julian-results.rda`.
To update them, set `refresh: true` under `params` in the YAML header
and knit the vignette. This reruns the numerical calculations and the
simulations for the revised design. The comparison with Broglio et
al. (2014) uses the paired trial outcomes in `broglio-pairs.rds`.

## The design reported by Broglio et al.

Broglio et al. (2014) planned the first analysis after 200 participants
and subsequent analyses every 50 participants up to a maximum of 700.
Success required both posterior probabilities of exceeding the
respective performance goals to be at least 0.985 at the same analysis.
Their [R code in the
Appendix](https://doi.org/10.1080/10543406.2014.888569) specifies
independent Beta(0.1, 0.1) priors for sensitivity, specificity, and
prevalence. A decision requires at least 35 histology positives, with no
minimum number of histology negatives.

In Section 6, Broglio et al. (2014) report an overall type I error rate
below 5%. They do not give the prevalence or the combinations of
sensitivity and specificity used for that assessment. We consider two
partial nulls. Under the sensitivity null, sensitivity is 0.70 and
specificity is 1. Under the specificity null, sensitivity is 1 and
specificity is 0.90. In either case, declaring joint success at any
analysis is a type I error.

### Comparison with the R code of Broglio et al. (2014)

We ran their R code for 20,000 trials under each partial null at 10% and
20% prevalence. We analysed the same simulated participants and test
results with `adaptDiag`. The package includes the paired outcomes,
design settings (`broglio$design`), and random seeds for each batch of
250 trials (`broglio$blocks`). To generate the pairs again, readers will
need the authors’ code from the paper.

``` r

library(adaptDiag)

# Read the file beside the vignette or from an installed copy of adaptDiag.
pairs_file <- "broglio-pairs.rds"
if (!file.exists(pairs_file)) {
  pairs_file <- system.file("doc", pairs_file, package = "adaptDiag", mustWork = TRUE)
}
broglio <- readRDS(pairs_file)
scenarios <- broglio$scenarios
trials <- broglio$trials
```

We made one minor change to run their code with VGAM 1.1-15. We used
`rbetabinom.ab()` in place of `rbetabin.ab()`. We compared their results
with those from `adaptDiag` version 0.2.0.

### Prediction within a trial

At an eligible interim analysis without success, what is the probability
of meeting both criteria at 700 participants, given the data so far? We
use this predictive probability to decide whether to stop for futility.

- With Monte Carlo (MC) prediction, we simulate 10,000 possible
  completions of the trial and calculate the proportion that meet both
  criteria. The two implementations (Broglio et al.’s code and
  [`analyse_interim()`](https://graemeleehickey.github.io/adaptDiag/reference/analyse_interim.md)
  in `adaptDiag` with `method = "mc"`) use independent predictive draws.
- With exact prediction (`method = "exact"`), `adaptDiag` sums the
  beta-binomial probabilities of the possible future outcomes that meet
  both criteria. There are no random draws in this calculation.

### Evaluation of type I error across trials

Under each partial null, how often would a trial declare joint success
at any of the 11 analyses? We can answer this question in two ways.

- By simulation, we count how many of the 20,000 trials in each scenario
  declare joint success. Even with exact prediction within each trial,
  this estimate has Monte Carlo uncertainty because we simulated the
  participants and their test results.
- By numerical evaluation, we calculate the probability of first
  declaring success at each analysis and add these probabilities.
  [`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
  calls
  [`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
  to do this without simulating trials.

In
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md),
`method` specifies how the trial assesses futility and `evaluation`
specifies how we calculate its operating characteristics. We use exact
prediction and numerical evaluation below. As in Section 6 of Broglio et
al. (2014), the trial stops for futility when the predictive probability
is below 5%.

``` r

published_null <- function(sensitivity, specificity, null, ...) {
  results <- oc_grid(
    sens_true = sensitivity, spec_true = specificity, prev_true = c(0.10, 0.20),
    endpoint = "both", sens_pg = 0.70, spec_pg = 0.90,
    succ_sens = 0.985, succ_spec = 0.985,
    n_at_looks = seq(200, 700, 50), min_pos = 35, min_neg = 0,
    evaluation = "numerical", ...
  )
  data.frame(
    prevalence = results$prev_true, null = null,
    method = results$method, fut = results$fut, n_mc = results$n_mc,
    type1_error = results$power, bound = results$truncation_bound
  )
}
```

``` r

published_exact <- rbind(
  published_null(0.70, 1.00, "Sensitivity", method = "exact", fut = 0.05),
  published_null(1.00, 0.90, "Specificity", method = "exact", fut = 0.05)
)
```

### Type I error under the two partial nulls

The first three estimates in each row use the same 20,000 simulated
trials. The 95% exact binomial confidence intervals refer to the
simulations using Broglio et al.’s code.

The last two columns both use exact prediction and the same 5% futility
threshold. For “adaptDiag exact”, we used
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
and
[`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
to estimate type I error by simulation. For “adaptDiag numerical”, we
used
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
to calculate it without simulation.

Calculate the estimates and compare decisions for the same trial

``` r

# A decision of 3 denotes joint success at any analysis.
estimates <- data.frame()
for (i in seq_len(nrow(scenarios))) {
  settings <- scenarios[i, ]
  results <- trials[trials$scenario == settings$scenario, ]

  broglio_success <- results$vgam == 3
  mc_success <- results$mc == 3
  exact_success <- results$exact == 3
  ci <- binom.test(sum(broglio_success), nrow(results))$conf.int

  row <- data.frame(
    prevalence = settings$prevalence,
    null = ifelse(settings$sensitivity == 0.70, "Sensitivity", "Specificity"),
    broglio = mean(broglio_success), lower = ci[1], upper = ci[2],
    mc = mean(mc_success), exact = mean(exact_success),
    successes = sum(exact_success), trials = nrow(results)
  )
  estimates <- rbind(estimates, row)
}

estimates <- merge(estimates, published_exact, by = c("prevalence", "null"))
sens20 <- subset(estimates, prevalence == 0.20 & null == "Sensitivity")
mcse <- with(sens20, sqrt(exact * (1 - exact) / trials))
```

``` r

# Compare joint success using the two sets of Monte Carlo predictions.
discordant <- (trials$vgam == 3) != (trials$mc == 3)
```

| Prevalence | Null | Broglio MC (95% CI) | adaptDiag MC | adaptDiag exact | adaptDiag numerical |
|---:|:---|---:|---:|---:|---:|
| 10% | Sensitivity | 4.505% (4.22–4.80%) | 4.510% | 4.505% | 4.507% |
| 10% | Specificity | 4.155% (3.88–4.44%) | 4.155% | 4.155% | 4.191% |
| 20% | Sensitivity | 5.970% (5.65–6.31%) | 5.980% | 5.980% | 5.788% |
| 20% | Specificity | 5.795% (5.48–6.13%) | 5.795% | 5.805% | 5.927% |

Under the sensitivity null at 20% prevalence, 1,196 of the 20,000
simulated trials declared success with exact prediction. This gives an
estimated type I error rate of 5.980% (Monte Carlo standard error 0.17
percentage points). The numerical calculation for the same stopping rule
gives 5.788%.

Under both partial nulls, the 95% confidence intervals for the Broglio
estimates lie entirely below 5% at 10% prevalence and entirely above 5%
at 20% prevalence.

The largest absolute difference between the Broglio and `adaptDiag` MC
estimates was 0.010 percentage points. The two implementations disagreed
on joint success in only 9 of 80,000 pairs. In each case, one stopped
for futility and the other continued to a later success.

### How does Broglio et al.’s MC rule handle ties?

Section 6 of Broglio et al. (2014) describes stopping for futility below
5%. Their R code includes equality. With 10,000 predictive draws, the
two conventions differ only when exactly 500 draws predict success. The
paper does not specify how ties were handled in the simulations
underlying the reported error rate.

``` r

# Compare < 0.05 with <= 0.05 on the same adaptDiag MC predictions.
changed_n <- trials$n_mc != trials$n_inclusive
changed_success <- (trials$mc == 3) != (trials$inclusive == 3)
```

Including equality stopped 68 trials earlier. All 80,000 trials retained
the same success or failure decision.

We can also evaluate both MC rules numerically. If the predictive
probability of joint success is q, the number of successful draws
follows a \mathrm{Binomial}(10000, q) distribution. With `method = "mc"`
and `evaluation = "numerical"`,
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
averages over this distribution without generating predictive draws.
Since `adaptDiag` stops strictly below `fut`, we specify the first count
that allows recruitment to continue. This is 500 for the rule in the
text and 501 for the rule in the code.

Calculate the effect of including equality in the MC futility rule

``` r

cutoffs <- c(500, 501) / 10000
published_mc <- rbind(
  published_null(0.70, 1.00, "Sensitivity", method = "mc",
                 fut = cutoffs, n_mc = 10000L),
  published_null(1.00, 0.90, "Specificity", method = "mc",
                 fut = cutoffs, n_mc = 10000L)
)
```

``` r

strict <- subset(published_mc, fut == 500 / 10000)
inclusive <- subset(published_mc, fut == 501 / 10000)
reduction <- 100 * (strict$type1_error - inclusive$type1_error)
```

The largest reduction in type I error from including equality was
0.00047 percentage points. Both calculations use the usual `adaptDiag`
treatment of zero additional histology positives to isolate the effect
of ties.

Broglio et al. explain in their code that drawing zero additional
histology positives caused an error. They substitute one positive before
simulating the number of true positives. Although the comments indicate
that they intended to restore the zero, the code checks for zeros after
replacing them. In `adaptDiag`, zero additional histology positives
imply zero additional true positives, so the sensitivity posterior stays
unchanged.

### Why does the type I error depend on prevalence?

Analyses take place at fixed numbers of participants. Prevalence
determines how many of those participants are likely to contribute to
sensitivity and how many to specificity. It also affects when the trial
can first declare success or stop for futility.

The effect is particularly marked at the first analysis. At prevalence
p, the number of histology positives among the first 200 participants
follows a \mathrm{Binomial}(200, p) distribution.

``` r

eligible_35 <- pbinom(34, 200, c(0.10, 0.20), lower.tail = FALSE)
```

The probability of having at least 35 positives is **0.08% at 10%
prevalence** and **83.44% at 20% prevalence**.

The minimum of 35 positives applies under **both** partial nulls. Even
with perfect sensitivity, a trial cannot declare success on the strength
of the specificity results before this minimum is met. At 20%
prevalence, more trials are eligible for early stopping. Each additional
eligible analysis provides an opportunity to meet both success criteria
by chance. An early success counts even if the criteria would no longer
be met at 700 participants.

``` r

planned <- broglio$design$looks
cumulative <- matrix(
  nrow = length(planned), ncol = nrow(scenarios),
  dimnames = list(planned, scenarios$scenario)
)

for (id in scenarios$scenario) {
  results <- trials[trials$scenario == id, ]
  success <- results$vgam == 3
  for (n in planned) {
    # Include all trials in the denominator, even those still recruiting.
    cumulative[as.character(n), id] <- mean(success & results$n_vgam <= n)
  }
}
```

![Cumulative probability of joint success by enrolment under each
partial null. At 20% prevalence errors accrue earlier and exceed 5% by
the final analysis. Both curves at 10% end below
5%.](julian_files/figure-html/cumulative-plot-1.png)

The curves show the proportion of all trials simulated with Broglio et
al.’s code in each scenario that had declared joint success by each
analysis. The dashed line marks 5%. Under the sensitivity null, for
example, the cumulative type I error rate at 300 participants was 0.42%
at 10% prevalence and 3.35% at 20% prevalence.

The type I error rate need not increase with prevalence in general.
Higher prevalence also reduces the number of participants contributing
to specificity, and earlier eligibility allows earlier stopping for
futility. The results at 20% prevalence are sufficient to show that the
published rules do not control the one-sided type I error rate at 5%
over the full joint null hypothesis.

## A minimum of 60 histology positives

At the anticipated prevalence of 20%, we expect 40 histology positives
among the first 200 participants and 60 by 300 participants. We
therefore use 60 as an illustrative minimum to explore the effect of
delaying eligibility for stopping. We have not optimised this minimum.

We retain the 11 planned analyses, performance goals, posterior
thresholds, and independent Beta(0.1, 0.1) priors. There is no minimum
number of histology negatives. We assume independent observations,
constant prevalence and test performance, and complete paired test
results at each analysis.

1.  Analyse the accumulating data after 200 participants and every 50
    thereafter, up to 700. If there are fewer than 60 histology
    positives, continue to the next analysis or declare failure at 700.
2.  At an eligible analysis, declare success if both posterior
    probabilities of exceeding the performance goals are at least 0.985.
3.  Otherwise, stop for futility at an interim analysis if the
    predictive probability of joint success at 700 is below 0.05. At
    700, declare failure if either criterion is unmet.

We first simulate trials using
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
with exact prediction. We then [evaluate the design
numerically](#numerical-check) with exact prediction, with Broglio et
al.’s MC rule, and without futility stopping.

``` r

eligible_60 <- pbinom(59, c(200, 300), 0.20, lower.tail = FALSE)
```

At 20% prevalence, the probability of reaching the minimum by the first
analysis drops from 83.44% to 0.05%. By 300 participants, 52.30% of
recruitment sequences contain at least 60 histology positives.

## Operating characteristics at 20% prevalence

The joint null hypothesis holds if sensitivity is at most 0.70 or
specificity is at most 0.90 (Stark and Zapf, 2020). We use 20,000 trials
for the alternative, each partial null with perfect performance on the
other endpoint, and the case where both endpoints equal their goals. The
two supplementary scenarios pair one endpoint at its goal with the other
at its anticipated value. We use 10,000 trials for each of these. At a
type I error rate of 5%, the Monte Carlo standard error is about 0.15
percentage points with 20,000 trials and 0.22 with 10,000.

We apply the stopping rules with and without futility to the same
simulated trials. The table shows the results with binding futility,
i.e., recruitment stops whenever the futility criterion is met.

Summarise each scenario and calculate a 95% confidence interval for
joint success

``` r

assess <- function(fit) {
  out <- summarise_trials(
    fit, min_pos = 60, min_neg = 0, fut = 0.05,
    details = TRUE, print_table = FALSE
  )
  no_fut <- summarise_trials(
    fit, min_pos = 60, min_neg = 0, fut = 0, print_table = FALSE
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
    min_pos = out$rules$min_pos,
    min_neg = out$rules$min_neg,
    seed = settings$seed,
    trials = settings$n_trials,
    successes = wins,
    lower = ci[1],
    upper = ci[2],
    early = mean(out$trials$decision == "early win"),
    out$summary,
    no_futility = no_fut$power,
    no_futility_mcse = no_fut$power_mcse
  )
}
```

``` r

workers <- 4L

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
    n_trials = trials,
    seed = seed,
    ncores = workers
  )
  assess(fit)
}
```

``` r

joint <- rbind(
  joint_trial(0.824, 0.963, 0.20, 20000L, seed = 72001L),
  joint_trial(0.70,  1.00,  0.20, 20000L, seed = 72002L),
  joint_trial(1.00,  0.90,  0.20, 20000L, seed = 72003L),
  joint_trial(0.70,  0.963, 0.20, 10000L, seed = 72004L),
  joint_trial(0.824, 0.90,  0.20, 10000L, seed = 72005L),
  joint_trial(0.70,  0.90,  0.20, 20000L, seed = 72006L)
)
```

| Sensitivity | Specificity | Trials | Success (95% CI) | Early success | Futility | Mean N |
|---:|---:|---:|---:|---:|---:|---:|
| 0.824 | 0.963 | 20,000 | 92.295% (91.92–92.66%) | 91.01% | 6.09% | 391.6 |
| 0.700 | 1.000 | 20,000 | 4.485% (4.20–4.78%) | 4.33% | 94.24% | 381.3 |
| 1.000 | 0.900 | 20,000 | 4.835% (4.54–5.14%) | 4.71% | 94.19% | 380.6 |
| 0.700 | 0.963 | 10,000 | 4.380% (3.99–4.80%) | 4.24% | 94.34% | 383.0 |
| 0.824 | 0.900 | 10,000 | 4.060% (3.68–4.47%) | 3.85% | 95.01% | 375.7 |
| 0.700 | 0.900 | 20,000 | 0.145% (0.10–0.21%) | 0.14% | 99.80% | 332.7 |

With binding futility, estimated joint power is 92.295% and mean
enrolment is 391.6 participants. The estimated one-sided type I error
rates are 4.485% under the sensitivity null and 4.835% under the
specificity null. When both endpoints are at their goals, the estimated
probability of joint success is only 0.145%. Assessing this last
scenario alone would substantially understate the type I error under the
partial nulls.

## Power and type I error across prevalences

We use 20,000 trials per partial null at each of seven prevalences. For
power, we use 20,000 trials at the lowest and anticipated prevalences
(15% and 20%) and 5,000 at the other five. This gives more precise
estimates at 15% and 20% while limiting the simulation time. We reuse
the results at 20%.

``` r

prevalences <- seq(0.15, 0.30, by = 0.025)

simulate_grid <- function(at20, trials, first_seed) {
  results <- data.frame()
  for (i in seq_along(prevalences)) {
    if (prevalences[i] == 0.20) {
      result <- at20
    } else {
      result <- joint_trial(
        sensitivity = at20$sensitivity, specificity = at20$specificity,
        prevalence = prevalences[i], trials = trials[i], seed = first_seed + i
      )
    }
    results <- rbind(results, result)
  }
  results
}

power_trials <- ifelse(prevalences %in% c(0.15, 0.20), 20000L, 5000L)
null_trials <- rep(20000L, length(prevalences))
joint_grid <- simulate_grid(joint[1, ], power_trials, first_seed = 74000L)
sens_grid  <- simulate_grid(joint[2, ], null_trials,  first_seed = 75000L)
spec_grid  <- simulate_grid(joint[3, ], null_trials,  first_seed = 76000L)
```

``` r

# Pointwise one-sided 95% exact binomial lower limits for power
joint_grid$power_lower <- with(
  joint_grid, qbeta(0.05, successes, trials - successes + 1)
)
```

| Prevalence | Joint power | 95% lower limit | Sensitivity null | Specificity null | Mean N |
|---:|---:|---:|---:|---:|---:|
| 15.0% | 84.550% | 84.12% | 3.885% | 3.830% | 480.9 |
| 17.5% | 88.840% | 88.08% | 4.335% | 4.355% | 431.7 |
| 20.0% | 92.295% | 91.98% | 4.485% | 4.835% | 391.6 |
| 22.5% | 95.120% | 94.59% | 4.640% | 5.045% | 358.4 |
| 25.0% | 96.460% | 96.00% | 5.080% | 5.385% | 334.8 |
| 27.5% | 97.360% | 96.96% | 4.900% | 5.840% | 310.0 |
| 30.0% | 98.020% | 97.66% | 5.480% | 6.010% | 294.2 |

The two null columns give the estimated one-sided type I error rates.
Mean enrolment is under the alternative.

At 25% prevalence, the estimated error rate under the sensitivity null
is just above 5%, whereas at 27.5% it is just below 5%. Both confidence
intervals include 5%. We therefore use a numerical calculation to locate
the crossings more precisely.

## Numerical check of the stopping rules

We evaluate 151 prevalences from 15% to 30% in steps of 0.1 percentage
points. All three rules in this section are evaluated numerically. We
use
[`compare_rules()`](https://graemeleehickey.github.io/adaptDiag/reference/compare_rules.md)
to calculate how much power, type I error, and mean enrolment change
when we stop for futility using exact prediction (`fut = 0.05`) compared
with continuing recruitment (`fut = 0`). Both rules allow early success.

We also evaluate Broglio et al.’s MC rule with the revised minimum of 60
positives. Here we include both features of their code. We stop for
futility with at most 500 successful draws and substitute one additional
histology positive for zero in the sensitivity calculation. Rows 1 and 2
of `sens` give the probabilities of meeting the sensitivity criterion
with zero and one additional positive, respectively. Replacing row 1
with row 2 leaves the specificity calculation unchanged.

``` r

broglio_prediction <- function(weight, sens, spec) {
  sens[1, ] <- sens[2, ]
  crossprod(weight * sens, spec)
}

evaluate_rules <- function(sensitivity, specificity, scenario) {
  prevalence <- (150:300) / 1000
  rules <- compare_rules(
    sens_true = sensitivity, spec_true = specificity, prev_true = prevalence,
    endpoint = "both", sens_pg = 0.70, spec_pg = 0.90,
    succ_sens = 0.985, succ_spec = 0.985, n_at_looks = seq(200, 700, 50),
    min_pos = 60, min_neg = 0, fut = c(0, 0.05), method = "exact"
  )
  broglio_mc <- oc_grid(
    sens_true = sensitivity, spec_true = specificity, prev_true = prevalence,
    endpoint = "both", sens_pg = 0.70, spec_pg = 0.90,
    succ_sens = 0.985, succ_spec = 0.985, n_at_looks = seq(200, 700, 50),
    min_pos = 60, min_neg = 0, fut = 501 / 10000, method = "mc",
    n_mc = 10000L, joint_prediction = broglio_prediction
  )
  rules$rule <- ifelse(rules$fut == 0, "no_futility", "exact")
  broglio_mc$rule <- "broglio"

  # Only compare_rules() reports changes relative to no futility stopping.
  broglio_mc$power_change <- NA_real_
  broglio_mc$n_saved <- NA_real_
  keep <- c("prev_true", "rule", "power", "early_success", "stop_futility",
            "n_avg", "truncation_bound", "power_change", "n_saved")
  results <- rbind(rules[keep], broglio_mc[keep])
  results$scenario <- scenario
  results
}
```

``` r

joint_curves <- rbind(
  evaluate_rules(0.824, 0.963, "alternative"),
  evaluate_rules(0.70,  1.00,  "sensitivity_null"),
  evaluate_rules(1.00,  0.90,  "specificity_null")
)
```

To reduce computation time,
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
can skip extremely unlikely outcomes, such as very high numbers of false
positives or false negatives. The maximum effect on each calculated
probability (`truncation_bound`) is below 10^{-12} in every scenario.

``` r

at20 <- subset(joint_curves, prev_true == 0.20)
exact <- subset(at20, rule == "exact")
broglio_mc <- subset(at20, rule == "broglio")
bounds <- subset(at20, rule == "no_futility")
```

| Scenario         | Exact prediction | Broglio MC | No futility |
|:-----------------|-----------------:|-----------:|------------:|
| Alternative      |          92.366% |    92.353% |     93.478% |
| Sensitivity null |           4.538% |     4.537% |      4.680% |
| Specificity null |           4.712% |     4.710% |      4.853% |

At 20% prevalence, both futility rules meet the power and partial-null
error targets. Under the alternative, binding futility with exact
prediction reduces mean enrolment by 13.2 participants and power by 1.11
percentage points compared with ignoring futility.

### What if futility is non-binding?

If investigators can continue recruitment after a futility
recommendation, some trials that would have stopped may go on to
succeed. Ignoring all futility recommendations therefore gives an upper
bound on the type I error rate.

Consider a test with sensitivity at or below 0.70. For the same sequence
of histology results, correcting a false negative can only help the test
meet the sensitivity criterion. Correcting a false positive can only
help it meet the specificity criterion. With no futility stopping, joint
success is therefore most likely at sensitivity 0.70 and specificity 1.
The same argument gives sensitivity 1 and specificity 0.90 when
specificity is at or below its goal.

These two cases cover the two parts of the joint null hypothesis. At 20%
prevalence, the larger of the two error rates without futility stopping
is 4.853%. This bounds the one-sided type I error rate at this
prevalence even if investigators act on only some futility
recommendations.

### At which prevalences are both targets met?

Compare the unrounded probabilities with the targets

``` r

by_rule <- function(name) {
  x <- subset(joint_curves, rule == name)
  alt <- subset(x, scenario == "alternative")
  data.frame(
    prevalence = alt$prev_true,
    power = alt$power,
    sens_null = x$power[x$scenario == "sensitivity_null"],
    spec_null = x$power[x$scenario == "specificity_null"]
  )
}
grid <- by_rule("exact")
broglio_grid <- by_rule("broglio")
no_fut <- by_rule("no_futility")

meets_targets <- function(x) {
  with(x, power >= 0.90 & sens_null <= 0.05 & spec_null <= 0.05)
}
passing <- grid$prevalence[meets_targets(grid) & meets_targets(broglio_grid)]
```

With binding futility, both methods meet the power and partial-null
error targets only at the grid points from 18.2% through 22.1%. At 22.2%
prevalence, the specificity-null error rate is 5.0016% with exact
prediction and 5.0007% with Broglio et al.’s MC rule.

![Power rises with prevalence. The specificity-null error rate crosses
5% before the sensitivity-null error rate. Simulated estimates are close
to the numerical
curves.](julian_files/figure-html/prevalence-plot-1.png)

The solid curves show the numerical probabilities with exact prediction.
The points show simulation estimates. The bars show pointwise 95% exact
binomial lower limits for power and two-sided 95% intervals for type I
error. The dashed lines mark the targets.

At 15% prevalence, only 105 histology positives are expected by 700
participants. Even without futility stopping, joint power is only
85.17%. At higher prevalence, more trials are eligible for early
success. With exact prediction the specificity-null error first exceeds
5% at 22.2% on the grid, followed by the sensitivity-null error at
25.1%. Both exceed 5% at 30% prevalence.

## Exploring other thresholds and sample sizes at 20% prevalence

Could we lower the posterior threshold while retaining all 11 analyses
and the minimum of 60 histology positives? We use
[`calibrate_threshold()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
to find the smallest candidate for which the one-sided type I error is
at most 5% under both partial nulls. We repeat the search ignoring
futility to allow for trials that continue after a futility
recommendation.

By default,
[`calibrate_threshold()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
and
[`sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
use
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
to calculate the probabilities of success numerically. We use exact
prediction at each interim analysis (`method = "exact"`). The table
gives the larger of the two partial-null probabilities, including an
upper bound on any probability omitted from the numerical calculation.

``` r

partial_nulls <- data.frame(
  scenario = c("Sensitivity", "Specificity"),
  sens_true = c(0.70, 1), spec_true = c(1, 0.90), prev_true = 0.20
)

calibrate <- function(fut, thresholds, looks) {
  calibrate_threshold(
    partial_nulls, thresholds, n_at_looks = looks, alpha = 0.05,
    endpoint = "both", sens_pg = 0.70, spec_pg = 0.90,
    min_pos = 60, min_neg = 0, fut = fut, method = "exact"
  )
}
thresholds <- c(0.983, 0.984, 0.985, 0.986)
binding <- calibrate(0.05, thresholds, seq(200, 700, 50))
nonbinding <- calibrate(0, thresholds, seq(200, 700, 50))
```

| Threshold | Binding futility | No futility |
|----------:|-----------------:|------------:|
|     0.983 |           5.206% |      5.363% |
|     0.984 |           4.951% |      5.103% |
|     0.985 |           4.712% |      4.853% |
|     0.986 |           4.456% |      4.591% |

The first qualifying threshold is 0.984 with binding futility and 0.985
when futility is ignored. At 0.984 the specificity-null error exceeds 5%
if recruitment continues after every futility recommendation.

We retain the original threshold of 0.985 and compare three maximum
sample sizes. We keep the first analysis at 200 participants and
subsequent analyses every 50. For each candidate,
[`sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
uses the corresponding maximum when predicting success. Power assumes
binding futility and excludes any omitted probability.

``` r

joint_size <- sample_size(
  data.frame(sens_true = 0.824, spec_true = 0.963, prev_true = 0.20),
  n_at_looks = lapply(c(600, 650, 700), function(n) seq(200, n, 50)),
  power = 0.90, endpoint = "both", sens_pg = 0.70, spec_pg = 0.90,
  succ_sens = 0.985, succ_spec = 0.985, min_pos = 60, min_neg = 0,
  fut = 0.05, method = "exact"
)

# Reassess type I error at the selected maximum sample size.
short_null <- calibrate(0.05, 0.985, joint_size$selected_looks)
short_bound <- calibrate(0, 0.985, joint_size$selected_looks)
```

| Maximum N | Joint power | Mean N |
|----------:|------------:|-------:|
|       600 |     88.362% |  380.9 |
|       650 |     90.565% |  386.8 |
|       700 |     92.366% |  391.9 |

Of the three candidates, 650 participants is the smallest maximum giving
at least 90% power. With this maximum, the sensitivity-null and
specificity-null error rates are 4.311% and 4.472%, respectively. Even
ignoring futility, the larger error rate is 4.593%. This exploratory
comparison applies at 20% prevalence. The prevalence analysis above
retains the original maximum of 700.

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
