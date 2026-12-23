# Stopping for futility in RAPTOR-C19

Should recruitment continue if estimated sensitivity and specificity
both exceed their performance goals? In RAPTOR-C19, the SD Biosensor
test correctly classified 124 of 150 PCR-positive participants and 260
of 264 PCR-negative participants. Both estimates exceed the goals of 80%
and 95%. Whether we would continue also depends on the strength of
evidence required for success and the number of participants we can
still recruit.

Fleming et al. (2024) used data from two SARS-CoV-2 antigen tests to
illustrate group sequential stopping for futility. We apply a different,
hypothetical Bayesian rule to the same cumulative tables. These are
retrospective decisions. Neither set of rules governed recruitment in
RAPTOR-C19.

## Reconstructing the diagnostic tables

The reference test was PCR. Fleming et al. considered analyses after
approximately 50, 100, and 150 PCR-positive participants for each
device. Daily reporting meant that the first two counts could exceed
their targets. The two series contain different numbers of participants,
so we assess each test separately.

Table 5 of Fleming et al. gives the total number tested, the number of
PCR positives, and the two correct classification counts. We derive the
false negatives and false positives by subtraction.

``` r

library(adaptDiag)

observed <- data.frame(
  device = rep(c("BD Veritor", "SD Biosensor"), each = 3),
  n = c(167, 278, 378, 136, 306, 414),
  positive = c(52, 103, 150, 53, 103, 150),
  tp = c(38, 78, 118, 47, 87, 124),
  tn = c(113, 172, 225, 81, 199, 260)
)
observed$fn <- with(observed, positive - tp)
observed$fp <- with(observed, n - positive - tn)
```

| Device       |   N |  TP |  FN |  TN |  FP | Sensitivity | Specificity |
|:-------------|----:|----:|----:|----:|----:|------------:|------------:|
| BD Veritor   | 167 |  38 |  14 | 113 |   2 |      73.08% |      98.26% |
| BD Veritor   | 278 |  78 |  25 | 172 |   3 |      75.73% |      98.29% |
| BD Veritor   | 378 | 118 |  32 | 225 |   3 |      78.67% |      98.68% |
| SD Biosensor | 136 |  47 |   6 |  81 |   2 |      88.68% |      97.59% |
| SD Biosensor | 306 |  87 |  16 | 199 |   4 |      84.47% |      98.03% |
| SD Biosensor | 414 | 124 |  26 | 260 |   4 |      82.67% |      98.48% |

## Two questions about futility

Fleming et al. asked whether there was sufficient evidence that
**either** sensitivity or specificity fell short of its goal. Their
exact group sequential analysis considered two target product profiles
(Tables 3 and 4).

| Profile    | Sensitivity | Specificity | Published decision for both devices |
|:-----------|------------:|------------:|:------------------------------------|
| Acceptable |         80% |         95% | No early termination                |
| Desirable  |         97% |         99% | Stop at the first analysis          |

We ask how likely it is that **both** endpoints will meet prespecified
posterior criteria at maximum enrolment. The published target of 150 PCR
positives at an assumed prevalence of 30% corresponds to an expected
total of 500 participants. We use 500 as a fixed maximum. This changes
the design because the final number of PCR positives is now random. All
six observed tables occur before this maximum.

For each device we assume independent participants, constant accuracy
and prevalence, and complete paired results at each analysis. We use
independent Beta(0.1, 0.1) priors for sensitivity, specificity, and
prevalence. We require at least one participant in each reference group.

1.  Stop for success if the posterior probability of exceeding each goal
    is at least 0.975 at the same analysis.
2.  Otherwise, stop for futility if the predictive probability of
    meeting both criteria at 500 is below 5%.
3.  Otherwise, continue. At 500 participants, the trial ends whether or
    not it succeeds.

The thresholds are illustrative. We have not calibrated the type I error
or power of a prospective study. The [methodology
vignette](https://graemeleehickey.github.io/adaptDiag/articles/technical-details.md)
explains the beta-binomial prediction. The examples below use saved
results by default. Set `refresh: true` under `params` in the YAML
header to repeat the calculations when knitting.

## First analysis of BD Veritor

We supply a single cumulative table to
[`analyse_interim()`](https://graemeleehickey.github.io/adaptDiag/reference/analyse_interim.md).
The function takes the four cell counts, so it needs neither participant
records nor their order within the analysis.

``` r

assess <- function(x, sens_goal, spec_goal, maximum) {
  analyse_interim(
    tp = x$tp, tn = x$tn, fp = x$fp, fn = x$fn, n_max = maximum,
    endpoint = "both", sens_pg = sens_goal, spec_pg = spec_goal,
    prior_sens = c(0.1, 0.1), prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1), succ_sens = 0.975, succ_spec = 0.975,
    min_pos = 1, min_neg = 1, fut = 0.05, method = "exact"
  )
}
```

``` r

first <- assess(observed[1, ], 0.80, 0.95, 500)
```

``` r

first[c("pp_sens", "pp_spec", "ppp_succ_both", "decision")]
#>     pp_sens   pp_spec ppp_succ_both          decision
#> 1 0.1221135 0.9767231  0.0009042877 stop for futility
```

With only 38 true positives among 52 PCR positives, the posterior
probability that sensitivity exceeds 80% is 12.21%. Specificity already
meets its posterior criterion (97.67%). The predictive probability of
demonstrating both by 500 participants is only 0.090%. We would stop for
futility.

## Following each device until a decision

[`analyse_interim()`](https://graemeleehickey.github.io/adaptDiag/reference/analyse_interim.md)
has no information about earlier analyses. To avoid counting later
observations after a stop, we process each series in order and finish at
the first decision.

``` r

follow_device <- function(tables, sens_goal, spec_goal) {
  path <- data.frame()
  for (i in seq_len(nrow(tables))) {
    result <- assess(tables[i, ], sens_goal, spec_goal, 500)
    path <- rbind(path, data.frame(device = tables$device[i], result))
    if (result$decision != "continue") break
  }
  path
}

profile <- function(sens_goal, spec_goal) {
  rbind(
    follow_device(subset(observed, device == "BD Veritor"), sens_goal, spec_goal),
    follow_device(subset(observed, device == "SD Biosensor"), sens_goal, spec_goal)
  )
}
```

``` r

acceptable <- profile(0.80, 0.95)
desirable <- profile(0.97, 0.99)
```

### Acceptable profile

The first two probabilities refer to the evidence **now**. The third
predicts joint success **at 500**.

| Device       |   N | Pr(Se \> 80%) | Pr(Sp \> 95%) | Predictive | Decision          |
|:-------------|----:|--------------:|--------------:|-----------:|:------------------|
| BD Veritor   | 167 |        12.21% |        97.67% |      0.09% | stop for futility |
| SD Biosensor | 136 |        96.08% |        91.11% |     54.71% | continue          |
| SD Biosensor | 306 |        88.69% |        99.06% |     27.56% | continue          |
| SD Biosensor | 414 |        80.59% |        99.91% |      0.43% | stop for futility |

SD Biosensor would continue twice. By 414 participants the observed
sensitivity is still above 80%, but the posterior probability that it
exceeds 80% is only 80.59%. With 86 participants remaining, the
predictive probability of joint success has fallen to 0.43%.

This explains why the two approaches can disagree. There is little
evidence that sensitivity is *below* 80%, yet little prospect of
accumulating enough evidence to demonstrate that it is *above* 80%
within the remaining sample.

### Desirable profile

``` r

desirable[c("device", "n", "ppp_succ_both", "decision")]
#>         device   n ppp_succ_both          decision
#> 1   BD Veritor 167             0 stop for futility
#> 2 SD Biosensor 136             0 stop for futility
```

Both approaches stop at the first analysis. Each device has already
produced two false positives. Even if every remaining participant were
PCR negative and classified correctly, could either device demonstrate
specificity above 99%?

``` r

with(desirable, pbeta(0.99, 0.1 + tn + (500 - n), 0.1 + fp, lower.tail = FALSE))
#> [1] 0.9300321 0.9294673
```

Neither probability reaches 0.975. Joint success is therefore
impossible, even before considering sensitivity.

## How much does the recruitment limit matter?

Consider the last SD Biosensor table under the acceptable profile. We
hold the observations fixed and assess four possible maximum sample
sizes. This is a comparison of hypothetical designs. Choosing a new
maximum after seeing the data would require a separate evaluation of the
resulting stopping rule.

``` r

limits <- c(500, 550, 600, 700)
remaining <- do.call(rbind, lapply(limits, function(n) {
  x <- assess(observed[6, ], 0.80, 0.95, n)
  data.frame(maximum = n, additional = n - x$n,
             predictive = x$ppp_succ_both, decision = x$decision)
}))
```

| Maximum N | Still to recruit | Predictive probability | Decision          |
|----------:|-----------------:|-----------------------:|:------------------|
|       500 |               86 |                  0.43% | stop for futility |
|       550 |              136 |                  3.27% | stop for futility |
|       600 |              186 |                  7.11% | continue          |
|       700 |              286 |                 14.57% | continue          |

The posterior evidence at 414 participants is identical in every row.
Increasing the maximum from 500 to 600 raises the predictive probability
from 0.43% to 7.11%, enough to change the recommendation. For a
prospective example of choosing a maximum when prevalence is uncertain,
see the [pancreatic cancer
study](https://graemeleehickey.github.io/adaptDiag/articles/pancreatic-cancer.md).

## Reference

Fleming S, Mwandigha L, Fanshawe TR (2024). Practical and analytical
considerations when performing interim analyses in diagnostic test
accuracy studies. *Diagnostic and Prognostic Research*, **8**, 12.
[doi:10.1186/s41512-024-00174-4](https://doi.org/10.1186/s41512-024-00174-4).

Counts and target profiles adapted from Tables 3–5 under [CC BY
4.0](https://creativecommons.org/licenses/by/4.0/). We derived the two
error counts, calculated percentages, and applied the Bayesian rules
described above.
