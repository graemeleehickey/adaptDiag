# Adaptive sample size selection for diagnostic accuracy trials

Suppose we are planning an adaptive trial to evaluate a new diagnostic
test. We may choose sensitivity or specificity as the primary endpoint,
or specify both as co-primary endpoints. Our objective is to demonstrate
that each primary endpoint exceeds its prespecified performance goal.

We specify a maximum sample size and a series of interim analyses. We
can stop recruitment early if we have sufficient evidence of success or
if further recruitment is unlikely to lead to success. The number of
participants we enrol therefore depends on the results we observe.

## Sensitivity and specificity

Each participant undergoes the new test and a reference test.
Sensitivity (s) is the probability of a positive result on the new test
given a positive reference result. Specificity (c) is the probability of
a negative result on the new test given a negative reference result.
Prevalence (p) is the probability of a positive reference result.

For example, consider the first 200 participants in a simulated trial of
the [GeneSearch
assay](https://graemeleehickey.github.io/adaptDiag/articles/julian.md).
Histology is the reference standard. We observe the following counts,
denoted collectively by D.

| GeneSearch result | Histology positive | Histology negative | Total |
|:------------------|-------------------:|-------------------:|------:|
| Positive          |            47 (TP) |            16 (FP) |    63 |
| Negative          |             0 (FN) |           137 (TN) |   137 |
| Total             |                 47 |                153 |   200 |

The true positives (TP) and false negatives (FN) contribute to the
estimate of sensitivity. The true negatives (TN) and false positives
(FP) contribute to the estimate of specificity. The observed proportions
are

\begin{aligned} \widehat{s} &=
\frac{\mathrm{TP}}{\mathrm{TP}+\mathrm{FN}} = \frac{47}{47} = 1,\\
\widehat{c} &= \frac{\mathrm{TN}}{\mathrm{TN}+\mathrm{FP}} =
\frac{137}{153} \approx 0.8954,\\ \widehat{p} &=
\frac{\mathrm{TP}+\mathrm{FN}}{n} = \frac{47}{200} = 0.235.
\end{aligned}

At a given sample size n, the two denominators depend on prevalence. For
example, at 20% prevalence we expect 40 of the first 200 participants to
contribute to the estimate of sensitivity and 160 to the estimate of
specificity.

## Assessing the performance goals

We assume independent participants, constant prevalence and test
performance, and complete paired results at each analysis. The number of
reference positives has a binomial distribution with parameters n and p.
Given the reference results, the numbers of true positives and true
negatives are independent binomial counts with success probabilities s
and c, respectively.

For a binomial count of x successes in m observations, a
\mathrm{Beta}(a,b) prior on the success probability gives a
\mathrm{Beta}(a+x,b+m-x) posterior. We use independent
\mathrm{Beta}(0.1,0.1) priors for s, c, and p. For the table above,

\begin{aligned} s \mid D &\sim \mathrm{Beta}(47.1,0.1),\\ c \mid D &\sim
\mathrm{Beta}(137.1,16.1),\\ p \mid D &\sim \mathrm{Beta}(47.1,153.1).
\end{aligned}

Suppose the performance goals are 0.70 for sensitivity and 0.90 for
specificity. We calculate the posterior probability of exceeding each
goal from the upper tail of the corresponding beta distribution.

``` r

library(adaptDiag)

pp_sens <- pbeta(0.70, 47.1, 0.1, lower.tail = FALSE)
pp_spec <- pbeta(0.90, 137.1, 16.1, lower.tail = FALSE)
print(c(sensitivity = pp_sens, specificity = pp_spec), digits = 10)
#>  sensitivity  specificity 
#> 0.9999999995 0.4449512155
```

The posterior probability that sensitivity exceeds 0.70 is greater than
99.99%. The posterior probability that specificity exceeds 0.90 is only
44.50%.

## The Goldilocks approach

In the Goldilocks approach of Broglio et al. (2014), we reassess the
sample size during recruitment. In the diagnostic example in Section 6
of their paper, both test results are available for each participant at
each analysis. We use posterior probabilities to decide whether the
evidence is already sufficient for success. If it is insufficient, we
use a predictive probability to decide whether further recruitment is
worthwhile.

We use the original GeneSearch analysis times, starting at 200
participants and continuing every 50 participants up to a maximum of
700. At each interim analysis we apply the following rules in order.

1.  Check the minimum counts. If there are fewer than 35 histology
    positives, continue to the next analysis. There is no minimum number
    of histology negatives.
2.  Assess success. For a single primary endpoint, stop for success if
    the posterior probability of exceeding its performance goal is at
    least 0.985. For co-primary endpoints, both posterior probabilities
    must be at least 0.985 at the same analysis.
3.  Assess futility. If the trial has yet to succeed, calculate the
    predictive probability of meeting the required posterior criteria at
    700 participants. Stop for futility if this probability is below 5%.
    Otherwise, continue to the next analysis.

At 700 participants, the trial succeeds if it meets the minimum counts
and the posterior success criteria. Otherwise, it ends without success.
There is no further prediction.

With 47 histology positives at the first analysis, the trial is eligible
for a decision. If sensitivity were the sole primary endpoint
(`endpoint = "sens"`), we would stop for success. With specificity alone
(`endpoint = "spec"`) or with both endpoints (`endpoint = "both"`), we
need to assess futility.

### Predicting success at the maximum sample size

We take sensitivity and specificity as co-primary endpoints. Let q(D) be
the probability of meeting both posterior criteria at 700 participants,
given the data so far. For this prediction we suppose that all 500
remaining participants are enrolled, irrespective of any intervening
analyses.

Let K denote the number of histology positives among these 500
participants. Given K=k, let U and V be the additional true positives
and true negatives, respectively. Integrating the binomial probabilities
over the three posterior distributions gives

\begin{aligned} K \mid D &\sim \mathrm{BB}(500,47.1,153.1),\\ U \mid
K=k,D &\sim \mathrm{BB}(k,47.1,0.1),\\ V \mid K=k,D &\sim
\mathrm{BB}(500-k,137.1,16.1). \end{aligned}

Here \mathrm{BB}(m,a,b) denotes the beta-binomial distribution of a
count in m trials when the binomial probability follows a
\mathrm{Beta}(a,b) distribution. For any values of k, u, and v, we can
update the observed table and apply the same posterior criteria to 47+u
true positives out of 47+k and 137+v true negatives out of 153+500-k.

## Evaluating the design

Before starting the trial, we want to know how often it will succeed and
how many participants we expect to enrol. The probability of success at
any of the 11 analyses is the power when both endpoints exceed their
goals and the type I error rate when either endpoint is at or below its
goal.

For illustration, we consider the specificity null with true sensitivity
1, specificity 0.90, and prevalence 0.20. Specificity is exactly at its
performance goal, so declaring joint success is a type I error. These
values determine how we generate data across trials. Within a trial, we
use only the observed results and the prespecified priors to predict
success.

We consider three approaches. The first two simulate trials and differ
in how they predict success at each interim analysis. The third uses
exact prediction and calculates the operating characteristics
numerically. In
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md),
`method` controls prediction within a trial and `evaluation` controls
how we evaluate the design across trials.

The simulations use the 20,000 paired trials in `broglio-pairs.rds` for
this scenario. By default, the vignette reads the numerical calculations
and the results for one illustrative trial from
`technical-details-results.rda`. Set `refresh: true` under `params` in
the YAML header to repeat these calculations when knitting.

### Simulation with Monte Carlo prediction

With `evaluation = "simulation"` and `method = "mc"`, we simulate each
participant’s reference result and test result. At each eligible interim
analysis without success, we draw K, U, and V from their predictive
distributions and check whether the completed trial would succeed. We
repeat this step B times. If X of these completions succeed, the Monte
Carlo (MC) estimate of q(D) is

\widehat q = X/B,\qquad X \mid D \sim \mathrm{Binomial}(B,q(D)).

With B=10{,}000, `adaptDiag` stops for futility when \widehat q \< 0.05,
i.e., when X\leq 499. Each simulated trial contributes one outcome,
irrespective of how many predictive draws we make.

Read the paired outcomes and recover the original predictive draws for
the first analysis

``` r

pairs_file <- "broglio-pairs.rds"
if (!file.exists(pairs_file)) {
  pairs_file <- system.file("doc", pairs_file, package = "adaptDiag", mustWork = TRUE)
}
pairs_data <- readRDS(pairs_file)
trials <- subset(pairs_data[["trials"]], scenario == "20_Sp")

# A decision of 3 denotes joint success at any analysis.
mc_success <- trials$mc == 3
exact_success <- trials$exact == 3
```

The paired simulation used a separate random number stream for each
trial and a substream for the predictive draws. We use the original
batch seed to recover the observations and repeat the MC prediction. For
a new trial, a seed in
[`analyse_interim()`](https://graemeleehickey.github.io/adaptDiag/reference/analyse_interim.md)
suffices.

``` r

recover_trial <- function() {
  original <- rngtools::getRNG()
  on.exit(rngtools::RNGseed(original))
  RNGkind("L'Ecuyer-CMRG")

  # Batch 18 under the specificity null at 20% prevalence
  batch <- subset(pairs_data[["blocks"]], scenario == "20_Sp" & batch == 18)
  fit <- multi_trial(
    sens_true = 1, spec_true = 0.90, prev_true = 0.20,
    sens_pg = 0.70, spec_pg = 0.90, succ_sens = 0.985, succ_spec = 0.985,
    n_at_looks = seq(200, 700, 50), method = "exact",
    n_trials = batch$trials, seed = batch$seed
  )
  sims <- fit[["sims"]]
  path <- subset(sims, trial == 211)
  first <- path[1, ]

  # Repeat the predictive draws at the first analysis.
  stream <- attr(sims, "rng")[[211]]
  rngtools::RNGseed(parallel::nextRNGSubStream(stream))
  prediction <- analyse_interim(
    tp = first$tp, tn = first$tn, fp = first$fp, fn = first$fn,
    n_max = 700, sens_pg = 0.70, spec_pg = 0.90,
    succ_sens = 0.985, succ_spec = 0.985, min_pos = 35, min_neg = 0,
    fut = 0.05, method = "mc", n_mc = 10000
  )
  list(path = path, prediction = prediction)
}
trial211 <- recover_trial()
```

``` r

trial211$prediction[c("ppp_succ_both", "decision")]
#>   ppp_succ_both          decision
#> 1        0.0469 stop for futility
```

The table of 200 participants comes from trial 211 in batch 18. At this
first analysis, 469 of the 10,000 predictive draws met both criteria
(4.69%). The trial stopped for futility.

### Simulation with exact prediction

We retain `evaluation = "simulation"` and change to `method = "exact"`.
We use the same simulated participants and test results, and calculate
q(D) by summing over the possible completions of the trial.

For each k, let S_k and C_k be the conditional probabilities of meeting
the sensitivity and specificity criteria at 700. Since U and V are
conditionally independent given K and D, the joint predictive
probability at the first analysis is

q(D) = \sum\_{k=0}^{500} P(K=k\mid D)\\S_k C_k.

The same k determines both final denominators. This is why we multiply
the two conditional probabilities before averaging over K. For a trial
with sensitivity or specificity as the sole primary endpoint, we use S_k
or C_k, respectively, in place of the product.

We can apply the stopping rules to the observed counts using
[`analyse_interim()`](https://graemeleehickey.github.io/adaptDiag/reference/analyse_interim.md).

``` r

interim <- analyse_interim(
  tp = 47, fn = 0, tn = 137, fp = 16, n_max = 700,
  endpoint = "both", sens_pg = 0.70, spec_pg = 0.90,
  succ_sens = 0.985, succ_spec = 0.985,
  min_pos = 35, min_neg = 0, fut = 0.05, method = "exact"
)
interim[c("pp_sens", "pp_spec", "ppp_succ_both", "decision")]
#>   pp_sens   pp_spec ppp_succ_both decision
#> 1       1 0.4449512    0.05112563 continue
```

Calculate the sum from the numbers of correct classifications required
for success

``` r

limits <- stopping_boundaries(
  n_max = 700, sens_pg = 0.70, spec_pg = 0.90,
  succ_sens = 0.985, succ_spec = 0.985
)
sens <- subset(limits, endpoint == "sens")
spec <- subset(limits, endpoint == "spec")

k <- 0:500
weight <- extraDistr::dbbinom(k, 500, 47.1, 153.1)

# Subtract the correct classifications already observed.
need_tp <- sens$min_correct[match(47 + k, sens$n_ref)] - 47
need_tn <- spec$min_correct[match(153 + 500 - k, spec$n_ref)] - 137

# P(U >= need_tp) and P(V >= need_tn) for each k
S <- extraDistr::pbbinom(need_tp - 1, k, 47.1, 0.1, lower.tail = FALSE)
C <- extraDistr::pbbinom(need_tn - 1, 500 - k, 137.1, 16.1, lower.tail = FALSE)
sum(weight * S * C)
#> [1] 0.05112563
```

The predictive probability of joint success (`ppp_succ_both`) is 5.113%.
This exceeds 5%, so the trial continues. In this simulated trial, both
posterior criteria were first met at 700 participants.

Follow the trial from 200 to 700 participants with exact prediction

``` r

print(trial211$path[c("n", "tp", "tn", "fp", "fn", "pp_spec", "ppp_succ_both")],
      row.names = FALSE)
#>    n  tp  tn fp fn   pp_spec ppp_succ_both
#>  200  47 137 16  0 0.4449512    0.05112563
#>  250  56 178 16  0 0.8122632    0.29970401
#>  300  65 216 19  0 0.8541640    0.31088614
#>  350  76 250 24  0 0.7698781    0.11712297
#>  400  84 288 28  0 0.7656166    0.06705560
#>  450  96 325 29  0 0.8856655    0.17474084
#>  500 112 357 31  0 0.9190741    0.19870763
#>  550 124 393 33  0 0.9497715    0.26958826
#>  600 132 433 35  0 0.9731016    0.43276239
#>  650 146 466 38  0 0.9743464    0.30083404
#>  700 158 503 39  0 0.9896050            NA
```

Exact prediction uses no random draws. With MC prediction the same
interim data can lead to different decisions. For example, the
probability that at most 499 of 10,000 draws predict success is

``` r

q <- interim$ppp_succ_both
prob_stop <- pbinom(499, size = 10000, prob = q)
prob_stop
#> [1] 0.2984401
```

If we repeated the predictive draws for these 200 participants, MC
prediction would recommend stopping about 29.84% of the time. Exact
prediction would recommend continuing every time.

![Exact prediction stops below five per cent. With 10,000 predictive
draws the probability of stopping falls gradually near five per cent. At
5.113 per cent it is about 30 per
cent.](technical-details_files/figure-html/decision-plot-1.png)

### Numerical evaluation with exact prediction

We retain `method = "exact"` and change to `evaluation = "numerical"`.
These are the defaults in
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md).
We calculate the probability of reaching each possible table at each
analysis without having stopped earlier. For true prevalence,
sensitivity, and specificity (p,s,c), the probabilities of a true
positive, false negative, true negative, and false positive for the next
participant are

ps,\quad p(1-s),\quad (1-p)c,\quad (1-p)(1-c).

In our example, these probabilities are 0.20, 0, 0.72, and 0.08. They
determine the multinomial distribution of the first 200 observations and
of each subsequent group of 50.

Let a_j(d) be the probability of reaching analysis j with table d and no
earlier stop. Let I_j(d) indicate that the minimum counts and both
posterior success criteria are met. The probability of first declaring
success at analysis j is \sum_d a_j(d) I_j(d). Adding these
probabilities gives the overall probability of success,

\pi = \sum\_{j=1}^{11}\sum_d a_j(d)\\I_j(d).

For example, the table we observed at 200 participants contributes no
probability to success at that analysis. Since q(D) exceeds 5%, we carry
its entire probability forward and distribute it over the possible
outcomes for the next 50 participants. A table that leads to success or
futility contributes nothing to subsequent analyses.

If N is the sample size at stopping, each trial starts with 200
participants and recruits another 50 each time it continues. Hence

E(N) = 200 + 50 \sum\_{j=2}^{11} P(\text{reach analysis }j).

For numerical evaluation,
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
calls
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md).
We use the latter directly with `details = TRUE` to obtain the stopping
probabilities at each analysis.

``` r

exact <- operating_characteristics(
  sens_true = 1, spec_true = 0.90, prev_true = 0.20,
  endpoint = "both", sens_pg = 0.70, spec_pg = 0.90,
  succ_sens = 0.985, succ_spec = 0.985,
  n_at_looks = seq(200, 700, 50), min_pos = 35, min_neg = 0,
  fut = 0.05, method = "exact", details = TRUE
)
```

``` r

sum(exact$by_look$success)
#> [1] 0.05927491
exact$summary$n_avg
#> [1] 311.1227
```

The probability of success is returned as `power`. Here it is the type I
error rate. To save computation, the package can omit very unlikely
counts. In this example, the resulting error in the probability of
success is less than 10^{-12}, apart from floating-point rounding.

## Comparing the three approaches

For simulation,
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
calls
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
to generate trials and
[`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
to apply the stopping rules. Here we use the saved paired outcomes to
compare the two prediction methods on the same 20,000 trials.

``` r

# In the paired results, n_mc and n_exact are enrolments at stopping.
comparison <- data.frame(
  column = c("adaptDiag MC", "adaptDiag exact", "adaptDiag numerical"),
  prediction = c("Monte Carlo", "Exact", "Exact"),
  evaluation = c("Simulation", "Simulation", "Numerical"),
  type1_error = c(mean(mc_success), mean(exact_success), exact$summary$power),
  mean_n = c(mean(trials$n_mc), mean(trials$n_exact), exact$summary$n_avg)
)
```

| GeneSearch column   | Prediction  | Evaluation | Type I error | Mean N |
|:--------------------|:------------|:-----------|-------------:|-------:|
| adaptDiag MC        | Monte Carlo | Simulation |       5.795% |  311.4 |
| adaptDiag exact     | Exact       | Simulation |       5.805% |  311.7 |
| adaptDiag numerical | Exact       | Numerical  |       5.927% |  311.1 |

Under this partial null, the numerical calculation gives a mean sample
size of 311.1 participants, well below the maximum of 700. Most trials
(93.13%) stop for futility.

The first two rows differ only in how we predict success. We can compare
their decisions for each simulated trial.

``` r

table(MC = mc_success, Exact = exact_success)
#>        Exact
#> MC      FALSE  TRUE
#>   FALSE 18838     3
#>   TRUE      1  1158
```

Of the 20,000 trials, 1,158 succeeded under both rules. A further 3
succeeded only under exact prediction, including trial 211, and 1
succeeded only under MC prediction. The net difference was two
successes, or 0.010 percentage points.

The last two rows use the same stopping rule. With exact prediction,
uncertainty in the simulation estimate arises from the finite number of
simulated trials. If W_i indicates success at any analysis of trial i,
the estimated probability of success and its Monte Carlo standard error
for M independent trials are

\widehat{\pi} = \frac{1}{M}\sum\_{i=1}^{M} W_i,\qquad
\widehat{\mathrm{SE}}(\widehat{\pi}) =
\sqrt{\frac{\widehat{\pi}(1-\widehat{\pi})}{M}}.

``` r

M <- nrow(trials)
estimate <- mean(exact_success)
mcse <- sqrt(estimate * (1 - estimate) / M)
ci <- binom.test(sum(exact_success), M)$conf.int
```

The estimated type I error rate is 5.805% (95% exact binomial confidence
interval 5.485% to 6.138%). The numerical result of 5.927% differs from
this estimate by 0.74 Monte Carlo standard errors. Increasing `n_trials`
reduces simulation uncertainty. Increasing `n_mc` affects only MC
prediction within a trial.

The [GeneSearch
vignette](https://graemeleehickey.github.io/adaptDiag/articles/julian.html#type-i-error-under-the-two-partial-nulls)
considers both partial nulls and the effect of prevalence. The
[sensitivity
vignette](https://graemeleehickey.github.io/adaptDiag/articles/type1-error.md)
illustrates how to choose a posterior success threshold for a single
primary endpoint.

## Reference

Broglio KR, Connor JT, Berry SM (2014). Not too big, not too small: a
Goldilocks approach to sample size selection. *Journal of
Biopharmaceutical Statistics*, **24**(3), 685–705.
[doi:10.1080/10543406.2014.888569](https://doi.org/10.1080/10543406.2014.888569).
