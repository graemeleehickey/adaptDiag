# Technical details of prediction and evaluation

Why does `adaptDiag` give three different values for the type I error
rate in the [GeneSearch
example](https://graemeleehickey.github.io/adaptDiag/articles/julian.html#type-i-error-under-the-two-partial-nulls)?
Consider the specificity null at 20% prevalence, with true sensitivity 1
and specificity 0.90. A declaration of joint success is a type I error.

1.  Given the observations so far, what is the probability of meeting
    both success criteria at 700 participants? This prediction
    determines whether to stop the current trial for futility. In
    [`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md),
    `method` specifies how we make the prediction.
2.  If we repeated the trial under these assumptions, how often would we
    declare success at any analysis? This is the operating
    characteristic we want to evaluate. In
    [`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md),
    `evaluation` specifies how we calculate it.

## Reading the GeneSearch results

We use the original 11 analyses from 200 to 700 participants, 50
participants apart, and a minimum of 35 histology positives. There is no
minimum number of histology negatives. We use the same stopping criteria
throughout, with a futility threshold of 5% and 10,000 draws whenever we
use Monte Carlo (MC) prediction.

Calculate the four entries from the paired trials and the numerical
stopping probabilities

``` r

library(adaptDiag)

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

``` r

evaluate <- function(method, ...) {
  operating_characteristics(
    sens_true = 1, spec_true = 0.90, prev_true = 0.20,
    endpoint = "both", sens_pg = 0.70, spec_pg = 0.90,
    succ_sens = 0.985, succ_spec = 0.985,
    n_at_looks = seq(200, 700, 50), min_pos = 35, min_neg = 0,
    fut = 0.05, method = method, details = TRUE, ...
  )
}
mc <- evaluate("mc", n_mc = 10000)
exact <- evaluate("exact")
```

``` r

comparison <- data.frame(
  evaluation = c("Simulation", "Numerical"),
  mc = c(mean(mc_success), mc$summary$power),
  exact = c(mean(exact_success), exact$summary$power)
)
```

| Evaluation | MC prediction | Exact prediction |
|:-----------|--------------:|-----------------:|
| Simulation |        5.795% |           5.805% |
| Numerical  |        5.926% |           5.927% |

Read across the first row to compare `adaptDiag MC` with
`adaptDiag exact`. Both use the same 20,000 simulated trials. Only the
prediction method changes, from `method = "mc"` to `method = "exact"`.

Read down the exact prediction column to compare `adaptDiag exact` with
`adaptDiag numerical`. Both make the same decision for any given interim
data. Only the evaluation changes, from simulation of 20,000 trials to a
numerical calculation over possible trial outcomes.

The remaining entry, 5.926%, is the numerical type I error rate for a
design that uses MC prediction. We can calculate it without generating
any random numbers.

The paired outcomes are in `broglio-pairs.rds`. To update the numerical
results in `technical-details-results.rda`, set `refresh: true` under
`params` in the YAML header and knit the vignette.

## One trial at the first analysis

In trial 211 of batch 18, the first 200 participants included 47
histology positives and 153 histology negatives. The assay correctly
classified all 47 positives and 137 of the 153 negatives. This trial
illustrates why the prediction method can affect the outcome.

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

### Has the trial already succeeded?

Let s denote sensitivity, c specificity, and p prevalence. We use
independent \mathrm{Beta}(0.1,0.1) priors. If x of m participants in a
reference group are correctly classified, the corresponding posterior
distribution is \mathrm{Beta}(0.1+x,0.1+m-x). For prevalence, we count
histology positives among all participants.

Given the observed table D, the posterior distributions are

\begin{aligned} s \mid D &\sim \mathrm{Beta}(47.1,0.1),\\ c \mid D &\sim
\mathrm{Beta}(137.1,16.1),\\ p \mid D &\sim \mathrm{Beta}(47.1,153.1).
\end{aligned}

Success requires P(s\>0.70\mid D) and P(c\>0.90\mid D) to be at least
0.985 at the same analysis. These are `pp_sens` and `pp_spec`. The
minimum of 35 positives is met, but the posterior probability for
specificity is only 44.50%. We therefore assess futility.

### What does exact prediction calculate?

Suppose recruitment continued to 700 regardless of any intervening
stopping decisions. Let K be the number of histology positives among the
remaining 500 participants. Write \mathrm{BB}(n,a,b) for the
beta-binomial distribution of a count in n trials when the binomial
success probability follows a \mathrm{Beta}(a,b) distribution.

Given K=k, let U and V count the additional true positives and true
negatives, respectively. Under the independent priors,

\begin{aligned} K \mid D &\sim \mathrm{BB}(500,47.1,153.1),\\ U \mid
K=k,D &\sim \mathrm{BB}(k,47.1,0.1),\\ V \mid K=k,D &\sim
\mathrm{BB}(500-k,137.1,16.1). \end{aligned}

For each k, let S_k and C_k be the conditional probabilities of meeting
the sensitivity and specificity criteria at 700. Since U and V are
conditionally independent given K and D, the joint predictive
probability is

q(D) = \sum\_{k=0}^{500} P(K=k\mid D)\\S_k C_k.

The same k determines both final denominators, 47+k and 153+500-k. This
is why we multiply the two conditional probabilities before averaging
over K.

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

The result, `ppp_succ_both`, is 5.113%. It exceeds 5%, so the trial
continues. Exact prediction uses no random draws. It answers a question
about success at 700, even though the trial may subsequently stop before
reaching 700.

## Why MC prediction can change a decision

Each predictive draw gives one possible completion of this trial.
Conditional on D, the number X of completions meeting both success
criteria in B independent draws has distribution

X \mid D \sim \mathrm{Binomial}(B,q(D)),\qquad \widehat q = X/B.

With B=10{,}000, `adaptDiag` stops for futility when \widehat q \< 0.05,
i.e., when X\leq 499. We can calculate the probability of this decision
for the observed table.

``` r

q <- interim$ppp_succ_both
prob_stop <- pbinom(499, size = 10000, prob = q)
prob_stop
#> [1] 0.2984401
```

If we repeated the predictive draws for the same 200 participants, MC
prediction would recommend stopping about 29.84% of the time. The exact
rule would continue every time.

![Exact prediction stops below five per cent. With 10,000 predictive
draws the probability of stopping falls gradually near five per cent. At
5.113 per cent it is about 30 per
cent.](technical-details_files/figure-html/decision-plot-1.png)

Recover trial 211 and its original MC prediction from the batch seed

The paired simulation used a separate random number stream for each
trial and a substream for the `adaptDiag` predictive draws. The settings
below reproduce this particular batch. For a new analysis, a seed in
[`analyse_interim()`](https://graemeleehickey.github.io/adaptDiag/reference/analyse_interim.md)
suffices for MC prediction.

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

In the original simulation, 469 of the 10,000 predictive draws met both
criteria (4.69%). MC prediction stopped trial 211 at 200. With exact
prediction, the trial continued and first met both success criteria at
700. The same participants therefore contributed a type I error to
`adaptDiag exact` and a futility stop to `adaptDiag MC`.

## From one trial to 20,000

We now hold the true prevalence, sensitivity, and specificity fixed at
0.20, 1, and 0.90, respectively. The participants and their test results
vary from trial to trial. For each trial we apply both prediction
methods to the same sequence of observations.

``` r

table(MC = mc_success, Exact = exact_success)
#>        Exact
#> MC      FALSE  TRUE
#>   FALSE 18838     3
#>   TRUE      1  1158
```

Of the 20,000 trials, 1,158 succeeded under both rules. A further 3
succeeded only under exact prediction, including trial 211, and 1
succeeded only under MC prediction. The two methods therefore disagreed
in four trials. The net difference was two successes, or 0.010
percentage points.

For a specified rule, let W_i indicate success at any analysis of trial
i. With M independent trials, the estimated probability of success and
its Monte Carlo standard error are

\widehat{\pi} = \frac{1}{M}\sum\_{i=1}^{M} W_i,\qquad
\widehat{\mathrm{SE}}(\widehat{\pi}) =
\sqrt{\frac{\widehat{\pi}(1-\widehat{\pi})}{M}}.

``` r

M <- nrow(trials)
estimate <- mean(exact_success)
mcse <- sqrt(estimate * (1 - estimate) / M)
ci <- binom.test(sum(exact_success), M)$conf.int
```

For exact prediction, the estimate is 5.805% with a Monte Carlo standard
error of 0.165 percentage points. The 95% exact binomial confidence
interval is 5.485% to 6.138%. This uncertainty arises from simulating
M=20{,}000 trials. Increasing `n_trials` reduces it. Increasing `n_mc`
affects only MC prediction within a trial.

## Numerical evaluation across trials

With `evaluation = "simulation"`,
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
calls
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
to generate trials and
[`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
to apply the stopping rules. With `evaluation = "numerical"`, it calls
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
to track the probability of reaching each cumulative table without
having stopped earlier. Both approaches use the same beta-binomial
calculation for exact prediction.

Under fixed true values (p,s,c), the probabilities of a true positive,
false negative, true negative, and false positive for the next
participant are

ps,\quad p(1-s),\quad (1-p)c,\quad (1-p)(1-c).

For example, under the specificity null considered here, these
probabilities are 0.20, 0, 0.72, and 0.08. The numerical calculation
uses these fixed values to describe repeated sampling. The predictive
calculation within each trial uses the posterior distributions given
that trial’s data.

Let a_j(d) be the probability of reaching analysis j with table d and no
earlier stop. Let I_j(d) indicate that the minimum counts and both
posterior success criteria are met. The probability of success is

\pi = \sum\_{j=1}^{11}\sum_d a_j(d)\\I_j(d).

A trial can contribute to this sum only once. After removing successes
at an interim analysis, we remove the probability of stopping for
futility. At an eligible table without success, the conditional
probability of stopping is

F(d) = \begin{cases} \mathbf{1}\\q(d)\<0.05\\ & \text{exact
prediction},\\ P(X\leq 499\mid d) & \text{MC prediction}. \end{cases}

For an ineligible table F(d)=0. With MC prediction, the binomial
probability in F(d) accounts for the variation in the predictive draws
without sampling them.

The probability carried forward from d is a_j(d)\[1-I_j(d)\]\[1-F(d)\].
To obtain the probabilities at the next analysis, we distribute this
probability over the possible outcomes for the next 50 participants
using the four cell probabilities above. The package groups tables by
their number of histology positives and averages over the binomial
distribution of that count.

``` r

# Each entry is the probability of first declaring success at that analysis.
sum(exact$by_look$success)
#> [1] 0.05927491
sum(mc$by_look$success)
#> [1] 0.05926244
```

Under the null, these sums give the type I error rates. Under an
alternative, they give power. The `power` column returned by
[`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
and
[`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
contains this probability in either case. To save computation, the
package can omit very unlikely counts. Here the resulting error in each
probability is bounded by less than 10^{-12}, apart from floating-point
rounding.

With exact prediction, the numerical value of 5.927% lies inside the
simulation interval. The difference from 5.805% is 0.74 Monte Carlo
standard errors. The two calculations evaluate the same stopping rule.
