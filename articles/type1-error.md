# Calibrating a success threshold for sensitivity

Can a trial with 11 analyses achieve 90% power while keeping the
one-sided type I error below 5%? We first calculate a fixed sample size
benchmark, then screen posterior thresholds for an adaptive design. We
assess the selected threshold on independent simulated trials.

## Fixed sample size benchmark

The test must demonstrate sensitivity above 0.70. We plan for a true
sensitivity of 0.824 under the alternative and a prevalence of 20%. We
assume that all participants have both a reference and an index test
result available at analysis.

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
We allow up to 600 participants in the adaptive example to explore
whether early stopping can reduce mean enrolment while retaining the
target power.

## Specify the adaptive rules

At 100 participants and every 50 thereafter up to 600, apply the
following rules in order.

1.  Require at least 35 reference positives for any decision. A trial
    reaching 600 without them is unsuccessful.
2.  Declare success if the posterior probability that sensitivity
    exceeds 0.70 is at least the chosen threshold.
3.  At an interim look, stop for binding futility if the predictive
    probability of satisfying the success criterion at 600 is below
    0.05.
4.  Otherwise continue to the next look, or declare failure at 600.

The same posterior threshold applies throughout. Specificity is
simulated at 0.963 and does not enter the decision. We use independent
Beta(0.1, 0.1) priors and exact beta-binomial prediction. The trial
outcomes still vary across simulations. The intervals below are
two-sided 95% exact binomial intervals for the simulated probability of
success under each scenario.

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

sensitivity_trial <- function(sensitivity, threshold, trials, seed) {
  fit <- multi_trial(
    sens_true = sensitivity, spec_true = 0.963, prev_true = 0.20,
    endpoint = "sens", sens_pg = 0.70, succ_sens = threshold,
    prior_sens = c(0.1, 0.1), prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1), n_at_looks = seq(100, 600, 50),
    method = "exact", n_trials = trials, seed = seed, ncores = workers
  )
  data.frame(sensitivity, threshold, summarise_design(fit, min_pos = 35))
}
```

## Screen candidate thresholds

For each candidate, simulate 5,000 trials at the null boundary. Use the
same seed for each threshold so the observed test results match across
candidates. Select the lowest threshold whose upper interval limit is
below 5%. These are pointwise intervals. The selection rule is
deliberately conservative, and the screen alone cannot confirm control.

``` r

thresholds <- seq(0.950, 0.995, by = 0.005)
screen <- do.call(rbind, lapply(thresholds, function(threshold) {
  sensitivity_trial(0.70, threshold, trials = 5000L, seed = 1234L)
}))
eligible <- screen$threshold[screen$upper < 0.05]
if (!length(eligible)) stop("No candidate met the screening criterion.")
selected <- min(eligible)
```

| Threshold | Successes | Type I error |     95% interval | Mean N |
|----------:|----------:|-------------:|-----------------:|-------:|
|     0.950 |       788 |       15.76% | 14.76% to 16.80% |  303.8 |
|     0.955 |       707 |       14.14% | 13.19% to 15.14% |  303.7 |
|     0.960 |       646 |       12.92% | 12.00% to 13.88% |  299.7 |
|     0.965 |       577 |       11.54% | 10.67% to 12.46% |  299.5 |
|     0.970 |       516 |       10.32% |  9.49% to 11.20% |  296.5 |
|     0.975 |       437 |        8.74% |   7.97% to 9.56% |  291.8 |
|     0.980 |       378 |        7.56% |   6.84% to 8.33% |  289.1 |
|     0.985 |       307 |        6.14% |   5.49% to 6.84% |  283.6 |
|     0.990 |       229 |        4.58% |   4.02% to 5.20% |  275.8 |
|     0.995 |       124 |        2.48% |   2.07% to 2.95% |  263.2 |

![Pointwise intervals for type I error decrease as the posterior
threshold increases. Only 0.995 has an upper limit below five
percent.](type1-error_files/figure-html/screen-plot-1.png)

The dashed line marks the 5% target. The interval at 0.985 lies above
the target. At 0.990, the point estimate is below 5%, but the interval
includes 5%. Only 0.995 meets the screening criterion. More trials near
the boundary or a finer grid could lead to a less conservative
candidate.

## Confirm the selected threshold and estimate power

Keep the selected threshold fixed. Use fresh seeds for 20,000 null
trials and 10,000 alternative trials.

``` r

confirmation <- sensitivity_trial(0.70, selected, trials = 20000L, seed = 2345L)
power <- sensitivity_trial(0.824, selected, trials = 10000L, seed = 5678L)
```

| Sensitivity | Trials | Success |     95% interval | Futility | Mean N |
|------------:|-------:|--------:|-----------------:|---------:|-------:|
|       0.700 |  20000 |   2.25% |   2.04% to 2.46% |   97.08% |  260.5 |
|       0.824 |  10000 |  77.48% | 76.65% to 78.30% |   18.03% |  345.8 |

At the selected threshold of 0.995, the independent type I error
estimate is 2.25%. This supports control for the null scenario examined.
**Power is only 77.48%**, below the requested 90%. The mean enrolment of
345.8 under the alternative therefore cannot be interpreted as a saving
at equal power.

Before proposing a design, reconsider the maximum sample size, timing of
the first look, and futility threshold. Repeat screening and independent
confirmation across plausible prevalences. If using Monte Carlo
prediction, repeat these steps with the intended `n_mc`. Prediction
noise near 0.05 can change stopping decisions.

## Reproduce the simulations

The tables and figure use saved results from `adaptDiag` 0.1.1.9000. The
simulation chunks above come from the same script that generated the
results. With this package version installed, run
`Rscript data-raw/vignette-sims.R` from the package source directory to
rebuild the results for both vignettes. The file
`vignettes/vignette-sims.rda` contains the scenario summaries, seeds,
generating code, R session information, and checksums of the package R
files. Change `workers` to use fewer cores.
