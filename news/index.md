# Changelog

## adaptDiag (development version)

### Changes to existing analyses

- [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
  now uses one worker unless `ncores` is supplied. Use named `seed` and
  `ncores` arguments when updating calls written before 0.1.1. Each
  trial retains its own random number stream, and simulations leave the
  user’s registered parallel workers unchanged.
- [`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
  adds `power_mcse`, `stop_futility_mcse`, and `n_avg_mcse` after the
  six existing columns. Use column names when combining summaries from
  different versions.
- Monte Carlo prediction remains the default. If you switch to
  `method = "exact"`, repeat threshold calibration and power
  calculations. Removing the simulation error in predictive
  probabilities can change decisions near a futility boundary.

### New features

- `multi_trial(method = "exact")` integrates over future reference
  counts and the two conditional beta-binomial distributions to
  calculate marginal and joint predictive probabilities.
- [`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
  accepts `min_neg` for a minimum number of reference negatives.
  Defaults of `min_pos = 1` and `min_neg = 0` preserve the existing
  rule, including at the final look. Set `details = TRUE` to return
  decision counts and each trial’s stopping row. Set
  `print_table = FALSE` to suppress the printed counts.

### Corrections

- [`binom_sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/binom_sample_size.md)
  accepts power equal to the target and examines every positive sample
  size up to the first solution or `max_n`. It reports a clear error
  when the limit is reached.
- [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
  honours default performance goals, success thresholds, and priors. It
  checks probabilities, prior shapes, counts, and strictly increasing
  analysis sizes before simulation. Single-trial runs now work, and
  parallel runs no longer warn about an unsupported progress bar.
- The sample size examples account for random reference counts. The
  GeneSearch vignette distinguishes the design reported by Broglio et
  al. (2014) from the recalibrated examples. Both new designs use six
  analyses from 250 to 1,000 participants, a posterior threshold of
  0.988, and at least 35 reference positives. The joint design also
  requires 100 reference negatives. The vignettes bound one-sided type I
  error across prevalences, including both partial nulls, and assess
  power at seven prevalences from 15% to 30%.
- The help distinguishes Beta(0.1, 0.1) from the binomial Jeffreys
  prior, Beta(0.5, 0.5), and corrects the rendered posterior equations
  and credible intervals.

## adaptDiag 0.1.1

CRAN release: 2026-06-28

- [`binom_sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/binom_sample_size.md):
  fixed the normal approximation used to initialise the sample size
  search. The previous formula used only p_1 in the variance term; the
  correct Chow et al. (2017) formula uses z\_\alpha\sqrt{p_0(1-p_0)} +
  z\_\beta\sqrt{p_1(1-p_1)}. The exact discrete search result is
  unchanged, but the approximation now matches the cited reference.
- [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md):
  improved documentation for `prior_sens`, `prior_spec`, and
  `prior_prev` to explain that `c(0.1, 0.1)` is a U-shaped prior that
  places most mass near 0 and 1, and that `c(1, 1)` (uniform) or an
  informative prior from pilot data may be more appropriate.
- [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md):
  added a `seed` argument for reproducible simulations
  ([\#5](https://github.com/graemeleehickey/adaptDiag/issues/5)).
  Reproducibility is implemented via `doRNG::%dorng%`, which correctly
  handles RNG stream splitting across all parallel backends.
- [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
  now uses a single `foreach` + `doRNG::%dorng%` dispatch path for all
  platforms, replacing the previous platform-specific branches
  (`pbmcapply::pbmclapply` on Unix, `foreach::%dopar%` on Windows). This
  fixes a latent Windows bug and simplifies the implementation.
  `pbmcapply` has been removed as a dependency and `doRNG` added.
- Fixed an error in
  [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
  that occurred at early interim looks with low prevalence, when zero
  observations fell into a cell of the 2×2 contingency table
  ([\#5](https://github.com/graemeleehickey/adaptDiag/issues/5)).

## adaptDiag 0.1.0

CRAN release: 2021-08-17

- First package release to CRAN.
