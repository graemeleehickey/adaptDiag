# adaptDiag (development version)

## Performance

* `multi_trial(method = "exact")` reuses beta-binomial weights and conditional success probabilities across trials with matching counts. Each worker stores up to 64 MiB of numeric values for the duration of the simulation.
* Monte Carlo prediction in `multi_trial()` and `analyse_interim()` uses precomputed success cutoffs when there are enough predictive draws to benefit. The random draws and the inclusive posterior success criterion are unchanged.

## Changes to existing analyses

* `multi_trial()` now runs sequentially by default. Set `ncores` to use multiple workers. Each trial has its own random number stream, and existing parallel workers are unaffected. When updating calls written before version 0.1.1, specify `seed` and `ncores` by name.
* `summarise_trials()` now reports Monte Carlo standard errors for the probability of success, probability of stopping for futility, and mean sample size. The three new columns (`power_mcse`, `stop_futility_mcse`, and `n_avg_mcse`) follow the six original columns. Use column names when combining summaries from different versions.
* `multi_trial()` and `sim_grid()` now use exact prediction by default. Both still simulate trial data. To reproduce earlier simulations, specify `method = "mc"` with the original number of predictive draws (`n_mc`, default 10,000) and seed. Supplying `n_mc` without `method` gives a warning when interim analyses are planned. Changing the prediction method can affect futility decisions near the threshold, so reassess type I error and power if the method changes.

## New features

* `operating_characteristics()` calculates success and futility probabilities and mean enrolment without simulating trials. It accepts a vector of prevalences and supports exact prediction or averaging over Monte Carlo predictive draws. Set `details = TRUE` for results by analysis and add `tol = 0` for success probabilities conditional on every possible final reference count.
* `summary()` applies stopping rules to a `multi_trial()` simulation. Simulations and detailed summaries support `print()`, `tidy()`, `glance()`, and `augment()`. The default data frame from `summarise_trials()` is unchanged.
* `plot()` and `ggplot2::autoplot()` show stopping decisions, enrolment, predictive probabilities, and individual trial trajectories. `estimate_bias()` assesses posterior medians and credible interval coverage at stopping.
* `oc_grid()` evaluates combinations of test accuracy, prevalence, design settings, and stopping rules. `compare_rules()` reports changes in success probability, futility, and mean enrolment relative to the first rule in each scenario. Both use numerical evaluation by default. Set `evaluation = "simulation"` and supply a seed to simulate trials. `sim_grid()` remains available for simulation, and `compare_rules(fit, ...)` still gives paired comparisons on the supplied trials.
* `calibrate_threshold()` searches for a posterior threshold under specified null scenarios. `sample_size()` compares adaptive schedules under specified alternatives. Both now use `operating_characteristics()` by default and account for truncation when checking the type I error and power targets. To retain simulation with simultaneous one-sided binomial limits, set `evaluation = "simulation"` and supply a `seed`. Calls that omit `evaluation` warn if they include simulation settings.
* `analyse_interim()` applies the trial rules to a cumulative diagnostic table. `stopping_boundaries()` tabulates how many correct classifications are required for posterior success at each reference count.

* `multi_trial(method = "exact")` calculates marginal and joint predictive probabilities of success by summing over the future reference counts and the two conditional beta-binomial distributions.
* `summarise_trials()` now accepts `min_neg` for the minimum number of reference negatives. The defaults of `min_pos = 1` and `min_neg = 0` retain the original decision rule, including at the final analysis. Use `details = TRUE` to obtain decision counts and trial-level results at stopping, and `print_table = FALSE` to suppress the printed counts.

## Bug fixes

* A symmetric beta posterior now gives a probability of exactly 0.5 above a performance goal of 0.5. This prevents rounding from turning a tie at the success threshold into a failure.
* Parallel simulations now use the main R session's library paths, so the workers can find the same package version when several versions are installed.
* `binom_sample_size()` now checks successive sample sizes starting at 1 and accepts power equal to the target. It returns an error if the required power is not attained by `max_n`.
* `multi_trial()` now uses the specified defaults for performance goals, success thresholds, and priors. It checks the probabilities, prior parameters, and sample sizes before simulation. A single trial can now be simulated, and parallel simulations no longer produce a warning about the progress bar.

## Documentation

* Both vignettes illustrate numerical calibration and sizing and compare the operating characteristics with simulations. The sensitivity example also uses conditional crossing probabilities to bound type I error across all prevalences.
* Both vignettes show the analysis code alongside the results and use saved calculations by default. To repeat the calculations, set `refresh: true` under `params` in the vignette’s YAML header and knit the R Markdown file.
* The GeneSearch vignette compares `adaptDiag` with the Appendix R code of Broglio et al. (2014) under both partial nulls at 10% and 20% prevalence. It illustrates how the minimum of 35 histology-positive participants affects the timing of decisions and the one-sided type I error rate.
* The GeneSearch vignette uses `multi_trial()` and `summarise_trials()` to assess the design with 60 histology positives and 11 analyses from 200 to 700 participants. It checks simulated power and one-sided type I error under both partial nulls against a numerical calculation in R. The design meets the targets at 20% prevalence but misses them at 15% and 30%. Refreshing the vignette no longer requires a C++ compiler.
* The fixed sample size examples account for random reference counts. The separate sensitivity-only example assesses a six-analysis design with a maximum of 1,000 participants and a minimum of 35 reference positives.
* The help for `multi_trial()` distinguishes the default Beta(0.1, 0.1) prior from the Jeffreys prior, Beta(0.5, 0.5), and corrects the presentation of the posterior distributions and credible intervals.

# adaptDiag 0.1.1

* `binom_sample_size()`: fixed the normal approximation used to initialise the sample size search. The previous formula used only $p_1$ in the variance term; the correct Chow et al. (2017) formula uses $z_\alpha\sqrt{p_0(1-p_0)} + z_\beta\sqrt{p_1(1-p_1)}$. The exact discrete search result is unchanged, but the approximation now matches the cited reference.
* `multi_trial()`: improved documentation for `prior_sens`, `prior_spec`, and `prior_prev` to explain that `c(0.1, 0.1)` is a U-shaped prior that places most mass near 0 and 1, and that `c(1, 1)` (uniform) or an informative prior from pilot data may be more appropriate.
* `multi_trial()`: added a `seed` argument for reproducible simulations (#5). Reproducibility is implemented via `doRNG::%dorng%`, which correctly handles RNG stream splitting across all parallel backends.
* `multi_trial()` now uses a single `foreach` + `doRNG::%dorng%` dispatch path for all platforms, replacing the previous platform-specific branches (`pbmcapply::pbmclapply` on Unix, `foreach::%dopar%` on Windows). This fixes a latent Windows bug and simplifies the implementation. `pbmcapply` has been removed as a dependency and `doRNG` added.
* Fixed an error in `multi_trial()` that occurred at early interim looks with low prevalence, when zero observations fell into a cell of the 2×2 contingency table (#5).

# adaptDiag 0.1.0

* First package release to CRAN.
