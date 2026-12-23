# adaptDiag 0.2.0

## Changes to existing analyses

* `multi_trial()` now uses exact beta-binomial prediction by default. Trial data are still simulated. The change can affect futility decisions near the threshold. To repeat a simulation from version 0.1.1, set `method = "mc"` and use the original seed and number of predictive draws (`n_mc`, default 10,000). If interim analyses are planned, supplying `n_mc` without `method` gives a warning and retains exact prediction.
* `multi_trial()` now runs sequentially by default. Set `ncores` to run simulations in parallel. For a given seed, results are independent of the number of cores.
* `summarise_trials()` retains the original six columns and appends Monte Carlo standard errors for the probability of success (`power_mcse`), probability of stopping for futility (`stop_futility_mcse`), and mean sample size (`n_avg_mcse`).

## New features

* `operating_characteristics()` calculates power, type I error, stopping probabilities, and mean sample size without simulating trials. It accepts a vector of prevalences and can report stopping probabilities by analysis and the probability of success conditional on the final number of reference positives.
* `oc_grid()` evaluates combinations of test accuracy, prevalence, design settings, and stopping rules. `compare_rules()` reports differences relative to the first rule in each scenario. It also accepts a `multi_trial()` result for paired comparisons on the same simulated trials.
* `calibrate_threshold()` selects the lowest proposed posterior probability threshold that controls type I error under the specified null scenarios. Among the proposed schedules, `sample_size()` selects the smallest maximum enrolment that meets the power target under every specified alternative. Both searches account for numerical truncation and allow for rounding when the calculated limit equals the target.
* `oc_grid()`, `compare_rules()`, `calibrate_threshold()`, and `sample_size()` evaluate designs numerically by default. For simulation, set `evaluation = "simulation"` and supply a seed. `sim_grid()` always simulates trials.
* `summarise_trials()` accepts a minimum number of reference negatives (`min_neg`, default 0). Set `details = TRUE` for decision counts and individual trial results at stopping, or `print_table = FALSE` to suppress the printed counts.
* `summary()` applies stopping rules to simulated trials. New `print()`, `plot()`, `ggplot2::autoplot()`, `tidy()`, `glance()`, and `augment()` methods help inspect simulations and their summaries. `estimate_bias()` assesses bias and credible interval coverage at stopping.
* `analyse_interim()` applies the trial rules to an observed diagnostic table. `stopping_boundaries()` gives the minimum number of correct classifications required for success at each reference count.

## Bug fixes

* `binom_sample_size()` now searches from a sample size of 1 and accepts power equal to the target. The previous search could miss the smallest qualifying sample size. The function gives an error if no sample size up to `max_n` meets the target.
* `multi_trial()` now honours the documented defaults for performance goals, success thresholds, and priors, checks inputs before simulation, and allows `n_trials = 1`.
* Fixed a problem that could cause parallel simulations to fail when more than one version of `adaptDiag` was installed.
* For a symmetric beta posterior, the probability of exceeding 0.5 is now exactly 0.5. Rounding could previously cause a trial to fail the success criterion at this threshold.
* A posterior success threshold of 1 is now met only when the performance goal is 0. Previously, rounding could lead to a declaration of success for a positive goal.

## Documentation

* Each website vignette now has a **Print / Save as PDF** button. Expand any additional code you want to include before printing.
* The GeneSearch vignette compares `adaptDiag` and the Appendix code of Broglio et al. (2014) using 80,000 paired trials under both partial nulls at 10% and 20% prevalence. The package includes the paired outcomes and the R code to analyse them. A second analysis assesses power and type I error at prevalences from 15% to 30% with a minimum of 60 histology positives and the original 11 analyses from 200 to 700 participants.
* The sensitivity vignette illustrates how to bound type I error across all prevalences and assess power with binding futility.
* The technical vignette explains adaptive sample size selection for sensitivity, specificity, or both. It uses a simulated GeneSearch trial to illustrate the Goldilocks stopping rules and compares three ways to evaluate the design.
* Three new vignettes use published examples. The pancreatic cancer vignette compares fixed enrolment, blinded sample size re-estimation, and Bayesian early stopping. The RAPTOR-C19 vignette assesses futility using cumulative diagnostic tables. The Galleri vignette shows how the prior affects the number of false positives allowed for success before and after calibration.
* The vignettes show the analysis code alongside the results and use saved calculations by default. Set `refresh: true` under `params` in the YAML header to rerun the `adaptDiag` calculations when knitting. The paired comparisons use the saved trial outcomes.
* The help for `multi_trial()` distinguishes the default Beta(0.1, 0.1) prior from the Jeffreys prior, Beta(0.5, 0.5).

# adaptDiag 0.1.1

* `binom_sample_size()`: fixed the normal approximation used to initialise the sample size search. The previous formula used only $p_1$ in the variance term; the correct Chow et al. (2017) formula uses $z_\alpha\sqrt{p_0(1-p_0)} + z_\beta\sqrt{p_1(1-p_1)}$. The exact discrete search result is unchanged, but the approximation now matches the cited reference.
* `multi_trial()`: improved documentation for `prior_sens`, `prior_spec`, and `prior_prev` to explain that `c(0.1, 0.1)` is a U-shaped prior that places most mass near 0 and 1, and that `c(1, 1)` (uniform) or an informative prior from pilot data may be more appropriate.
* `multi_trial()`: added a `seed` argument for reproducible simulations (#5). Reproducibility is implemented via `doRNG::%dorng%`, which correctly handles RNG stream splitting across all parallel backends.
* `multi_trial()` now uses a single `foreach` + `doRNG::%dorng%` dispatch path for all platforms, replacing the previous platform-specific branches (`pbmcapply::pbmclapply` on Unix, `foreach::%dopar%` on Windows). This fixes a latent Windows bug and simplifies the implementation. `pbmcapply` has been removed as a dependency and `doRNG` added.
* Fixed an error in `multi_trial()` that occurred at early interim looks with low prevalence, when zero observations fell into a cell of the 2×2 contingency table (#5).

# adaptDiag 0.1.0

* First package release to CRAN.
