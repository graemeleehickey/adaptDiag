# Package index

## Operating characteristics

Evaluate one design, explore a grid of scenarios, or compare stopping
rules.

- [`operating_characteristics()`](https://graemeleehickey.github.io/adaptDiag/reference/operating_characteristics.md)
  : Numerical operating characteristics of an adaptive diagnostic trial
- [`oc_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/oc_grid.md)
  : Evaluate a grid of diagnostic trial scenarios
- [`compare_rules()`](https://graemeleehickey.github.io/adaptDiag/reference/compare_rules.md)
  : Compare stopping rules for a diagnostic trial

## Simulation

Simulate diagnostic trials and summarise their operating
characteristics.

- [`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
  : Simulate Bayesian adaptive diagnostic trials
- [`summarise_trials()`](https://graemeleehickey.github.io/adaptDiag/reference/summarise_trials.md)
  : Summarise operating characteristics and stopping decisions
- [`sim_grid()`](https://graemeleehickey.github.io/adaptDiag/reference/sim_grid.md)
  : Simulate a grid of diagnostic trial scenarios

## Reporting results

Inspect trial decisions, plot the results, and assess estimation at
stopping.

- [`tidy()`](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md)
  [`glance()`](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md)
  [`augment()`](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md)
  [`print(`*`<adapt_diag_sim>`*`)`](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md)
  [`print(`*`<adapt_diag_summary>`*`)`](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md)
  [`summary(`*`<adapt_diag_sim>`*`)`](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md)
  [`summary(`*`<adapt_diag_summary>`*`)`](https://graemeleehickey.github.io/adaptDiag/reference/trial_methods.md)
  : Inspect simulations and summarise operating characteristics
- [`plot(`*`<adapt_diag_sim>`*`)`](https://graemeleehickey.github.io/adaptDiag/reference/trial_plots.md)
  [`plot(`*`<adapt_diag_summary>`*`)`](https://graemeleehickey.github.io/adaptDiag/reference/trial_plots.md)
  [`autoplot(`*`<adapt_diag_sim>`*`)`](https://graemeleehickey.github.io/adaptDiag/reference/trial_plots.md)
  [`autoplot(`*`<adapt_diag_summary>`*`)`](https://graemeleehickey.github.io/adaptDiag/reference/trial_plots.md)
  : Plot diagnostic trial decisions and probabilities
- [`estimate_bias()`](https://graemeleehickey.github.io/adaptDiag/reference/estimate_bias.md)
  : Bias, root mean squared error, and coverage at stopping

## Design and sample size

Compare adaptive designs numerically or by simulation, or calculate a
fixed sample size for an exact binomial test.

- [`calibrate_threshold()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
  [`sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/calibrate_threshold.md)
  : Search for a posterior threshold or maximum adaptive sample size
- [`binom_sample_size()`](https://graemeleehickey.github.io/adaptDiag/reference/binom_sample_size.md)
  : Minimum sample size for a one-sided exact binomial test

## Interim analysis

Analyse observed results and tabulate the counts required for success.

- [`analyse_interim()`](https://graemeleehickey.github.io/adaptDiag/reference/analyse_interim.md)
  : Analyse a cumulative diagnostic table at one look
- [`stopping_boundaries()`](https://graemeleehickey.github.io/adaptDiag/reference/stopping_boundaries.md)
  : Minimum correct classifications for posterior success
