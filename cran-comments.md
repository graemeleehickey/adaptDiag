## Changes since 0.1.1

Version 0.2.0 adds numerical evaluation of adaptive diagnostic trials, threshold calibration, sample size selection, and analysis of interim results. `multi_trial()` now uses exact beta-binomial prediction and runs sequentially by default. Monte Carlo prediction and parallel simulation remain available.

The GeneSearch vignette analyses 80,000 paired trials we simulated using `adaptDiag` and the R code in the Appendix to Broglio et al. (2014). The package includes our simulation results and analysis code. The published Appendix code is not distributed with the package.

## R CMD check results

On macOS Tahoe 26.7.4 (aarch64) with R 4.5.3, `R CMD check --as-cran` reported 0 errors, 0 warnings, and 1 NOTE.

R could not verify the current time when checking for future file timestamps. I checked all files in the source archive against the time returned by the CRAN server. None had a future timestamp.

## Reverse dependencies

There are no reverse dependencies on CRAN.
