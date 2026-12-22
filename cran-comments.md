## Changes since 0.1.1

Version 0.2.0 adds numerical evaluation of adaptive diagnostic trials, threshold calibration, sample size selection, and analysis of interim results. `multi_trial()` now uses exact beta-binomial prediction and runs sequentially by default. Monte Carlo prediction and parallel simulation remain available.

The GeneSearch vignette analyses 80,000 paired trials we simulated using `adaptDiag` and the R code in the Appendix to Broglio et al. (2014). The package includes our simulation results and analysis code. The published Appendix code is not distributed with the package.

## R CMD check results

I built `adaptDiag_0.2.0.tar.gz` with R 4.6.2 on macOS Tahoe 26.7.4 (arm64). On the same system, `R CMD check --as-cran` reported 0 errors, 0 warnings, and 0 notes.

Win-builder checked the same archive on Windows Server 2022 (x64) with R-devel (2026-12-21, r91136) and reported 0 errors, 0 warnings, and 1 NOTE.

The NOTE flagged `Broglio`, `et`, and `al` as possible misspellings in `DESCRIPTION`. All three are correct in the citation to Broglio et al. (2014), DOI 10.1080/10543406.2014.888569.

GitHub Actions checks also passed on Ubuntu (R-devel, R-release, and R-oldrel-1), Windows (R-release), and macOS (R-release).

## Reverse dependencies

There are no reverse dependencies on CRAN.
