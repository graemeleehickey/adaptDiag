# Plot diagnostic trial decisions and probabilities

Plot diagnostic trial decisions and probabilities

## Usage

``` r
# S3 method for class 'adapt_diag_sim'
plot(x, type = "stopping", trial = 1, ...)

# S3 method for class 'adapt_diag_summary'
plot(x, type = "stopping", trial = 1, ...)

# S3 method for class 'adapt_diag_sim'
autoplot(object, type = "stopping", trial = 1, ...)

# S3 method for class 'adapt_diag_summary'
autoplot(object, type = "stopping", trial = 1, ...)
```

## Arguments

- x, object:

  A simulation or its detailed summary.

- type:

  Choose `"stopping"` for the probability of each decision by look,
  `"sample_size"` for enrolment at stopping, `"prediction"` for
  predictive probabilities at interim analyses, or `"trajectory"` for
  one trial's posterior probabilities.

- trial:

  Trial number for a trajectory.

- ...:

  For a simulation, stopping rules passed to
  [`summary()`](https://rdrr.io/r/base/summary.html). For a detailed
  summary the stored rules are used.

## Value

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws a base R
graphic and returns the plotted data invisibly. With ggplot2 installed,
[`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a customisable ggplot.

## Details

All plots exclude looks after stopping. Stopping proportions use all
simulated trials as the denominator. Predictive probabilities are shown
for trials that reached each interim analysis. The prediction plot
includes looks at which the reference counts are insufficient and shows
the futility threshold as a dashed line. A prediction is not available
at the final look. Trajectory plots show the posterior probability of
exceeding each selected performance goal, with the corresponding
threshold in the same colour.

## Examples

``` r
fit <- multi_trial(0.9, 0.95, 0.2, n_at_looks = c(50, 75, 100),
                   n_trials = 50, method = "exact", seed = 42)
result <- summary(fit, min_pos = 5, fut = 0.05)
plot(result)

plot(result, type = "sample_size")

plot(result, type = "prediction")

plot(result, type = "trajectory", trial = 1)

if (requireNamespace("ggplot2", quietly = TRUE)) ggplot2::autoplot(result)
```
