# Minimum correct classifications for posterior success

Minimum correct classifications for posterior success

## Usage

``` r
stopping_boundaries(
  n_max,
  endpoint = "both",
  sens_pg = 0.8,
  spec_pg = 0.8,
  prior_sens = c(0.1, 0.1),
  prior_spec = c(0.1, 0.1),
  succ_sens = 0.95,
  succ_spec = 0.95
)
```

## Arguments

- n_max:

  Largest reference group size to tabulate, or maximum total recruitment
  to cover every possible reference split.

- endpoint:

  Use `"sens"` for sensitivity, `"spec"` for specificity, or `"both"`
  (the default) for co-primary endpoints. With co-primary endpoints,
  both success criteria must be met at the same analysis.

- sens_pg, spec_pg:

  Performance goals for sensitivity and specificity, each in \\\[0,
  1\]\\. For a single endpoint, the unused goal and success threshold
  are set to 1, giving zero probability of success for that endpoint.

- prior_sens, prior_spec:

  Pairs of positive, finite beta prior shapes for sensitivity and
  specificity, respectively.

- succ_sens, succ_spec:

  Minimum posterior probabilities that sensitivity and specificity
  exceed their respective performance goals. Each threshold lies in
  \\\[0, 1\]\\ and applies at every analysis. A threshold of 0 is always
  met. A threshold of 1 is met only for a goal of 0, even if a posterior
  probability rounds to 1.

## Value

A data frame giving the endpoint, reference count, and smallest number
of correct classifications satisfying the posterior threshold. `NA`
means that success is impossible at that count.

## Details

Each row concerns one endpoint and its own denominator. At total
enrolment \\n\\ with \\m\\ reference positives, use the sensitivity row
at \\m\\ and the specificity row at \\n-m\\. Both thresholds must be met
at the same look for joint success. Apply reference-count minima
separately. These boundaries do not determine predictive futility.

## Examples

``` r
b <- stopping_boundaries(200, sens_pg = 0.70, spec_pg = 0.90,
                         succ_sens = 0.985, succ_spec = 0.985)
subset(b, (endpoint == "sens" & n_ref == 40) | (endpoint == "spec" & n_ref == 160))
#>     endpoint n_ref min_correct
#> 41      sens    40          34
#> 362     spec   160         152
```
