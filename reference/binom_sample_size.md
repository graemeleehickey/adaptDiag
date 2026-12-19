# Minimum sample size for a one-sided exact binomial test

Find the smallest sample size with the requested power for testing
whether a probability exceeds a performance goal.

## Usage

``` r
binom_sample_size(
  alpha = 0.05,
  power = 0.9,
  p0 = 0.9,
  p1 = 0.95,
  max_n = 1000000L
)
```

## Arguments

- alpha:

  One-sided significance level in (0, 1).

- power:

  Minimum power in (0, 1) under the alternative.

- p0:

  Probability under the null boundary.

- p1:

  Probability under the alternative, with \\0 \le p_0 \< p_1 \le 1\\.

- max_n:

  Largest sample size to consider. Increase this limit if the target
  power cannot be reached within the search range.

## Value

A list with `successes`, the minimum number of successes for rejection,
and `N`, the smallest sample size attaining at least the requested
power. An error is raised if no solution is found by `max_n`.

## Details

For \\X \sim \mathrm{Binomial}(n, p)\\, the hypotheses are \\H_0: p \le
p_0\\ and \\H_1: p \> p_0\\. At each sample size the test rejects for
\\X \ge c\\, where \\c\\ is the smallest count with \\P\_{p_0}(X \ge c)
\le \alpha\\. Power can decrease when the critical count changes, so the
search examines sample sizes in increasing order.

For sensitivity, the denominator is the number of reference positives.
For specificity, it is the number of reference negatives. With random
recruitment, dividing the required positive count by prevalence gives
the expected recruitment to reach that count. To assess power for a
fixed total, average conditional power over the distribution of the
denominator.

## Examples

``` r
# Sensitivity requires 81 true positives among 104 reference positives.
binom_sample_size(alpha = 0.05, power = 0.9, p0 = 0.7, p1 = 0.824)
#> $successes
#> [1] 81
#> 
#> $N
#> [1] 104
#> 

# Specificity requires 134 true negatives among 142 reference negatives.
binom_sample_size(alpha = 0.05, power = 0.9, p0 = 0.9, p1 = 0.963)
#> $successes
#> [1] 134
#> 
#> $N
#> [1] 142
#> 

# Joint power for a fixed total of 520 and prevalence of 0.20.
# The two tests are independent conditional on the reference counts.
pos <- 0:520
neg <- 520 - pos
se <- pbinom(qbinom(0.95, pos, 0.70), pos, 0.824, lower.tail = FALSE)
sp <- pbinom(qbinom(0.95, neg, 0.90), neg, 0.963, lower.tail = FALSE)
sum(dbinom(pos, 520, 0.20) * se * sp)
#> [1] 0.8868671
```
