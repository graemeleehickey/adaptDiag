# Minimum sample size for a one-sided exact binomial test

Calculate the minimum sample size and critical number of successes for a
one-sided exact binomial test against a performance goal.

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

  One-sided significance level in \\(0, 1)\\.

- power:

  Required power in \\(0, 1)\\ under the alternative hypothesis.

- p0:

  Probability of success at the null boundary.

- p1:

  Probability of success under the alternative hypothesis, with \\0 \le
  p_0 \< p_1 \le 1\\.

- max_n:

  Largest sample size to consider.

## Value

A list with two components.

- `successes` is the minimum number of successes required to reject the
  null hypothesis.

- `N` is the smallest sample size attaining the required power.

The function returns an error if no sample size up to `max_n` attains
the required power.

## Details

For \\X \sim \mathrm{Binomial}(n, p)\\, we test \\H_0: p \le p_0\\
against \\H_1: p \> p_0\\. At each sample size, the rejection region is
\\X \ge c\\, where \\c\\ is the smallest integer satisfying \\P\_{p_0}(X
\ge c) \le \alpha\\. Power can decrease when the critical value
increases. The search therefore considers successive sample sizes
starting at 1.

For sensitivity, the sample size is the number of reference-positive
participants. For specificity, it is the number of reference-negative
participants. Dividing the required number of reference positives by the
prevalence gives the expected total enrolment if recruitment continues
until that number is observed. For a fixed total enrolment, power
depends on the distribution of the reference counts, as illustrated
below.

## See also

[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
for simulating adaptive diagnostic trials.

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
