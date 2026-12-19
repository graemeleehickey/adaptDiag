#' @title Minimum sample size for a one-sided exact binomial test
#'
#' @description Calculate the minimum sample size and critical number of successes for a one-sided exact binomial test against a performance goal.
#'
#' @param alpha One-sided significance level in \eqn{(0, 1)}.
#' @param power Required power in \eqn{(0, 1)} under the alternative hypothesis.
#' @param p0 Probability of success at the null boundary.
#' @param p1 Probability of success under the alternative hypothesis, with \eqn{0 \le p_0 < p_1 \le 1}.
#' @param max_n Largest sample size to consider.
#'
#' @details For \eqn{X \sim \mathrm{Binomial}(n, p)}, we test \eqn{H_0: p \le p_0} against \eqn{H_1: p > p_0}. At each sample size, the rejection region is \eqn{X \ge c}, where \eqn{c} is the smallest integer satisfying \eqn{P_{p_0}(X \ge c) \le \alpha}. Power can decrease when the critical value increases. The search therefore considers successive sample sizes starting at 1.
#'
#' For sensitivity, the sample size is the number of reference-positive participants. For specificity, it is the number of reference-negative participants. Dividing the required number of reference positives by the prevalence gives the expected total enrolment if recruitment continues until that number is observed. For a fixed total enrolment, power depends on the distribution of the reference counts, as illustrated below.
#'
#' @return A list with two components.
#'
#' * `successes` is the minimum number of successes required to reject the null hypothesis.
#' * `N` is the smallest sample size attaining the required power.
#'
#' The function returns an error if no sample size up to `max_n` attains the required power.
#'
#' @seealso [multi_trial()] for simulating adaptive diagnostic trials.
#'
#' @importFrom stats pbinom qbinom
#' @export
#'
#' @examples
#' # Sensitivity requires 81 true positives among 104 reference positives.
#' binom_sample_size(alpha = 0.05, power = 0.9, p0 = 0.7, p1 = 0.824)
#'
#' # Specificity requires 134 true negatives among 142 reference negatives.
#' binom_sample_size(alpha = 0.05, power = 0.9, p0 = 0.9, p1 = 0.963)
#'
#' # Joint power for a fixed total of 520 and prevalence of 0.20.
#' # The two tests are independent conditional on the reference counts.
#' pos <- 0:520
#' neg <- 520 - pos
#' se <- pbinom(qbinom(0.95, pos, 0.70), pos, 0.824, lower.tail = FALSE)
#' sp <- pbinom(qbinom(0.95, neg, 0.90), neg, 0.963, lower.tail = FALSE)
#' sum(dbinom(pos, 520, 0.20) * se * sp)
binom_sample_size <- function(
  alpha = 0.05,
  power = 0.9,
  p0 = 0.9,
  p1 = 0.95,
  max_n = 1000000L
) {
  check_probability(alpha, "alpha", open = TRUE)
  check_probability(power, "power", open = TRUE)
  check_probability(p0, "p0")
  check_probability(p1, "p1")
  check_count(max_n, "max_n")
  if (p0 >= p1) {
    stop("p0 must be less than p1")
  }

  # Use short blocks for small designs and bound memory for large searches.
  first <- 1
  block <- 256
  # Allow for rounding at exact equality, relative to the smaller tail.
  tolerance <- 8 * .Machine$double.eps
  max_size <- alpha + tolerance * min(alpha, 1 - alpha)
  min_power <- power - tolerance * min(power, 1 - power)
  while (first <= max_n) {
    last <- min(first + block - 1, max_n)
    n <- seq.int(first, last)
    cutoff <- qbinom(alpha, n, p0, lower.tail = FALSE)
    # Check the size directly because qbinom allows rounding near a jump.
    size <- pbinom(cutoff, n, p0, lower.tail = FALSE)
    cutoff <- cutoff + (size > max_size)
    achieved <- pbinom(cutoff, n, p1, lower.tail = FALSE)
    i <- match(TRUE, achieved >= min_power)
    if (!is.na(i)) {
      return(list(successes = cutoff[i] + 1, N = n[i]))
    }
    first <- last + 1
    block <- min(block * 2, 16384)
  }

  stop("Target power was not reached by max_n = ", max_n, ". Increase max_n.")
}
