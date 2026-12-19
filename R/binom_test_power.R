#' @title Minimum sample size for a one-sided exact binomial test
#'
#' @description Find the smallest sample size with the requested power for
#'   testing whether a probability exceeds a performance goal.
#'
#' @param alpha One-sided significance level in (0, 1).
#' @param power Minimum power in (0, 1) under the alternative.
#' @param p0 Probability under the null boundary.
#' @param p1 Probability under the alternative, with \eqn{0 \le p_0 < p_1 \le 1}.
#' @param max_n Largest sample size to consider. Increase this limit if the
#'   target power cannot be reached within the search range.
#'
#' @details For \eqn{X \sim \mathrm{Binomial}(n, p)}, the hypotheses are
#'   \eqn{H_0: p \le p_0} and \eqn{H_1: p > p_0}. At each sample size the test
#'   rejects for \eqn{X \ge c}, where \eqn{c} is the smallest count with
#'   \eqn{P_{p_0}(X \ge c) \le \alpha}. Power can decrease when the critical
#'   count changes, so the search examines sample sizes in increasing order.
#'
#' For sensitivity, the denominator is the number of reference positives.
#' For specificity, it is the number of reference negatives. With random
#' recruitment, dividing the required positive count by prevalence gives the
#' expected recruitment to reach that count. To assess power for a fixed
#' total, average conditional power over the distribution of the denominator.
#'
#' @return A list with \code{successes}, the minimum number of successes for
#'   rejection, and \code{N}, the smallest sample size attaining at least the
#'   requested power. An error is raised if no solution is found by \code{max_n}.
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
#'
#' @importFrom stats qbinom pbinom
#' @export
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
