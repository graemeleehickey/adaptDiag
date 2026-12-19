test_that("binom_sample_size returns correct structure", {
  result <- binom_sample_size(alpha = 0.05, power = 0.9, p0 = 0.7, p1 = 0.824)
  expect_type(result, "list")
  expect_named(result, c("successes", "N"))
  expect_true(is.numeric(result$N))
  expect_true(is.numeric(result$successes))
})

test_that("binom_sample_size N is at least as large as successes", {
  result <- binom_sample_size(alpha = 0.05, power = 0.9, p0 = 0.7, p1 = 0.824)
  expect_gte(result$N, result$successes)
})

test_that("binom_sample_size returns known reference values", {
  # Sensitivity example in the help for binom_sample_size().
  result <- binom_sample_size(alpha = 0.05, power = 0.9, p0 = 0.7, p1 = 0.824)
  expect_equal(result$N, 104L)
})

test_that("binom_sample_size errors when p0 >= p1", {
  expect_snapshot(error = TRUE, binom_sample_size(p0 = 0.9, p1 = 0.8))
  expect_snapshot(error = TRUE, binom_sample_size(p0 = 0.8, p1 = 0.8))
})

test_that("binom_sample_size increases N with stricter power", {
  low <- binom_sample_size(alpha = 0.05, power = 0.8, p0 = 0.7, p1 = 0.85)
  high <- binom_sample_size(alpha = 0.05, power = 0.95, p0 = 0.7, p1 = 0.85)
  expect_lt(low$N, high$N)
})

test_that("binom_sample_size increases N with smaller effect size", {
  large_effect <- binom_sample_size(
    alpha = 0.05,
    power = 0.9,
    p0 = 0.7,
    p1 = 0.95
  )
  small_effect <- binom_sample_size(
    alpha = 0.05,
    power = 0.9,
    p0 = 0.7,
    p1 = 0.75
  )
  expect_lt(large_effect$N, small_effect$N)
})

test_that("exact search includes equality and extends beyond a normal approximation", {
  expect_equal(
    binom_sample_size(0.05, 0.90, 0.04, 0.90),
    list(successes = 1, N = 1)
  )
  expect_equal(
    binom_sample_size(0.05, 0.90, 0.05, 0.90),
    list(successes = 1, N = 1)
  )
  expect_equal(
    binom_sample_size(0.01, 0.95, 0.02, 0.96),
    list(successes = 2, N = 3)
  )
  expect_equal(
    binom_sample_size(0.05, 0.90, 0.90, 0.963),
    list(successes = 134, N = 142)
  )
  expect_equal(
    binom_sample_size(0.05, 0.90, 0, 0.5),
    list(successes = 1, N = 4)
  )
  expect_equal(
    binom_sample_size(0.05, 0.90, 0.5, 1),
    list(successes = 5, N = 5)
  )
  expect_error(binom_sample_size(0.01, 0.95, 0.02, 0.96, max_n = 2), "max_n")
})

test_that("sample size and critical count agree with independent enumeration", {
  for (settings in list(
    c(0.05, 0.90, 0.70, 0.824),
    c(0.025, 0.80, 0.90, 0.945),
    c(0.10, 0.90, 0.38, 0.58)
  )) {
    alpha <- settings[1]
    power <- settings[2]
    p0 <- settings[3]
    p1 <- settings[4]
    ans <- binom_sample_size(alpha, power, p0, p1)
    for (n in seq_len(ans$N)) {
      null <- cumsum(dbinom(n:0, n, p0))
      rejected <- which(null <= alpha)
      test_power <- sum(dbinom((n:0)[rejected], n, p1))
      if (test_power >= power) break
    }
    expect_equal(ans$N, n)
    expect_equal(ans$successes, min((n:0)[rejected]))
    expect_gte(test_power, power)
  }
})

test_that("binomial inputs must be feasible probabilities and counts", {
  expect_error(binom_sample_size(alpha = 0), "alpha")
  expect_error(binom_sample_size(power = 1), "power")
  expect_error(binom_sample_size(p0 = -0.1), "p0")
  expect_error(binom_sample_size(p1 = NA), "p1")
  expect_error(binom_sample_size(max_n = Inf), "max_n")
})

test_that("rounding at a binomial jump does not exclude equality", {
  p <- seq(0.01, 0.99, by = 0.01)
  n <- vapply(
    p,
    function(v) binom_sample_size(0.05, v, 0.001, v, max_n = 1)$N,
    numeric(1)
  )
  expect_true(all(n == 1))
})
