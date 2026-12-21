test_that("cached probabilities are evaluated once and storage is bounded", {
  cache <- prediction_cache()
  cache$values_left <- 4L
  cache$entries_left <- 2L
  expect_identical(cached_probability(cache, "a", c(.3, .7)), c(.3, .7))
  expect_identical(
    cached_probability(cache, "a", stop("recalculated")),
    c(.3, .7)
  )
  # A vector that would exceed the limit is used without being retained.
  expect_identical(cached_probability(cache, "b", 1:3), 1:3)
  expect_null(cache$b)
  expect_identical(cached_probability(cache, "c", 1), 1)
  expect_identical(cached_probability(cache, "d", 2), 2)
  expect_null(cache$d)
  expect_identical(cache$values_left, 1L)
  expect_identical(cache$entries_left, 0L)
  expect_identical(
    cached_probability(cache, "a", stop("recalculated")),
    c(.3, .7)
  )
  expect_null(prediction_cache()$a)
})

test_that("exact predictions reuse only matching reference and error counts", {
  fit <- multi_trial(
    .7,
    .75,
    .4,
    n_at_looks = c(3, 5, 9),
    prior_sens = c(.001, 1.5),
    prior_spec = c(9.25, .13),
    prior_prev = c(.025, 2.1),
    sens_pg = .4,
    spec_pg = .85,
    succ_sens = .5,
    succ_spec = .7,
    method = "exact",
    n_trials = 2,
    seed = 415
  )
  design <- fit$args
  fresh <- prediction_cutoffs(design)
  stored <- fresh
  stored$cache <- prediction_cache()
  # Change one error count at a time, then the reference count and the look.
  counts <- data.frame(
    tp = c(1, 0, 1, 2, 1, 0, 3),
    tn = c(2, 2, 1, 1, 4, 3, 0),
    fp = c(0, 0, 1, 0, 0, 0, 0),
    fn = c(0, 1, 0, 0, 0, 0, 0)
  )
  n <- rowSums(counts)
  expected <- analyse_counts(counts, n, design, fresh)
  expect_identical(analyse_counts(counts, n, design, stored), expected)
  left <- stored$cache$entries_left
  # Five distinct combinations of look and reference count, plus six
  # distinct error counts within these combinations for each endpoint.
  expect_equal(prediction_cache()$entries_left - left, 5 + 6 + 6)
  expect_identical(analyse_counts(counts, n, design, stored), expected)
  expect_identical(stored$cache$entries_left, left)
  expect_false("cache" %in% names(fit$args))
})

test_that("Monte Carlo cutoffs agree with direct posterior tests at ties", {
  cutoff <- required_correct(10, 0.5, 0.5, c(1, 1))
  # The posterior is symmetric when the total numbers right and wrong match.
  expect_identical(
    mc_success(1, 1, rep(2, 3), 0:2, c(2, 2), c(1, 1), .5, .5, cutoff),
    c(FALSE, TRUE, TRUE)
  )
  # With this prior, (0.001 + 1) + 3 and 0.001 + 4 round differently.
  prior <- c(.001, 1.5)
  posterior <- prior + c(1, 0)
  tie <- pbeta(.8, posterior[1] + 3, posterior[2], lower.tail = FALSE)
  expect_true(mc_success(
    1,
    0,
    3,
    3,
    posterior,
    prior,
    .8,
    tie,
    required_correct(4, .8, tie, prior)
  ))
})

test_that("seeded Monte Carlo prediction retains the direct beta comparisons", {
  # Generate exactly the draws that the observed interim analysis will use.
  check <- function(prior_sens, prior_spec, prior_prev, threshold, draws) {
    set.seed(501)
    pos <- extraDistr::rbbinom(draws, 8, prior_prev[1] + 2, prior_prev[2] + 2)
    neg <- 8 - pos
    se <- prior_sens + 1
    sp <- prior_spec + 1
    tp <- extraDistr::rbbinom(draws, pos, se[1], se[2])
    tn <- extraDistr::rbbinom(draws, neg, sp[1], sp[2])
    a <- pbeta(.5, se[1] + tp, se[2] + (pos - tp), lower.tail = FALSE)
    b <- pbeta(.5, sp[1] + tn, sp[2] + (neg - tn), lower.tail = FALSE)
    # At the midpoint of a symmetric distribution the probability is exactly 1/2.
    a[se[1] + tp == se[2] + (pos - tp)] <- 0.5
    b[sp[1] + tn == sp[2] + (neg - tn)] <- 0.5
    x <- analyse_interim(
      1,
      1,
      1,
      1,
      12,
      prior_sens = prior_sens,
      prior_spec = prior_spec,
      prior_prev = prior_prev,
      sens_pg = .5,
      spec_pg = .5,
      succ_sens = threshold,
      succ_spec = threshold,
      method = "mc",
      n_mc = draws,
      seed = 501
    )
    expect_identical(x$ppp_succ_sens, mean(a >= threshold))
    expect_identical(x$ppp_succ_spec, mean(b >= threshold))
    expect_identical(x$ppp_succ_both, mean(a >= threshold & b >= threshold))
  }
  check(c(1, 1), c(1, 1), c(1, 1), .5, 2000)
  check(c(.001, 1.5), c(10.25, 7.95), c(.04, .03), .71, 2000)
  check(c(1.5, .001), c(.75, 2.75), c(.02, 3.1), .47, 5)
})

test_that("the choice of MC calculation accounts for all simulated trials", {
  design <- list(n_at_looks = c(5, 1000000), method = "mc", n_mc = 10)
  expect_null(prediction_cutoffs(design))
  design$n_at_looks <- 5
  expect_null(prediction_cutoffs(design))

  fit <- multi_trial(
    .8,
    .9,
    .2,
    n_at_looks = c(5, 10),
    n_mc = 10,
    n_trials = 10,
    seed = 985,
    method = "mc"
  )
  expect_null(prediction_cutoffs(fit$args))
  cutoffs <- prediction_cutoffs(fit$args, fit$args$n_trials)
  expect_length(cutoffs$sens, 11L)
  expect_length(cutoffs$spec, 11L)
})
