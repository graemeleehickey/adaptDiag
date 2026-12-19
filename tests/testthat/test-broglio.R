test_that("exact predictions agree with enumeration of all future tables", {
  # Enumerate all possible reference and index test results for four more
  # participants. Calculate masses directly from beta functions.
  mass <- function(n, a, b) {
    x <- 0:n
    choose(n, x) * beta(a + x, b + n - x) / beta(a, b)
  }
  fits <- multi_trial(
    0.68,
    0.83,
    0.60,
    sens_pg = 0.45,
    spec_pg = 0.75,
    prior_sens = c(0.4, 0.1),
    prior_spec = c(2, 1.5),
    prior_prev = c(0.8, 1.2),
    succ_sens = 0.72,
    succ_spec = 0.55,
    n_at_looks = c(5, 9),
    method = "exact",
    n_trials = 12,
    seed = 451L
  )
  interim <- subset(fits$sims, stage == 1)
  for (i in seq_len(nrow(interim))) {
    x <- interim[i, ]
    p <- mass(4, 0.8 + x$tp + x$fn, 1.2 + x$tn + x$fp)
    expected <- numeric(3)
    for (k in 0:4) {
      se <- mass(k, 0.4 + x$tp, 0.1 + x$fn)
      sp <- mass(4 - k, 2 + x$tn, 1.5 + x$fp)
      for (tp in 0:k) {
        for (tn in 0:(4 - k)) {
          sens <- pbeta(0.45, 0.4 + x$tp + tp, 0.1 + x$fn + k - tp) <= 0.28
          spec <- pbeta(0.75, 2 + x$tn + tn, 1.5 + x$fp + 4 - k - tn) <= 0.45
          prob <- p[k + 1] * se[tp + 1] * sp[tn + 1]
          expected <- expected + prob * c(sens, spec, sens && spec)
        }
      }
    }
    expect_equal(
      c(x$ppp_succ_sens, x$ppp_succ_spec, x$ppp_succ_both),
      expected,
      tolerance = 1e-11
    )
  }
  expect_true(any(
    abs(
      interim$ppp_succ_both -
        interim$ppp_succ_sens * interim$ppp_succ_spec
    ) >
      1e-5
  ))
})

test_that("Monte Carlo and exact prediction agree for the GeneSearch design", {
  simulate <- function(method) {
    multi_trial(
      sens_true = 0.824,
      spec_true = 0.963,
      prev_true = 0.20,
      sens_pg = 0.70,
      spec_pg = 0.90,
      succ_sens = 0.985,
      succ_spec = 0.985,
      n_at_looks = c(200, 700),
      n_trials = 4,
      seed = 3456L,
      method = method,
      n_mc = 20000
    )$sims
  }
  exact <- simulate("exact")
  mc <- simulate("mc")
  counts <- c("tp", "tn", "fp", "fn", "pp_sens", "pp_spec")
  expect_identical(mc[, counts], exact[, counts])
  for (column in c("ppp_succ_sens", "ppp_succ_spec", "ppp_succ_both")) {
    p <- exact[[column]][exact$stage == 1]
    observed <- mc[[column]][mc$stage == 1]
    expect_true(all(
      abs(p - observed) < 6 * sqrt(p * (1 - p) / 20000) + 1 / 20000
    ))
    expect_true(all(is.na(exact[[column]][exact$stage == 2])))
  }
})

test_that("posterior cutoffs include equality and impossible and certain events", {
  expect_equal(required_correct(2, 0.5, 0.5, c(1, 1)), c(0, 1, 1))
  expect_equal(required_correct(2, 0, 1, c(1, 1)), c(0, 0, 0))
  expect_equal(required_correct(2, 1, 1, c(1, 1)), 1:3)
  for (method in c("exact", "mc")) {
    fit <- multi_trial(
      1,
      1,
      0,
      n_at_looks = c(2, 4),
      sens_pg = 0,
      spec_pg = 1,
      n_trials = 1,
      n_mc = 20,
      seed = 11,
      method = method
    )
    expect_equal(unlist(fit$sims[1, 4:6], use.names = FALSE), c(1, 0, 0))
    expect_equal(fit$sims$sens_hat, rep(0.5, 2))
    expect_equal(fit$sims$spec_hat, qbeta(0.5, c(2.1, 4.1), 0.1))
    expect_equal(fit$sims$spec_CrI2.5, qbeta(0.025, c(2.1, 4.1), 0.1))
  }
})
