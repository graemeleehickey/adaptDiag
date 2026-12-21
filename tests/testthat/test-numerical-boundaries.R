test_that("a posterior probability rounded to one cannot establish certainty", {
  final <- function(goal, threshold) {
    analyse_interim(
      100,
      0,
      0,
      0,
      n_max = 100,
      endpoint = "sens",
      sens_pg = goal,
      succ_sens = threshold,
      prior_sens = c(1, 1)
    )
  }
  # The Beta(101, 1) upper tail is 1 - 2^(-101) at 0.5.
  x <- final(.5, 1)
  expect_identical(x$pp_sens, 1)
  expect_equal(x$decision, "no stopping")
  expect_equal(final(.5, 1 - .Machine$double.neg.eps)$decision, "late win")
  expect_equal(final(0, 1)$decision, "late win")
  expect_equal(final(1, 0)$decision, "late win")

  b <- stopping_boundaries(
    100,
    sens_pg = .5,
    spec_pg = 0,
    succ_sens = 1,
    succ_spec = 1,
    prior_sens = c(1, 1)
  )
  expect_true(all(is.na(b$min_correct[b$endpoint == "sens"])))
  expect_true(all(b$min_correct[b$endpoint == "spec"] == 0))

  oc <- operating_characteristics(
    .9,
    .95,
    .2,
    endpoint = "sens",
    sens_pg = .5,
    succ_sens = 1,
    prior_sens = c(1, 1),
    n_at_looks = 700
  )
  expect_equal(oc$power, 0)
})

test_that("prediction and stopping agree at a success threshold of one", {
  # Exercise both direct and precomputed Monte Carlo decisions.
  for (draws in c(0, 3, 2000)) {
    x <- analyse_interim(
      100,
      100,
      0,
      0,
      n_max = 210,
      sens_pg = 0,
      spec_pg = .5,
      succ_sens = 1,
      succ_spec = 1,
      fut = .05,
      method = if (draws == 0) "exact" else "mc",
      n_mc = draws,
      seed = 1917
    )
    expect_equal(x$ppp_succ_sens, 1)
    expect_equal(x$ppp_succ_spec, 0)
    expect_equal(x$ppp_succ_both, 0)
    expect_equal(x$decision, "stop for futility")
  }

  for (method in c("exact", "mc")) {
    fit <- multi_trial(
      1,
      1,
      1,
      endpoint = "sens",
      sens_pg = .5,
      succ_sens = 1,
      n_at_looks = c(100, 110),
      method = method,
      n_trials = 2,
      seed = 4
    )
    sim <- summarise_trials(fit, fut = .05, print_table = FALSE)
    oc <- operating_characteristics(
      1,
      1,
      1,
      endpoint = "sens",
      sens_pg = .5,
      succ_sens = 1,
      n_at_looks = c(100, 110),
      method = method,
      fut = .05
    )
    expect_equal(sim$power, 0)
    expect_equal(sim$stop_futility, 1)
    expect_equal(oc$power, 0)
    expect_equal(oc$stop_futility, 1)
  }
})

test_that("numerical searches accept exact target probabilities despite rounding", {
  # At n = 1, success requires one correctly classified reference positive.
  calibration <- function(alpha) {
    calibrate_threshold(
      data.frame(sens_true = .05, spec_true = .95, prev_true = 1),
      c(.98, .999),
      1,
      endpoint = "sens",
      sens_pg = .05,
      prior_sens = c(1, 1),
      alpha = alpha
    )
  }
  cal <- calibration(.05)
  expect_equal(cal$results$type1_error_upper, c(.05, 0))
  expect_equal(cal$selected, .98)
  expect_equal(calibration(.05 - 1e-12)$selected, .999)

  # The probability of that outcome is 0.9375 * 0.96 = 0.90.
  sizing <- function(power) {
    sample_size(
      data.frame(sens_true = .96, spec_true = .95, prev_true = .9375),
      list(1, 2),
      endpoint = "sens",
      sens_pg = .05,
      succ_sens = .98,
      prior_sens = c(1, 1),
      power = power
    )
  }
  size <- sizing(.9)
  expect_equal(size$results$power_lower[1], .9)
  expect_equal(size$selected, 1)
  expect_equal(sizing(.9 + 1e-12)$selected, 2)
})
