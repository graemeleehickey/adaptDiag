test_that("numerical calibration respects interleaved partial nulls and thresholds", {
  nulls <- data.frame(
    scenario = c("se20", "sp70", "se60", "sp20"),
    sens_true = c(.8, 1, .8, 1),
    spec_true = c(1, .8, 1, .8),
    prev_true = c(.2, .7, .6, .2)
  )
  cal <- calibrate_threshold(
    nulls,
    c(.97, .7, .97),
    c(8, 16),
    alpha = .25,
    min_pos = 2,
    min_neg = 3,
    fut = .35,
    tol = 0
  )
  z <- cal$results
  expect_identical(cal$evaluation, "numerical")
  expect_null(cal$conf.level)
  expect_null(cal$tail_probability)
  expect_false(any(
    c("seed", "n_trials", "successes", "type1_error_mcse") %in% names(z)
  ))
  expect_equal(z$scenario, rep(nulls$scenario, 2))
  expect_equal(z$candidate, rep(c(.7, .97), each = 4))
  expect_equal(z$prev_true, rep(nulls$prev_true, 2))
  expect_equal(z$type1_error_upper, z$type1_error)
  expect_equal(cal$candidates$pass, c(FALSE, TRUE))
  expect_equal(cal$selected, .97)
  expect_equal(cal$selected_looks, c(8, 16))
  for (i in seq_len(nrow(z))) {
    j <- match(z$scenario[i], nulls$scenario)
    direct <- operating_characteristics(
      nulls$sens_true[j],
      nulls$spec_true[j],
      nulls$prev_true[j],
      succ_sens = z$candidate[i],
      succ_spec = z$candidate[i],
      n_at_looks = c(8, 16),
      min_pos = 2,
      min_neg = 3,
      fut = .35,
      tol = 0
    )
    expect_equal(z$type1_error[i], direct$power)
    expect_equal(z$stop_futility[i], direct$stop_futility)
    expect_equal(z$n_avg[i], direct$n_avg)
  }
  expect_equal(
    cal$candidates$worst_limit,
    c(max(z$type1_error[1:4]), max(z$type1_error[5:8]))
  )
})

test_that("sizing integrates predictive draws and uses each schedule's maximum", {
  alt <- data.frame(sens_true = .2, spec_true = .94, prev_true = c(.5, .1, .5))
  schedules <- list(c(8, 12), c(5, 15, 20))
  size <- function(...) {
    sample_size(
      alt,
      rev(schedules),
      endpoint = "spec",
      spec_pg = .75,
      succ_spec = .9,
      prior_spec = c(.5, 1.5),
      prior_prev = c(3, 2),
      min_pos = 0,
      min_neg = 2,
      fut = .25,
      method = "mc",
      n_mc = 8,
      power = .4,
      ...
    )
  }
  set.seed(17)
  before <- .Random.seed
  fit <- size()
  expect_identical(fit$evaluation, "numerical")
  expect_identical(.Random.seed, before)
  expect_identical(
    fit,
    size(evaluation = "numerical", seed = 67, n_trials = 40, conf.level = .99)
  )
  expect_equal(fit$candidates$max_n, c(12, 20))
  expect_equal(fit$results$power_lower, fit$results$power)
  expect_true(all(fit$results$n_mc == 8))
  expect_false("power_mcse" %in% names(fit$results))
  for (i in seq_along(schedules)) {
    direct <- operating_characteristics(
      .2,
      .94,
      alt$prev_true,
      endpoint = "spec",
      spec_pg = .75,
      succ_spec = .9,
      prior_spec = c(.5, 1.5),
      prior_prev = c(3, 2),
      min_pos = 0,
      min_neg = 2,
      n_at_looks = schedules[[i]],
      fut = .25,
      method = "mc",
      n_mc = 8
    )
    rows <- subset(fit$results, candidate_id == i)
    for (key in names(direct)) {
      expect_equal(rows[[key]], direct[[key]])
    }
    expect_equal(fit$candidates$worst_limit[i], min(direct$power))
  }
})

test_that("selection allows for omitted probability only once", {
  null <- data.frame(sens_true = .8, spec_true = .95, prev_true = .4)
  alt <- transform(null, sens_true = .95)
  looks <- c(8, 16)
  ref <- operating_characteristics(
    .8,
    .95,
    .4,
    endpoint = "sens",
    n_at_looks = looks,
    tol = .1
  )
  expect_gt(ref$truncation_bound, 0)
  upper <- ref$power + ref$truncation_bound
  calibration <- function(alpha) {
    calibrate_threshold(
      null,
      .95,
      looks,
      endpoint = "sens",
      alpha = alpha,
      tol = .1,
      evaluation = "numerical"
    )
  }
  cal <- calibration((upper + ref$power) / 2)
  expect_equal(cal$results$type1_error_upper, upper)
  expect_true(is.na(cal$selected))
  expect_null(cal$selected_looks)
  expect_equal(calibration(upper)$selected, .95)

  lower <- operating_characteristics(
    .95,
    .95,
    .4,
    endpoint = "sens",
    n_at_looks = looks,
    tol = .1
  )
  sizing <- function(power) {
    sample_size(
      alt,
      looks,
      endpoint = "sens",
      power = power,
      tol = .1,
      evaluation = "numerical"
    )
  }
  expect_equal(sizing(lower$power)$selected, 16)
  expect_true(is.na(sizing(lower$power + lower$truncation_bound / 2)$selected))
})

test_that("numerical sizing checks tied maxima and custom joint prediction", {
  alt <- data.frame(sens_true = .95, spec_true = .95, prev_true = .5)
  stop_early <- function(weight, sens, spec) matrix(0, ncol(sens), ncol(spec))
  fit <- sample_size(
    alt,
    list(c(8, 12), c(6, 12), 12),
    succ_sens = .7,
    succ_spec = .75,
    prior_sens = c(2, 1),
    fut = .1,
    power = .1,
    min_pos = 0,
    joint_prediction = stop_early,
    evaluation = "numerical"
  )
  expect_equal(fit$results$candidate_id, 1:3)
  expect_true(all(fit$candidates$pass))
  expect_equal(fit$results$n_avg, c(8, 6, 12))
  expect_equal(fit$selected_looks, c(8, 12))
  expect_equal(fit$results$prior_sens[[1]], c(2, 1))
  expect_equal(fit$results$truncation_bound[3], 0)
})

test_that("both searches default to numerical evaluation with exact prediction", {
  null <- data.frame(sens_true = .8, spec_true = 1, prev_true = .2)
  alt <- transform(null, sens_true = .9)
  looks <- c(8, 16)
  set.seed(18)
  before <- .Random.seed
  cal <- calibrate_threshold(null, .95, looks, fut = .1)
  size <- sample_size(alt, looks, fut = .1)
  expect_identical(.Random.seed, before)
  expect_identical(
    cal,
    calibrate_threshold(
      null,
      .95,
      looks,
      fut = .1,
      evaluation = "numerical",
      method = "exact"
    )
  )
  expect_identical(
    size,
    sample_size(
      alt,
      looks,
      fut = .1,
      evaluation = "numerical",
      method = "exact"
    )
  )
})

test_that("simulation settings alone warn and leave the default search unchanged", {
  null <- data.frame(sens_true = .8, spec_true = 1, prev_true = .2)
  alt <- transform(null, sens_true = .9)
  expect_warning(
    cal <- calibrate_threshold(
      null,
      .95,
      10,
      seed = 23,
      n_trials = 1000,
      conf.level = .95,
      ncores = 2
    ),
    'seed, n_trials, conf.level, ncores.*evaluation = "simulation"'
  )
  expect_identical(cal, calibrate_threshold(null, .95, 10))
  expect_warning(
    size <- sample_size(alt, 10, seed = 29),
    'seed.*evaluation = "simulation"'
  )
  expect_identical(size, sample_size(alt, 10))
})

test_that("searches validate the scenarios and arguments for each evaluation", {
  null <- data.frame(sens_true = .8, spec_true = 1, prev_true = .2)
  alt <- transform(null, sens_true = .9)
  cal <- function(...) {
    calibrate_threshold(null, .95, 10, evaluation = "numerical", ...)
  }
  expect_error(
    calibrate_threshold(null, .95, 10, evaluation = "simulation"),
    "seed"
  )
  expect_error(sample_size(alt, 10, evaluation = "simulation"), "seed")
  expect_error(
    calibrate_threshold(alt, .95, 10, evaluation = "numerical"),
    "null"
  )
  expect_error(sample_size(null, 10, evaluation = "numerical"), "alternative")
  expect_error(cal(ncores = 2), "numerical")
  expect_error(cal(tol = 1), "tol")
  expect_error(cal(tol = .1, tol = 0), "unique")
  expect_error(cal(.05), "named")
  expect_error(cal(succ_spec = .5), "named")
  expect_error(cal(details = TRUE), "named")
  expect_error(cal(joint_prediction = 1), "joint_prediction")
  expect_error(sample_size(alt, 10, evaluation = "other"), "arg")
  expect_error(
    sample_size(alt, 10, evaluation = "simulation", seed = 1, tol = .01),
    "named"
  )
})
