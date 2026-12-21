test_that("multi_trial errors on invalid endpoint", {
  expect_snapshot(
    error = TRUE,
    multi_trial(
      sens_true = 0.9,
      spec_true = 0.95,
      prev_true = 0.1,
      endpoint = "invalid",
      n_at_looks = c(100, 200),
      n_trials = 2,
      ncores = 1
    )
  )
})

test_that("multi_trial errors when sens_pg missing for 'both' endpoint", {
  expect_snapshot(
    error = TRUE,
    multi_trial(
      sens_true = 0.9,
      spec_true = 0.95,
      prev_true = 0.1,
      endpoint = "both",
      sens_pg = NULL,
      spec_pg = 0.8,
      succ_sens = 0.95,
      succ_spec = 0.95,
      n_at_looks = c(100, 200),
      n_trials = 2,
      ncores = 1
    )
  )
})

test_that("multi_trial errors when succ thresholds missing for 'both' endpoint", {
  expect_snapshot(
    error = TRUE,
    multi_trial(
      sens_true = 0.9,
      spec_true = 0.95,
      prev_true = 0.1,
      endpoint = "both",
      sens_pg = 0.8,
      spec_pg = 0.8,
      succ_sens = NULL,
      succ_spec = 0.95,
      n_at_looks = c(100, 200),
      n_trials = 2,
      ncores = 1
    )
  )
})

test_that("multi_trial errors when sens_pg missing for 'sens' endpoint", {
  expect_snapshot(
    error = TRUE,
    multi_trial(
      sens_true = 0.9,
      spec_true = 0.95,
      prev_true = 0.1,
      endpoint = "sens",
      sens_pg = NULL,
      n_at_looks = c(100, 200),
      n_trials = 2,
      ncores = 1
    )
  )
})

test_that("multi_trial errors when spec_pg missing for 'spec' endpoint", {
  expect_snapshot(
    error = TRUE,
    multi_trial(
      sens_true = 0.9,
      spec_true = 0.95,
      prev_true = 0.1,
      endpoint = "spec",
      spec_pg = NULL,
      n_at_looks = c(100, 200),
      n_trials = 2,
      ncores = 1
    )
  )
})

test_that("multi_trial errors when prior arguments are NULL", {
  expect_snapshot(
    error = TRUE,
    multi_trial(
      sens_true = 0.9,
      spec_true = 0.95,
      prev_true = 0.1,
      endpoint = "both",
      sens_pg = 0.8,
      spec_pg = 0.8,
      succ_sens = 0.95,
      succ_spec = 0.95,
      prior_sens = NULL,
      prior_spec = c(1, 1),
      prior_prev = c(1, 1),
      n_at_looks = c(100, 200),
      n_trials = 2,
      ncores = 1
    )
  )
})

test_that("multi_trial warns and corrects when ncores < 1", {
  expect_warning(
    multi_trial(
      sens_true = 0.9,
      spec_true = 0.95,
      prev_true = 0.1,
      endpoint = "both",
      sens_pg = 0.8,
      spec_pg = 0.8,
      prior_sens = c(1, 1),
      prior_spec = c(1, 1),
      prior_prev = c(1, 1),
      succ_sens = 0.95,
      succ_spec = 0.95,
      n_at_looks = c(500),
      n_mc = 100,
      n_trials = 2,
      ncores = 0
    ),
    "Must use at least 1 core"
  )
})

test_that("Monte Carlo prediction is reproducible with a seed", {
  args <- list(
    sens_true = 0.9,
    spec_true = 0.95,
    prev_true = 0.1,
    endpoint = "both",
    sens_pg = 0.8,
    spec_pg = 0.8,
    prior_sens = c(1, 1),
    prior_spec = c(1, 1),
    prior_prev = c(1, 1),
    succ_sens = 0.95,
    succ_spec = 0.95,
    n_at_looks = c(200, 400),
    method = "mc",
    n_mc = 500,
    n_trials = 5,
    seed = 42L,
    ncores = 1
  )
  result1 <- do.call(multi_trial, args)
  result2 <- do.call(multi_trial, args)
  expect_identical(result1$args$method, "mc")
  expect_equal(result1$args$n_mc, 500)
  expect_equal(result1$sims, result2$sims)
})

test_that("the default uses exact prediction even when n_mc is supplied", {
  run <- function(...) {
    multi_trial(
      .84,
      .96,
      .3,
      n_at_looks = c(8, 16, 24),
      n_trials = 8,
      seed = 123,
      ...
    )
  }
  exact <- run(method = "exact")
  default <- run()
  expect_identical(default$args, exact$args)
  expect_identical(default$sims, exact$sims)
  expect_warning(legacy <- run(n_mc = 30), 'n_mc.*method = "mc"')
  expect_identical(legacy$sims, exact$sims)
  expect_null(legacy$args$n_mc)
  mc <- run(method = "mc", n_mc = 30)
  counts <- c("tp", "tn", "fp", "fn")
  expect_identical(mc$sims[counts], default$sims[counts])
  expect_false(identical(mc$sims$ppp_succ_both, default$sims$ppp_succ_both))
})

test_that("omitted arguments take their defaults, even for a single trial", {
  fit <- multi_trial(
    0.9,
    0.95,
    0.2,
    n_at_looks = c(10, 30, 50),
    n_trials = 1,
    seed = 42L
  )
  expect_named(fit, c("sims", "call", "args"))
  expect_equal(fit$args$ncores, 1)
  expect_equal(fit$args$prior_sens, c(0.1, 0.1))
  expect_equal(fit$args$sens_pg, 0.8)
  expect_equal(fit$args$succ_spec, 0.95)
  expect_identical(fit$args$method, "exact")
  expect_null(fit$args$n_mc)
  expect_equal(fit$sims$trial, rep(1L, 3))
  expect_equal(with(fit$sims, tp + tn + fp + fn), fit$sims$n)
  s <- summarise_trials(fit, print_table = FALSE)
  expect_true(all(is.na(s[grep("_mcse$", names(s))])))
})

test_that("look schedules and input ranges are checked before simulation", {
  expect_error(multi_trial(0.9, 0.95, 0.2), "n_at_looks")
  for (looks in list(
    NULL,
    numeric(),
    c(50, 20),
    c(20, 20),
    2.2,
    0,
    -3,
    NA,
    Inf,
    "5",
    matrix(1:2)
  )) {
    expect_error(multi_trial(0.9, 0.95, 0.2, n_at_looks = looks), "n_at_looks")
  }
  expect_error(multi_trial(0.9, 0.95, 1.2, n_at_looks = 1), "prev_true")
  expect_error(multi_trial(0.9, NA, 0.1, n_at_looks = 1), "spec_true")
  expect_error(multi_trial(c(0.8, 0.9), 0.95, 0.1, n_at_looks = 1), "sens_true")
  expect_error(multi_trial(n_at_looks = 1), "True values")
  fit <- function(...) multi_trial(0.9, 0.95, 0.2, n_at_looks = c(2, 3), ...)
  expect_error(fit(sens_pg = Inf), "sens_pg")
  expect_error(fit(spec_pg = -0.1), "spec_pg")
  expect_error(fit(succ_sens = 1.01), "succ_sens")
  expect_error(fit(succ_spec = c(0.9, 0.95)), "succ_spec")
  expect_error(fit(prior_sens = 1), "prior_sens")
  expect_error(fit(prior_spec = c(1, 0)), "prior_spec")
  expect_error(fit(prior_prev = c(1, NA)), "prior_prev")
  expect_error(fit(method = "mc", n_mc = 0), "n_mc")
  expect_error(fit(n_trials = 1.5), "n_trials")
  expect_error(fit(ncores = NA), "ncores")
  expect_error(fit(seed = 2.1), "seed")
  expect_error(fit(method = "invalid"), "arg")
  expect_silent(fit(method = "exact", n_mc = NULL, n_trials = 1))
})

test_that("seeded calls preserve the caller's RNG and unseeded calls advance it", {
  set.seed(325)
  before <- .Random.seed
  fit <- function(seed) {
    multi_trial(0.9, 0.95, 0.2, n_at_looks = 50, n_trials = 2, seed = seed)
  }
  first <- fit(37L)
  expect_identical(.Random.seed, before)
  expect_identical(fit(37L)$sims, first$sims)
  random <- fit(NULL)
  expect_false(identical(.Random.seed, before))
  set.seed(325)
  expect_identical(fit(NULL)$sims, random$sims)
})

test_that("two workers reproduce serial trial streams for both methods", {
  skip_on_cran()
  # Workers must load the same installed package as the main R process.
  skip_if_not(file.exists(system.file(
    "Meta/package.rds",
    package = "adaptDiag"
  )))
  for (method in c("mc", "exact")) {
    run <- function(cores) {
      multi_trial(
        0.8,
        0.9,
        0.2,
        prior_sens = c(0.001, 1.5),
        prior_spec = c(12.25, 0.03),
        prior_prev = c(0.125, 2.75),
        n_at_looks = c(4, 8, 12),
        n_mc = 500,
        n_trials = 20,
        seed = 84L,
        ncores = cores,
        method = method
      )
    }
    serial <- run(1)
    parallel_fit <- run(2)
    expect_identical(parallel_fit$sims, serial$sims)
    expect_identical(
      summarise_trials(parallel_fit, fut = 0.2, print_table = FALSE),
      summarise_trials(serial, fut = 0.2, print_table = FALSE)
    )
  }
})
