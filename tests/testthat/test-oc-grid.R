test_that("numerical grids preserve combinations, schedules, and prevalence order", {
  prevalence <- c(.4, .1, .4)
  looks <- list(12, c(6, 12))
  priors <- list(c(.03, 2.2), c(1, 1))
  grid <- oc_grid(
    c(.7, .87),
    c(.88, .97),
    prevalence,
    looks,
    prior_sens = priors,
    prior_prev = c(11, 3),
    fut = c(0, .2),
    tol = 0
  )
  settings <- expand.grid(
    sens_true = c(.7, .87),
    spec_true = c(.88, .97),
    prev_true = prevalence,
    schedule = 1:2,
    prior = 1:2
  )
  idx <- rep(seq_len(nrow(settings)), each = 2)
  expect_identical(grid$scenario, idx)
  expect_equal(grid$sens_true, settings$sens_true[idx])
  expect_equal(grid$spec_true, settings$spec_true[idx])
  expect_equal(grid$prev_true, settings$prev_true[idx])
  expect_identical(grid$n_at_looks, looks[settings$schedule[idx]])
  expect_identical(grid$prior_sens, priors[settings$prior[idx]])
  expect_equal(grid$fut, rep(c(0, .2), nrow(settings)))
  expect_true(all(grid$method == "exact"))
  expect_false(any(c("seed", "power_mcse", "simulation") %in% names(grid)))
  direct <- do.call(
    rbind,
    lapply(seq_len(nrow(grid)), function(i) {
      operating_characteristics(
        grid$sens_true[i],
        grid$spec_true[i],
        grid$prev_true[i],
        n_at_looks = grid$n_at_looks[[i]],
        prior_sens = grid$prior_sens[[i]],
        prior_prev = c(11, 3),
        fut = grid$fut[i],
        tol = 0
      )
    })
  )
  expect_equal(as.data.frame(grid[names(direct)]), direct, tolerance = 1e-13)
})

test_that("prediction and evaluation are independent in numerical grids", {
  set.seed(65)
  before <- .Random.seed
  grid <- oc_grid(
    .85,
    .95,
    c(.2, .6),
    c(8, 16),
    method = c("exact", "mc"),
    n_mc = 11,
    fut = .35
  )
  expect_identical(.Random.seed, before)
  expect_equal(grid$method, c("exact", "exact", "mc", "mc"))
  expect_equal(grid$n_mc, c(NA, NA, 11, 11))
  direct <- operating_characteristics(
    .85,
    .95,
    c(.2, .6),
    n_at_looks = c(8, 16),
    method = "mc",
    n_mc = 11,
    fut = .35
  )
  expect_equal(as.data.frame(grid[3:4, names(direct)]), direct)
  expect_warning(oc_grid(.85, .95, .2, c(8, 16), n_mc = 11), "n_mc")
  never <- function(weight, sens, spec) matrix(0, ncol(sens), ncol(spec))
  custom <- oc_grid(
    .9,
    .95,
    c(.2, .5),
    c(8, 16),
    joint_prediction = never,
    min_pos = 0,
    fut = .1,
    tol = 0
  )
  expect_equal(custom$n_avg, c(8, 8))
  expect_equal(custom$early_success + custom$stop_futility, c(1, 1))
})

test_that("each numerical scenario has its own reference and error bounds", {
  args <- list(
    sens_true = .82,
    spec_true = .96,
    prev_true = c(.3, .55),
    n_at_looks = c(8, 16, 24),
    endpoint = c("sens", "spec"),
    fut = c(0, .3),
    min_pos = c(2, 5),
    min_neg = c(1, 3)
  )
  grid <- do.call(oc_grid, c(args, tol = .02))
  x <- do.call(compare_rules, c(args, tol = .02))
  expect_identical(x[names(grid)], grid)
  expect_false(any(c("gained", "lost", "power_change_mcse") %in% names(x)))
  expect_true(all(is.na(x$sens_pg[x$endpoint == "spec"])))
  expect_true(all(is.na(x$spec_pg[x$endpoint == "sens"])))
  ref <- rep(c(1, 9, 17, 25), each = 8)
  expect_equal(x$power_change, x$power - x$power[ref])
  expect_equal(x$futility_change, x$stop_futility - x$stop_futility[ref])
  expect_equal(x$n_saved, x$n_avg[ref] - x$n_avg)
  bound <- x$truncation_bound + x$truncation_bound[ref]
  bound[ref] <- 0
  expect_true(any(bound > 0))
  expect_equal(x$change_bound, bound)
  expect_equal(x$n_saved_bound, 24 * bound)

  args$fut <- rev(args$fut)
  y <- do.call(compare_rules, c(args, tol = .02))
  expect_equal(y$n_saved[ref + 1], -x$n_saved[ref + 1])
  expect_equal(y$power_change[ref + 1], -x$power_change[ref + 1])
})

test_that("simulated grids reproduce paired comparisons and legacy results", {
  args <- list(
    sens_true = .85,
    spec_true = .9,
    prev_true = c(.4, .2),
    n_at_looks = c(8, 16),
    fut = c(0, .4),
    min_pos = c(1, 3),
    seed = 46L,
    n_trials = 20,
    method = "mc",
    n_mc = 19
  )
  old <- do.call(sim_grid, args)
  args$evaluation <- "simulation"
  expect_identical(do.call(oc_grid, args), old)
  paired <- do.call(compare_rules, args)
  expect_identical(paired[names(old)], old)
  for (i in 1:2) {
    fit <- multi_trial(
      .85,
      .9,
      args$prev_true[i],
      n_at_looks = c(8, 16),
      seed = 45 + i,
      n_trials = 20,
      method = "mc",
      n_mc = 19
    )
    direct <- compare_rules(fit, c(0, .4), c(1, 3), 0)
    rows <- paired[paired$simulation == i, names(direct)]
    expect_equal(as.data.frame(rows), direct)
    expect_identical(
      compare_rules(fit, c(0, .4), c(1, 3), 0, evaluation = "simulation"),
      direct
    )
  }
})

test_that("grid arguments distinguish a simulation from a numerical design", {
  fit <- multi_trial(.9, .9, .3, n_at_looks = 10, n_trials = 2, seed = 42)
  expect_error(compare_rules(fit, evaluation = "numerical"), "design arguments")
  expect_error(compare_rules(fit, sens_true = .9), "With fit")
  expect_error(compare_rules(fit, n_trials = 3), "With fit")
  expect_error(compare_rules(), "sens_true")
  grid <- function(...) oc_grid(.9, .9, .3, c(5, 10), ...)
  expect_error(grid(seed = 4), "simulation")
  expect_error(grid(n_trials = 2), "simulation")
  expect_error(grid(evaluation = "simulation"), "seed")
  expect_error(
    grid(evaluation = "simulation", seed = 4, tol = 0),
    "multi_trial"
  )
  expect_error(grid(details = TRUE), "details")
  expect_error(grid(.95), "named")
  expect_error(grid(sens_pg = .7, sens_pg = .8), "unique")
  expect_error(grid(succ_sens = numeric()), "succ_sens")
  expect_error(grid(prior_sens = list(c(1, 2), c(1, -1))), "prior_sens")
})
