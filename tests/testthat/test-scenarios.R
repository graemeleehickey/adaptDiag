test_that("paired contrasts reflect concordance and the first reference rule", {
  x <- multi_trial(
    .9,
    .95,
    1,
    n_at_looks = c(5, 10, 15),
    n_trials = 4,
    method = "exact",
    seed = 19
  )
  x$sims$pp_spec <- 1
  x$sims$pp_sens <- c(1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 0, 1)
  x$sims$ppp_succ_both <- c(0, 0, NA, 0, 0, NA, 1, 0, NA, 1, 1, NA)
  s <- compare_rules(x, fut = c(0, .05), min_pos = c(1, 10))
  expect_equal(s$power[1:2], c(.75, .5))
  expect_equal(s$n_saved[2], 2.5)
  expect_equal(s$n_saved_mcse[2], sd(c(0, 5, 5, 0)) / 2)
  expect_equal(s$power_change[2], -.25)
  expect_equal(s$power_change_mcse[2], .25)
  expect_equal(s$futility_change_mcse[2], sd(c(0, 1, 1, 0)) / 2)
  expect_equal(s$lost[2], 1)
  expect_equal(s$gained[2], 0)
  expect_equal(s$min_pos, c(1, 1, 10, 10))
  reversed <- compare_rules(x, fut = c(.05, 0))
  expect_equal(reversed$gained[2], 1)
  expect_equal(reversed$n_saved[2], -2.5)
  expect_equal(reversed$power_change_mcse[2], s$power_change_mcse[2])
  expect_error(compare_rules(x, fut = numeric()), "non-empty")
  expect_error(compare_rules(x, fut = c(.05, 2)), "fut")
})

test_that("grids record reproducible settings and pair only stopping rules", {
  run <- function() {
    sim_grid(
      c(.7, .8),
      .95,
      c(.2, .4),
      list(5, c(5, 10)),
      n_trials = 3,
      prior_prev = list(c(1, 2), c(2, 1)),
      prior_sens = c(1, 1),
      seed = 40,
      fut = c(0, .1)
    )
  }
  grid <- run()
  expect_equal(nrow(grid), 32)
  expect_true(all(grid$method == "exact"))
  expect_true(all(is.na(grid$n_mc)))
  expect_identical(grid, run())
  expect_equal(grid$seed, rep(40:55, each = 2))
  expect_equal(grid$n_at_looks[[32]], c(5, 10))
  expect_equal(grid$prior_prev[[32]], c(2, 1))
  x <- multi_trial(
    .8,
    .95,
    .4,
    n_at_looks = c(5, 10),
    prior_sens = c(1, 1),
    prior_prev = c(2, 1),
    n_trials = 3,
    method = "exact",
    seed = 55
  )
  expect_equal(grid$power[31:32], compare_rules(x, c(0, .1))$power)
  expect_equal(grid$n_avg[31:32], compare_rules(x, c(0, .1))$n_avg)
  expect_error(sim_grid(.9, .9, .1, 10, seed = 1, foo = 1), "named")
  expect_error(sim_grid(.9, .9, numeric(), 10, seed = 1), "prev_true")
  expect_error(sim_grid(.9, .9, 1:0, 10, seed = .Machine$integer.max), "seed")
})

test_that("grids warn once for n_mc alone and preserve the combinations and seeds", {
  grid <- function(...) {
    sim_grid(
      .85,
      .92,
      c(.2, .4),
      c(5, 10),
      seed = 45,
      n_trials = 5,
      fut = .2,
      ...
    )
  }
  expect_identical(grid(), grid(method = "exact"))
  expect_warning(legacy <- grid(n_mc = c(20, 30)), 'n_mc.*method = "mc"')
  expect_identical(legacy, grid(n_mc = c(20, 30), method = "exact"))
  expect_equal(legacy$seed, 45:48)
  expect_true(all(is.na(legacy$n_mc)))
  expect_silent(sim_grid(.85, .92, .2, 10, seed = 45, n_trials = 2, n_mc = 30))

  mixed <- grid(method = c("exact", "mc"), n_mc = 30)
  expect_equal(mixed$method, c("exact", "exact", "mc", "mc"))
  expect_equal(mixed$n_mc, c(NA, NA, 30, 30))
  for (i in seq_len(nrow(mixed))) {
    fit <- multi_trial(
      .85,
      .92,
      mixed$prev_true[i],
      n_at_looks = c(5, 10),
      n_trials = 5,
      seed = mixed$seed[i],
      method = mixed$method[i],
      n_mc = 30
    )
    direct <- summarise_trials(fit, fut = .2, print_table = FALSE)
    expect_equal(mixed$power[i], direct$power)
    expect_equal(mixed$stop_futility[i], direct$stop_futility)
  }
})

test_that("calibration runs both specified partial nulls with candidate-specific futility", {
  nulls <- data.frame(
    scenario = c("se", "sp"),
    sens_true = c(.8, 1),
    spec_true = c(1, .8),
    prev_true = c(.4, .6)
  )
  result <- calibrate_threshold(
    nulls,
    c(.99, .7),
    c(10, 20),
    fut = .45,
    min_neg = 2,
    evaluation = "simulation",
    n_trials = 30,
    seed = 110,
    alpha = .3,
    conf.level = .9
  )
  z <- result$results
  expect_identical(result$evaluation, "simulation")
  expect_equal(z$seed, 110:113)
  expect_equal(z$candidate, c(.7, .7, .99, .99))
  expect_equal(as.character(z$scenario), rep(c("se", "sp"), 2))
  expect_equal(result$tail_probability, .025)
  for (i in 1:4) {
    fit <- multi_trial(
      z$sens_true[i],
      z$spec_true[i],
      z$prev_true[i],
      n_at_looks = c(10, 20),
      succ_sens = z$candidate[i],
      succ_spec = z$candidate[i],
      method = "exact",
      n_trials = 30,
      seed = z$seed[i]
    )
    direct <- summarise_trials(fit, fut = .45, min_neg = 2, print_table = FALSE)
    expect_equal(z$type1_error[i], direct$power)
    expect_equal(z$type1_error_mcse[i], direct$power_mcse)
    expect_equal(z$stop_futility[i], direct$stop_futility)
    upper <- binom.test(
      z$successes[i],
      30,
      alternative = "less",
      conf.level = .975
    )$conf.int[2]
    expect_equal(z$type1_error_upper[i], upper)
  }
  expect_true(any(z$stop_futility > 0))
  worst <- c(max(z$type1_error_upper[1:2]), max(z$type1_error_upper[3:4]))
  expect_equal(result$candidates$worst_limit, worst)
  expect_equal(result$selected, c(.7, .99)[worst <= .3][1])
})

test_that("adaptive sizing uses the lowest lower limit and checks every schedule", {
  alt <- data.frame(
    sens_true = c(.91, .95),
    spec_true = .97,
    prev_true = c(.2, .4)
  )
  z <- sample_size(
    alt,
    list(c(12, 24, 36), c(12, 24)),
    evaluation = "simulation",
    seed = 15,
    method = "mc",
    n_mc = 100,
    fut = .1,
    min_pos = 2,
    n_trials = 20,
    power = .25
  )
  rows <- z$results
  expect_identical(z$evaluation, "simulation")
  expect_equal(rows$max_n, c(24, 24, 36, 36))
  expect_equal(rows$seed, 15:18)
  for (i in 1:4) {
    lower <- binom.test(
      rows$successes[i],
      20,
      alternative = "greater",
      conf.level = 1 - .05 / 4
    )$conf.int[1]
    expect_equal(rows$power_lower[i], lower)
    fit <- multi_trial(
      rows$sens_true[i],
      .97,
      rows$prev_true[i],
      n_at_looks = rows$n_at_looks[[i]],
      method = "mc",
      n_trials = 20,
      seed = rows$seed[i],
      n_mc = 100
    )
    direct <- summarise_trials(fit, min_pos = 2, fut = .1, print_table = FALSE)
    expect_equal(rows$n_avg[i], direct$n_avg)
    expect_equal(rows$power[i], direct$power)
  }
  worst <- c(min(rows$power_lower[1:2]), min(rows$power_lower[3:4]))
  expect_equal(z$candidates$worst_limit, worst)
  expect_equal(z$selected, c(24, 36)[worst >= .25][1])
})

test_that("extreme counts and no qualifying design are handled without extrapolation", {
  null <- data.frame(sens_true = 0, spec_true = 1, prev_true = 1)
  alt <- data.frame(sens_true = 1, spec_true = 1, prev_true = 1)
  cal <- calibrate_threshold(
    null,
    c(0, .9, .99),
    c(5, 10),
    endpoint = "sens",
    alpha = .25,
    evaluation = "simulation",
    n_trials = 20,
    seed = 5
  )
  expect_equal(cal$results$type1_error, c(1, 0, 0))
  expect_equal(cal$results$type1_error_upper[1], 1)
  expect_equal(cal$selected, .9)
  size <- sample_size(
    alt,
    list(c(5, 10), c(5, 10, 15)),
    endpoint = "sens",
    min_pos = 12,
    power = .8,
    succ_sens = 0,
    evaluation = "simulation",
    n_trials = 20,
    seed = 8
  )
  expect_equal(size$results$power, c(0, 1))
  expect_equal(size$results$power_lower[1], 0)
  expect_equal(size$selected, 15)
  small <- sample_size(
    alt,
    10,
    evaluation = "simulation",
    seed = 1,
    n_trials = 1
  )
  expect_true(is.na(small$selected))
  expect_null(small$selected_looks)
  expect_true(is.na(
    calibrate_threshold(
      null,
      .98,
      10,
      evaluation = "simulation",
      seed = 4,
      n_trials = 1
    )$selected
  ))
  sp <- transform(alt, prev_true = 0)
  expect_equal(
    sample_size(
      sp,
      10,
      endpoint = "spec",
      min_pos = 0,
      evaluation = "simulation",
      seed = 21,
      succ_spec = 0,
      n_trials = 30
    )$selected,
    10
  )
  expect_error(calibrate_threshold(alt, .9, 10), "null")
  expect_error(calibrate_threshold(null, c(.9, NA), 10), "thresholds")
  expect_error(sample_size(null, 10), "alternative")
  tie <- sample_size(
    alt,
    list(c(5, 10), c(3, 10)),
    evaluation = "simulation",
    seed = 1,
    endpoint = "sens",
    n_trials = 20,
    power = .8,
    succ_sens = 0
  )
  expect_equal(tie$selected_looks, c(5, 10))
  expect_equal(tie$results$candidate_id, 1:2)
  expect_error(sample_size(alt, list()), "schedules")
  expect_error(sample_size(alt[0, ], 10), "data frame")
  expect_error(sample_size(alt, c(10, 5)), "increasing")
  expect_error(
    sample_size(alt, 10, evaluation = "simulation", seed = 1, conf.level = 1),
    "conf.level"
  )
  expect_error(
    sample_size(alt, 10, evaluation = "simulation", seed = 1, extra = 1),
    "named"
  )
})

test_that("search inputs cannot silently change the intended scenarios", {
  null <- data.frame(sens_true = 0.8, spec_true = 1, prev_true = 0.2)
  expect_error(
    calibrate_threshold(null, numeric(), 10),
    "non-empty vector"
  )
  expect_error(
    calibrate_threshold(
      null,
      0.99,
      10,
      evaluation = "simulation",
      seed = 1,
      succ_sens = 0.9
    ),
    "Only priors"
  )
  nulls <- rbind(null, transform(null, prev_true = 0.4))
  nulls$scenario <- "same label"
  expect_error(
    calibrate_threshold(nulls, 0.99, 10),
    "unique scenario"
  )
  nulls$scenario <- c("first", "second")
  nulls$prev_true[2] <- NA_real_
  expect_error(calibrate_threshold(nulls, 0.99, 10), "prev_true")
})
