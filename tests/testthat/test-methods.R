test_that("simulation summaries and tidiers agree on stopping rows", {
  x <- multi_trial(
    .85,
    .95,
    .2,
    n_at_looks = c(10, 20, 30),
    method = "exact",
    n_trials = 30,
    seed = 47
  )
  s <- summary(x, min_pos = 2, min_neg = 4, fut = .1)
  expect_s3_class(x, "adapt_diag_sim")
  expect_s3_class(s, "adapt_diag_summary")
  expect_identical(summary(s), s)
  expect_identical(
    s$summary,
    summarise_trials(x, min_pos = 2, min_neg = 4, fut = .1, print_table = FALSE)
  )
  expect_output(print(x), "Planned enrolment")
  expect_output(print(s), "Minimum positives")
  expect_error(summary(s, fut = .5), "Unused arguments")
  g <- glance(s)
  expect_s3_class(g, "tbl_df")
  expect_equal(nrow(g), 1L)
  expect_equal(g$n_at_looks[[1]], c(10, 20, 30))
  expect_equal(g$prior_sens[[1]], c(.1, .1))
  expect_equal(
    g$successes,
    sum(s$trials$decision %in% c("early win", "late win"))
  )
  expect_equal(g$fut, .1)
  expect_equal(g$seed, 47)
  expect_true(is.na(g$n_mc))
  expect_equal(glance(x, min_pos = 2, min_neg = 4, fut = .1), g)
  a <- augment(s)
  expect_equal(nrow(a), nrow(x$sims))
  expect_equal(a$n[a$.stopped], s$trials$n)
  expect_identical(a$.decision[a$.stopped], s$trials$decision)
  expect_equal(a$.after_stop, a$n > s$trials$n[a$trial])
  expect_true(any(a$.after_stop))
  expect_true(all(is.na(a$.eligible[a$.after_stop])))
  expect_true(all(is.na(a$.decision[a$.after_stop])))
  observed <- a[!a$.after_stop, ]
  expect_equal(observed$.eligible, with(observed, tp + fn >= 2 & tn + fp >= 4))
  expect_true(all(observed$.decision[!observed$.stopped] == "continue"))
  expect_identical(augment(x, min_pos = 2, min_neg = 4, fut = .1), a)
  t <- tidy(s, conf.int = TRUE, conf.level = .90)
  expect_equal(t$estimate, unname(unlist(s$summary[1:6])))
  expect_equal(t$std.error[1:3], unname(unlist(s$summary[7:9])))
  expect_equal(
    c(t$conf.low[1], t$conf.high[1]),
    as.numeric(binom.test(g$successes, 30, conf.level = .90)$conf.int)
  )
  expect_equal(
    c(t$conf.low[3], t$conf.high[3]),
    as.numeric(t.test(s$trials$n, conf.level = .9)$conf.int)
  )
  expect_equal(
    t,
    tidy(
      x,
      conf.int = TRUE,
      conf.level = .90,
      min_pos = 2,
      min_neg = 4,
      fut = .1
    )
  )
  expect_error(tidy(s, conf.int = NA), "conf.int")
  expect_error(tidy(s, conf.level = 1), "conf.level")
})

test_that("broom dispatch and one-trial intervals work with saved rules", {
  x <- multi_trial(1, 1, .5, n_at_looks = 10, n_trials = 1)
  s <- summary(x, min_pos = 11)
  expect_true(is.na(glance(x)$seed))
  t <- tidy(s, conf.int = TRUE)
  expect_true(all(is.na(t$std.error)))
  expect_true(all(is.na(t$conf.low[3:6])))
  expect_equal(t$conf.high[1], .975)
  expect_false(augment(s)$.eligible)
  expect_match(augment(s)$.decision, "insufficient")
  skip_if_not_installed("broom")
  expect_identical(broom::tidy(x, min_pos = 11), tidy(s))
  expect_identical(broom::glance(s), glance(s))
  expect_identical(broom::augment(s), augment(s))
})

test_that("bias, RMSE and coverage use the first decision, including futility", {
  x <- multi_trial(
    .7,
    .8,
    .5,
    n_at_looks = c(5, 10),
    n_trials = 2,
    method = "exact",
    seed = 28
  )
  x$sims$pp_sens <- c(.5, 1, .5, .5)
  x$sims$pp_spec <- 1
  x$sims$ppp_succ_both <- c(0, NA, 1, NA)
  x$sims$sens_hat <- c(.9, 1, .7, .6)
  x$sims$sens_CrI2.5 <- c(.8, 0, 0, .5)
  x$sims$sens_CrI97.5 <- c(1, 1, 1, .7)
  b <- estimate_bias(x, min_pos = 0, fut = .05)
  expect_equal(b, estimate_bias(summary(x, min_pos = 0, fut = .05)))
  expect_equal(b$truth, c(.7, .8))
  expect_equal(b$bias[1], .05)
  expect_equal(b$bias_mcse[1], .15)
  expect_equal(b$rmse[1], sqrt(.025))
  expect_equal(b$coverage[1], .5)
  expect_equal(b$coverage_mcse[1], .5)
  expect_error(estimate_bias(data.frame()), "simulation")
})

test_that("base graphics retain only reached looks and normalise by trial count", {
  x <- multi_trial(
    .9,
    .95,
    .5,
    n_at_looks = c(4, 8, 12),
    n_trials = 3,
    method = "exact",
    seed = 214
  )
  x$sims$pp_spec <- 1
  x$sims$pp_sens <- c(1, 1, 1, 0, 0, 0, 0, 0, 0)
  x$sims$ppp_succ_both <- c(0, 0, NA, 1, 0, NA, 1, 1, NA)
  s <- summary(x, min_pos = 0, fut = .05)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  d <- plot(x, min_pos = 0, fut = .05)
  expect_equal(d$value[d$series == "Success"], c(1 / 3, 0, 0))
  expect_equal(d$value[d$series == "Futility"], c(0, 1 / 3, 0))
  expect_equal(sum(d$value), 1)
  expect_equal(plot(s, type = "sample_size")$value, rep(1 / 3, 3))
  expect_equal(plot(s, type = "prediction")$n, c(4, 4, 8, 4, 8))
  expect_equal(plot(s, type = "trajectory", trial = 1)$n, c(4, 4))
  expect_error(plot(s, type = "trajectory", trial = 4), "trial")
  expect_error(plot(s, type = "other"), "type")
  fixed <- multi_trial(
    .9,
    .95,
    .5,
    n_at_looks = 10,
    n_trials = 1,
    seed = 12,
    endpoint = "spec"
  )
  expect_error(plot(fixed, type = "prediction"), "interim")
  expect_equal(plot(fixed, type = "trajectory")$series, "Specificity")
})

test_that("ggplot2 methods use the same values as base graphics", {
  skip_if_not_installed("ggplot2", "3.4.0")
  x <- multi_trial(
    .9,
    .95,
    .5,
    n_at_looks = c(5, 10),
    n_trials = 5,
    method = "exact",
    seed = 23
  )
  s <- summary(x, fut = .05)
  for (type in c("stopping", "sample_size", "prediction", "trajectory")) {
    p <- ggplot2::autoplot(x, type = type, fut = .05)
    expect_true(inherits(p, "ggplot"))
    expect_equal(p$data, ggplot2::autoplot(s, type = type)$data)
    expect_equal(p$data, plot_values(s, type, 1)$data)
    expect_silent(invisible(ggplot2::ggplot_build(p)))
  }
})
