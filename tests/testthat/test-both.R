test_that("the first eligible decision determines the summary and its precision", {
  fit <- multi_trial(
    1,
    1,
    1,
    n_at_looks = c(20, 40, 60),
    n_trials = 4,
    method = "exact",
    seed = 123
  )
  # Trial 1 succeeds exactly at the posterior threshold.
  # Trial 2 stops for futility before a later success.
  # Trial 3 continues at equality with the futility threshold.
  fit$sims$pp_sens <- c(
    0.95,
    0.8,
    0.8,
    0.8,
    0.99,
    1,
    0.8,
    0.8,
    0.95,
    0.8,
    0.8,
    0.8
  )
  fit$sims$pp_spec <- 0.95
  fit$sims$ppp_succ_both <- c(
    0,
    0,
    NA,
    0.04,
    0.9,
    NA,
    0.05,
    0.05,
    NA,
    0.1,
    0.1,
    NA
  )
  result <- summarise_trials(
    fit,
    fut = 0.05,
    details = TRUE,
    print_table = FALSE
  )
  expect_equal(
    result$trials$decision,
    c("early win", "stop for futility", "late win", "no stopping")
  )
  expect_equal(result$trials$n, c(20, 20, 60, 60))
  expect_equal(unname(colSums(result$decisions)), c(2, 0, 2))
  expect_equal(result$summary$power, 0.5)
  expect_equal(result$summary$stop_futility, 0.25)
  expect_equal(result$summary$n_avg, 40)
  expect_equal(result$summary$power_mcse, sqrt(0.25 / 3))
  expect_equal(result$summary$stop_futility_mcse, 0.25)
  expect_equal(result$summary$n_avg_mcse, sd(c(20, 20, 60, 60)) / 2)
  expect_equal(result$summary$sens, mean(fit$sims$sens_hat[c(1, 4, 9, 12)]))
  expect_equal(result$summary$spec, mean(fit$sims$spec_hat[c(1, 4, 9, 12)]))
  expect_output(s <- summarise_trials(fit), "early win")
  expect_equal(s$power, 0.75)
  expect_s3_class(s, "data.frame")
  expect_identical(
    names(s)[1:6],
    c("power", "stop_futility", "n_avg", "sens", "spec", "mean_pos")
  )
})

test_that("reference group minima apply to interim and final decisions", {
  fit <- multi_trial(
    1,
    1,
    0,
    endpoint = "spec",
    n_at_looks = c(50, 100),
    n_trials = 2,
    method = "exact",
    seed = 321
  )
  result <- function(pos, neg) {
    summarise_trials(
      fit,
      min_pos = pos,
      min_neg = neg,
      details = TRUE,
      print_table = FALSE
    )
  }
  expect_equal(result(1, 0)$summary$power, 0)
  expect_equal(result(0, 50)$summary$n_avg, 50)
  expect_equal(result(0, 100)$summary$power, 1)
  expect_equal(result(0, 100)$summary$n_avg, 100)
  expect_match(result(0, 101)$trials$decision, "insufficient negative")
  expect_match(
    result(1, 101)$trials$decision,
    "insufficient positive and negative"
  )
  expect_match(result(1, 0)$trials$decision, "insufficient positive")

  fit <- multi_trial(
    1,
    0.2,
    1,
    endpoint = "spec",
    prior_spec = c(100, 1),
    n_at_looks = 20,
    n_trials = 1,
    seed = 99
  )
  expect_equal(result(1, 0)$summary$power, 1)
  expect_equal(result(1, 1)$summary$power, 0)
})

test_that("malformed results and invalid stopping arguments fail early", {
  fit <- multi_trial(1, 1, 0.5, n_at_looks = 20, n_trials = 2, seed = 33)
  expect_error(summarise_trials(NULL), "multi_trial")
  expect_error(summarise_trials(fit, min_pos = 1.5), "min_pos")
  expect_error(summarise_trials(fit, min_neg = -1), "min_neg")
  expect_error(summarise_trials(fit, fut = 1.1), "fut")
  expect_error(summarise_trials(fit, details = NA), "details")
  expect_error(summarise_trials(fit, print_table = 0), "print_table")
  fit$sims$tp[1] <- 0
  fit$sims$tn[1] <- 0
  expect_error(summarise_trials(fit), "ordered row")
})
