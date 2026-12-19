test_that("single endpoints ignore only the other performance goal", {
  for (endpoint in c("sens", "spec")) {
    expect_silent(
      fit <- multi_trial(
        0,
        0,
        0.5,
        endpoint = endpoint,
        n_at_looks = c(100, 200),
        n_trials = 4,
        method = "exact",
        seed = 123
      )
    )
    expect_true(all(fit$sims$ppp_succ_both[fit$sims$stage == 1] == 0))
    expect_silent(s <- summarise_trials(fit, fut = 0.05, print_table = FALSE))
    expect_equal(s$stop_futility, 1)
    expect_equal(s$n_avg, 100)
  }
  expect_warning(
    multi_trial(
      0.9,
      0.95,
      0.2,
      endpoint = "sens",
      spec_pg = 0.8,
      n_at_looks = 100,
      n_trials = 1
    ),
    "spec_pg is being ignored"
  )
  expect_warning(
    multi_trial(
      0.9,
      0.95,
      0.2,
      endpoint = "spec",
      sens_pg = 0.8,
      n_at_looks = 100,
      n_trials = 1
    ),
    "sens_pg is being ignored"
  )
})
