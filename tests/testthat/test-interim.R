test_that("observed tables give the same exact analysis as simulation", {
  for (ep in c("sens", "spec", "both")) {
    x <- multi_trial(
      .75,
      .85,
      .45,
      endpoint = ep,
      n_at_looks = c(8, 16),
      prior_prev = c(2, 3),
      prior_sens = c(1, 2),
      prior_spec = c(.5, .8),
      method = "exact",
      n_trials = 8,
      seed = 144
    )
    a <- augment(x, min_pos = 2, min_neg = 3, fut = .25)
    for (i in which(!a$.after_stop)) {
      r <- analyse_interim(
        a$tp[i],
        a$tn[i],
        a$fp[i],
        a$fn[i],
        16,
        endpoint = ep,
        prior_prev = c(2, 3),
        prior_sens = c(1, 2),
        prior_spec = c(.5, .8),
        min_pos = 2,
        min_neg = 3,
        fut = .25
      )
      for (nm in intersect(names(r), names(a))) {
        expect_equal(r[[nm]], a[[nm]][i])
      }
      expect_identical(r$eligible, a$.eligible[i])
      expect_identical(r$decision, a$.decision[i])
    }
  }
})

test_that("observed decisions respect eligibility, final failure, and equality", {
  early <- analyse_interim(
    5,
    5,
    0,
    0,
    20,
    succ_sens = 0,
    succ_spec = 0,
    fut = 1
  )
  expect_equal(early$decision, "early win")
  expect_equal(
    analyse_interim(5, 5, 0, 0, 20, min_pos = 6, fut = 1)$decision,
    "continue"
  )
  final <- analyse_interim(0, 4, 1, 0, 5, min_pos = 1, min_neg = 6)
  expect_true(is.na(final$ppp_succ_both))
  expect_match(final$decision, "insufficient positive and negative")
  expect_equal(
    analyse_interim(
      0,
      4,
      1,
      0,
      5,
      endpoint = "spec",
      min_pos = 0,
      succ_spec = 0
    )$decision,
    "late win"
  )
  expect_equal(analyse_interim(1, 1, 4, 4, 10, fut = 1)$decision, "no stopping")
  expect_equal(
    analyse_interim(1, 1, 4, 4, 12, fut = 1)$decision,
    "stop for futility"
  )
  expect_error(analyse_interim(0, 0, 0, 0, 20), "total")
  expect_error(analyse_interim(5, 6, 0, 0, 10), "total")
  expect_error(analyse_interim(1, 2, -1, 0, 10), "fp")
  expect_error(analyse_interim(1, 2, 0, .1, 10), "fn")
  expect_error(analyse_interim(1, 2, 0, 0, 10, method = "mc", n_mc = 0), "n_mc")
})

test_that("a seeded Monte Carlo interim assessment agrees with exact prediction", {
  set.seed(21)
  before <- .Random.seed
  run <- function() {
    analyse_interim(12, 35, 3, 2, 90, method = "mc", n_mc = 20000, seed = 21)
  }
  observed <- run()
  expect_identical(observed, run())
  expect_identical(.Random.seed, before)
  reference <- analyse_interim(12, 35, 3, 2, 90)
  expect_lt(abs(observed$ppp_succ_both - reference$ppp_succ_both), .025)
})

test_that("posterior boundaries match direct enumeration including an empty group", {
  b <- stopping_boundaries(
    20,
    sens_pg = .7,
    spec_pg = .9,
    prior_sens = c(1, 1),
    prior_spec = c(2, 1),
    succ_sens = .8,
    succ_spec = .95
  )
  expect_equal(nrow(b), 42)
  for (m in 0:20) {
    x <- 0:m
    se <- pbeta(.7, 1 + x, 1 + m - x, lower.tail = FALSE)
    sp <- pbeta(.9, 2 + x, 1 + m - x, lower.tail = FALSE)
    expect_equal(
      b$min_correct[b$n_ref == m],
      c(x[se >= .8][1], x[sp >= .95][1])
    )
  }
  expect_equal(
    stopping_boundaries(2, "sens", succ_sens = 0)$min_correct,
    rep(0, 3)
  )
  expect_true(all(is.na(
    stopping_boundaries(2, "spec", spec_pg = 1)$min_correct
  )))
  expect_error(stopping_boundaries(5, "bad"), "endpoint")
})
