# All 4^5 ordered trial paths. For a given prefix, normalise the integrated
# likelihoods of its possible completions to calculate predictive success.
enumerate_oc <- function(endpoint, method, fut) {
  paths <- as.matrix(expand.grid(rep(list(1:4), 5)))
  counts <- function(n) {
    prefix <- paths[, seq_len(n), drop = FALSE]
    cbind(
      tp = rowSums(prefix == 1),
      fn = rowSums(prefix == 2),
      tn = rowSums(prefix == 3),
      fp = rowSums(prefix == 4)
    )
  }
  win <- function(x) {
    sens <- pbeta(0.42, 0.4 + x[, 1], 0.7 + x[, 2], lower.tail = FALSE)
    spec <- pbeta(0.52, 1.3 + x[, 3], 0.6 + x[, 4], lower.tail = FALSE)
    (endpoint == "spec" | sens >= 0.73) & (endpoint == "sens" | spec >= 0.71)
  }
  final <- counts(5)
  pos <- final[, 1] + final[, 2]
  prior <- beta(0.8 + pos, 2.1 + 5 - pos) *
    beta(0.4 + final[, 1], 0.7 + final[, 2]) *
    beta(1.3 + final[, 3], 0.6 + final[, 4])
  truth <- 0.37^pos *
    0.63^(5 - pos) *
    0.61^final[, 1] *
    0.39^final[, 2] *
    0.76^final[, 3] *
    0.24^final[, 4]
  open <- rep(1, nrow(paths))
  won <- numeric(nrow(paths))
  events <- lapply(c(2, 4, 5), function(n) {
    x <- counts(n)
    eligible <- x[, 1] + x[, 2] >= 1 & x[, 3] + x[, 4] >= 1
    success <- open * eligible * win(x)
    open <<- open - success
    won <<- won + success
    if (n == 5) {
      return(c(sum(truth * success), 0, sum(truth * open)))
    }
    # The first n outcomes vary fastest in expand.grid().
    prefix <- rep(seq_len(4^n), length.out = nrow(paths))
    q <- (rowsum(prior * win(final), prefix) / rowsum(prior, prefix))[prefix, 1]
    stop_prob <- if (method == "exact") {
      q < fut
    } else {
      Reduce(
        `+`,
        lapply((0:10)[(0:10) / 10 < fut], function(k) dbinom(k, 10, q)),
        init = 0
      )
    }
    stopped <- open * eligible * stop_prob
    open <<- open - stopped
    c(sum(truth * success), sum(truth * stopped), 0)
  })
  list(
    events = do.call(rbind, events),
    conditional = as.vector(rowsum(truth * won, pos) / rowsum(truth, pos))
  )
}

test_that("numerical probabilities agree with enumeration of all ordered paths", {
  for (endpoint in c("both", "sens", "spec")) {
    for (method in c("exact", "mc")) {
      for (fut in c(0, 0.3, 0.31)) {
        ref <- enumerate_oc(endpoint, method, fut)
        oc <- operating_characteristics(
          0.61,
          0.76,
          0.37,
          endpoint = endpoint,
          sens_pg = 0.42,
          spec_pg = 0.52,
          succ_sens = 0.73,
          succ_spec = 0.71,
          prior_sens = c(0.4, 0.7),
          prior_spec = c(1.3, 0.6),
          prior_prev = c(0.8, 2.1),
          n_at_looks = c(2, 4, 5),
          min_pos = 1,
          min_neg = 1,
          fut = fut,
          method = method,
          n_mc = 10L,
          tol = 0,
          details = TRUE
        )
        events <- as.matrix(oc$by_look[, c(
          "success",
          "stop_futility",
          "failure"
        )])
        expect_equal(unname(events), ref$events, tolerance = 1e-11)
        expect_equal(oc$conditional$power, ref$conditional, tolerance = 1e-11)
        expect_equal(oc$summary$n_avg, sum(rowSums(ref$events) * c(2, 4, 5)))
        expect_equal(oc$summary$early_success, sum(ref$events[1:2, 1]))
        expect_equal(oc$summary$power, sum(ref$events[, 1]))
        expect_equal(oc$summary$stop_futility, sum(ref$events[, 2]))
        expect_equal(oc$summary$failure, ref$events[3, 3])
      }
    }
  }
})

test_that("fixed looks, tied posterior thresholds and degenerate strata work", {
  p <- c(0.8, 0, 0.35, 1, 0.8)
  # With a uniform prior a tie at 1/2 passes when at least half are correct.
  oc <- operating_characteristics(
    0.61,
    0,
    p,
    endpoint = "sens",
    sens_pg = 0.5,
    prior_sens = c(1, 1),
    succ_sens = 0.5,
    n_at_looks = 10,
    min_pos = 0,
    min_neg = 2,
    method = "mc",
    n_mc = 0,
    fut = 1,
    details = TRUE,
    tol = 0
  )
  m <- 0:10
  given <- (m <= 8) * pbinom(ceiling(m / 2) - 1, m, 0.61, lower.tail = FALSE)
  expected <- vapply(p, function(x) sum(dbinom(m, 10, x) * given), numeric(1))
  expect_equal(oc$conditional$power, given)
  expect_identical(oc$summary$prev_true, p)
  expect_equal(oc$summary$power, expected)
  expect_equal(oc$by_look$success, expected)
  expect_true(all(oc$summary$n_avg == 10 & oc$summary$early_success == 0))
  expect_true(all(
    oc$summary$stop_futility == 0 & oc$summary$truncation_bound == 0
  ))
})

test_that("minimum counts, success priority and strict futility are respected", {
  run <- function(...) {
    operating_characteristics(
      1,
      1,
      c(0, 1),
      n_at_looks = 1:3,
      min_pos = 0,
      details = TRUE,
      ...
    )
  }
  pass <- run(succ_sens = 0, succ_spec = 0, fut = 1)
  expect_equal(pass$summary$early_success, c(1, 1))
  expect_equal(pass$summary$n_avg, c(1, 1))
  fail <- run(sens_pg = 1, spec_pg = 1, min_neg = 4, fut = 1)
  expect_equal(fail$summary$failure, c(1, 1))
  expect_equal(fail$summary$n_avg, c(3, 3))
  tied <- function(w, a, b) matrix(0.5, ncol(a), ncol(b))
  exact <- run(sens_pg = 1, fut = 0.5, joint_prediction = tied)
  expect_equal(exact$summary$failure, c(1, 1))
  mc <- run(
    sens_pg = 1,
    fut = 0.5,
    method = "mc",
    n_mc = 2,
    joint_prediction = tied
  )
  expect_equal(mc$summary$stop_futility, rep(1 - 0.75^2, 2))
  expect_equal(mc$by_look$stop_futility, rep(c(0.25, 0.1875, 0), 2))
  stop <- run(
    sens_pg = 1,
    fut = 0.51,
    method = "mc",
    n_mc = 2,
    joint_prediction = tied
  )
  expect_equal(stop$summary$stop_futility, rep(1 - 0.25^2, 2))
})

test_that("truncation bounds cover the differences from the full calculation", {
  run <- function(tol) {
    operating_characteristics(
      0.84,
      0.92,
      c(0.1, 0.25),
      n_at_looks = c(8, 15, 25),
      sens_pg = 0.5,
      spec_pg = 0.7,
      succ_sens = 0.75,
      succ_spec = 0.85,
      fut = 0.15,
      min_pos = 2,
      method = "mc",
      n_mc = 30,
      tol = tol,
      details = TRUE
    )
  }
  full <- run(0)
  approx <- run(0.05)
  expect_null(approx$conditional)
  bound <- approx$summary$truncation_bound
  expect_true(all(bound > 0 & bound <= 0.05))
  for (key in c(
    "power",
    "stop_futility",
    "early_success",
    "failure",
    "n_avg"
  )) {
    error <- abs(approx$summary[[key]] - full$summary[[key]])
    expect_true(all(error <= bound * if (key == "n_avg") 25 else 1))
  }
  expect_true(all(with(
    approx$summary,
    abs(power + stop_futility + failure - 1) < 1e-13
  )))
  expect_equal(run(0.05), approx)
})

test_that("invalid designs and oversized arrays are rejected before allocation", {
  run <- function(...) {
    operating_characteristics(0.8, 0.9, 0.2, n_at_looks = c(2, 5), ...)
  }
  for (p in list(NULL, NA_real_, 1:2, numeric(), matrix(0.5))) {
    expect_error(
      operating_characteristics(0.8, 0.9, p, n_at_looks = 1),
      "prev_true"
    )
  }
  expect_error(run(succ_sens = -1), "succ_sens")
  expect_error(run(prior_spec = c(2, 0)), "prior_spec")
  expect_error(run(min_neg = -1), "min_neg")
  expect_error(run(fut = 0.05, method = "mc", n_mc = 0), "n_mc")
  expect_error(run(tol = 1), "tol")
  expect_error(run(tol = -0.1), "tol")
  expect_error(run(details = 1), "details")
  expect_error(run(joint_prediction = 0), "joint_prediction")
  expect_error(run(fut = 0.1, joint_prediction = function(...) 1), "matrix")
  expect_error(
    run(fut = 0.1, joint_prediction = function(...) matrix(NA_real_, 1, 1)),
    "matrix"
  )
  expect_error(
    operating_characteristics(
      0.5,
      0.5,
      0.5,
      n_at_looks = c(10, 500),
      tol = 0,
      fut = 0.1
    ),
    "Too many"
  )
  expect_error(
    operating_characteristics(0.5, 0.5, 0.5, n_at_looks = 1e8),
    "too large"
  )
})

test_that("conditional success probabilities agree with direct beta-binomial sums", {
  for (prior in list(c(0.1, 0.1), c(0.001, 1.5), c(17, 0.04))) {
    k <- 80:0
    m <- 23
    e <- 0:m
    limit <- 0:103 - required_correct(103, 0.65, 0.925, prior)
    observed <- oc_pass(m, k, e, limit, prior)
    reference <- vapply(
      e,
      function(x) {
        extraDistr::pbbinom(
          limit[m + k + 1] - x,
          k,
          prior[2] + x,
          prior[1] + (m - x)
        )
      },
      numeric(length(k))
    )
    expect_lt(max(abs(observed - reference)), 1e-10)
  }
})

test_that("an observed predictive probability equal to fut continues", {
  predict <- analyse_interim(
    2,
    0,
    0,
    0,
    n_max = 10,
    endpoint = "sens",
    prior_sens = c(1, 1),
    sens_pg = 0.7,
    succ_sens = 0.9
  )$ppp_succ_sens
  run <- function(fut) {
    operating_characteristics(
      1,
      1,
      1,
      endpoint = "sens",
      prior_sens = c(1, 1),
      sens_pg = 0.7,
      succ_sens = 0.9,
      n_at_looks = c(2, 10),
      fut = fut
    )
  }
  expect_true(predict > 0 && predict < 1)
  expect_equal(run(predict)$power, 1)
  expect_equal(run(predict + 1e-12)$stop_futility, 1)
})

test_that("Monte Carlo integration follows posterior addition at fractional ties", {
  prior <- c(0.001, 1.5)
  threshold <- pbeta(0.8, (prior[1] + 1) + 3, prior[2], lower.tail = FALSE)
  limit <- 0:4 - required_correct(4, 0.8, threshold, prior)
  ties <- oc_ties(0:4, limit, prior, 0.8, threshold)
  observed <- oc_pass(1, 0:3, 0:1, limit, prior, ties)
  for (e in 0:1) {
    a <- prior[1] + (1 - e)
    b <- prior[2] + e
    reference <- vapply(
      0:3,
      function(k) {
        x <- 0:k
        pass <- pbeta(0.8, a + x, b + (k - x), lower.tail = FALSE) >= threshold
        sum(extraDistr::dbbinom(x, k, a, b)[pass])
      },
      numeric(1)
    )
    expect_equal(observed[, e + 1], reference, tolerance = 1e-12)
  }
})

test_that("symmetric posterior decisions agree for observed and numerical analyses", {
  x <- analyse_interim(
    4,
    0,
    0,
    4,
    n_max = 8,
    endpoint = "sens",
    sens_pg = 0.5,
    succ_sens = 0.5,
    prior_sens = c(1, 1)
  )
  expect_identical(x$pp_sens, 0.5)
  expect_identical(x$decision, "late win")
  expect_identical(required_correct(8, 0.5, 0.5, c(1, 1))[9], 4)
  expect_true(mc_success(1, 1, 6, 3, c(2, 2), c(1, 1), 0.5, 0.5, NULL))
})

test_that("fixed joint designs need no truncation even at large sample sizes", {
  x <- operating_characteristics(
    0.55,
    0.65,
    c(0.25, 0.5),
    n_at_looks = 1000,
    sens_pg = 0.5,
    spec_pg = 0.5,
    succ_sens = 0.5,
    succ_spec = 0.5,
    prior_sens = c(1, 1),
    prior_spec = c(1, 1),
    min_pos = 100,
    min_neg = 200,
    tol = 0,
    details = TRUE
  )
  m <- 0:1000
  conditional <- (m >= 100 & m <= 800) *
    pbinom(floor(m / 2), m, 0.45) *
    pbinom(floor((1000 - m) / 2), 1000 - m, 0.35)
  expect_equal(x$conditional$power, conditional)
  expect_equal(x$summary$power[1], sum(conditional * dbinom(m, 1000, 0.25)))
  expect_equal(x$summary$truncation_bound, c(0, 0))
})
