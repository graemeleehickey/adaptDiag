# After installation, run Rscript data-raw/vignette-sims.R from the package root.
# The vignettes display code from this script and use the saved summaries.

## ---- crossing
# Maximum number of errors allowed by the posterior criterion at each m.
error_limit <- function(n_max, goal, threshold) {
  vapply(
    0:n_max,
    function(m) {
      errors <- 0:m
      pp <- pbeta(goal, 0.1 + (m - errors), 0.1 + errors, lower.tail = FALSE)
      sum(pp >= threshold) - 1L
    },
    integer(1)
  )
}

# Condition on the final reference count and ignore the other endpoint.
# Without futility, the crossing probability bounds the chance of success.
crossing <- function(looks, goal, threshold, minimum, truth = goal) {
  limit <- error_limit(max(looks), goal, threshold)
  if (max(limit) < 0) {
    return(numeric(max(looks) + 1L))
  }

  # Rows index reference counts and columns index classification errors.
  # Once errors exceed every limit, the path cannot contribute to a crossing.
  e <- 0:max(limit)
  n <- looks[1]
  alive <- outer(0:n, e, function(m, x) dbinom(x, m, 1 - truth))
  hit <- numeric(n + 1L)

  for (look in looks) {
    while (n < look) {
      n <- n + 1L
      w <- (0:n) / n
      # Given m in the group, participant n belongs to it with probability m/n.
      # If so, add one error with probability 1 - truth.
      hit <- (1 - w) * c(hit, 0) + w * c(0, hit)
      shifted <- cbind(0, alive[, seq_len(length(e) - 1L), drop = FALSE])
      added <- truth * alive + (1 - truth) * shifted
      alive <- (1 - w) * rbind(alive, 0) + w * rbind(0, added)
    }
    allowed <- ifelse(0:n >= minimum, limit[1:(n + 1L)], -1L)
    win <- outer(allowed, e, ">=")
    hit <- hit + rowSums(alive * win)
    alive[win] <- 0
  }
  hit
}

## ---- screen
screen_design <- function(looks, threshold) {
  sens <- crossing(looks, 0.70, threshold, minimum = 35)
  spec <- crossing(looks, 0.90, threshold, minimum = 100)
  data.frame(max_n = max(looks), threshold, sens = max(sens), spec = max(spec))
}

candidates <- c(0.985, 0.986, 0.987, 0.988, 0.989, 0.990)
screen <- do.call(
  rbind,
  lapply(c(850, 1000), function(cap) {
    looks <- seq(250, cap, 150)
    do.call(rbind, lapply(candidates, function(t) screen_design(looks, t)))
  })
)
screen$bound <- with(screen, pmax(sens, spec))
passing <- subset(screen, bound <= 0.05)
options_by_cap <- passing[!duplicated(passing$max_n), ]
stopifnot(identical(options_by_cap$max_n, c(850, 1000)))

# Both designs require a sensitivity crossing with at least 35 positives.
# This gives an upper bound on power before applying binding futility.
options_by_cap$power_ceiling <- mapply(
  function(cap, threshold) {
    p <- crossing(
      seq(250, cap, 150),
      0.70,
      threshold,
      minimum = 35,
      truth = 0.824
    )
    sum(dbinom(0:cap, cap, 0.15) * p)
  },
  options_by_cap$max_n,
  options_by_cap$threshold
)
qualify <- subset(options_by_cap, power_ceiling >= 0.90)
stopifnot(nrow(qualify) > 0)
selected <- qualify[1, ]
print(screen)
print(options_by_cap)

## ---- setup-sim
library(adaptDiag)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
workers <- 4L
looks <- seq(250, 1000, 150)
threshold <- 0.988

assess <- function(fit, min_pos, min_neg) {
  out <- summarise_trials(
    fit,
    min_pos = min_pos,
    min_neg = min_neg,
    fut = 0.05,
    details = TRUE,
    print_table = FALSE
  )
  a <- fit$args
  wins <- sum(out$trials$decision %in% c("early win", "late win"))
  ci <- binom.test(wins, a$n_trials)$conf.int
  stopifnot(wins / a$n_trials == out$summary$power)
  data.frame(
    endpoint = a$endpoint,
    sensitivity = a$sens_true,
    specificity = a$spec_true,
    prevalence = a$prev_true,
    threshold = a$succ_sens,
    max_n = max(a$n_at_looks),
    min_pos,
    min_neg,
    seed = a$seed,
    trials = a$n_trials,
    successes = wins,
    lower = ci[1],
    upper = ci[2],
    early = mean(out$trials$decision == "early win"),
    out$summary
  )
}

## ---- check-selection
stopifnot(selected$threshold == threshold, selected$max_n == max(looks))
message("Confirming the sensitivity design")

## ---- sensitivity-design
sensitivity_trial <- function(sensitivity, prevalence, trials, seed) {
  fit <- multi_trial(
    sens_true = sensitivity,
    spec_true = 0.963,
    prev_true = prevalence,
    endpoint = "sens",
    sens_pg = 0.70,
    succ_sens = threshold,
    prior_sens = c(0.1, 0.1),
    prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1),
    n_at_looks = looks,
    method = "exact",
    n_trials = trials,
    seed = seed,
    ncores = workers
  )
  assess(fit, min_pos = 35, min_neg = 0)
}

single <- rbind(
  sensitivity_trial(0.70, 0.20, 20000L, seed = 61001L),
  sensitivity_trial(0.824, 0.20, 20000L, seed = 61002L)
)

## ---- trace-single
print(single)
message("Confirming the joint design")

## ---- joint-design
joint_trial <- function(sensitivity, specificity, prevalence, trials, seed) {
  fit <- multi_trial(
    sens_true = sensitivity,
    spec_true = specificity,
    prev_true = prevalence,
    endpoint = "both",
    sens_pg = 0.70,
    spec_pg = 0.90,
    succ_sens = threshold,
    succ_spec = threshold,
    prior_sens = c(0.1, 0.1),
    prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1),
    n_at_looks = looks,
    method = "exact",
    n_trials = trials,
    seed = seed,
    ncores = workers
  )
  assess(fit, min_pos = 35, min_neg = 100)
}

joint <- rbind(
  joint_trial(0.824, 0.963, 0.20, 20000L, seed = 72001L),
  joint_trial(0.70, 1.00, 0.20, 20000L, seed = 72002L),
  joint_trial(1.00, 0.90, 0.20, 20000L, seed = 72003L),
  joint_trial(0.70, 0.963, 0.20, 10000L, seed = 72004L),
  joint_trial(0.824, 0.90, 0.20, 10000L, seed = 72005L),
  joint_trial(0.70, 0.90, 0.20, 20000L, seed = 72006L)
)

## ---- trace-joint
print(joint)
message("Checking power over the prevalence grid")

## ---- power-grid
# Reuse the primary power result at 20% and simulate the remaining points.
power_grid <- function(primary, simulate, first_seed) {
  prevalence <- seq(0.15, 0.30, by = 0.025)
  grid <- do.call(
    rbind,
    lapply(seq_along(prevalence), function(i) {
      p <- prevalence[i]
      if (p == 0.20) {
        return(primary)
      }
      simulate(
        prevalence = p,
        trials = if (p == 0.15) 20000L else 5000L,
        seed = first_seed + i
      )
    })
  )
  # One-sided exact lower limits, simultaneous across both designs.
  grid$power_lower <- with(
    grid,
    qbeta(0.05 / 14, successes, trials - successes + 1)
  )
  grid
}

## ---- single-grid
single_grid <- power_grid(
  single[2, ],
  function(...) {
    sensitivity_trial(0.824, ...)
  },
  first_seed = 63000L
)

## ---- joint-grid
joint_grid <- power_grid(
  joint[1, ],
  function(...) {
    joint_trial(0.824, 0.963, ...)
  },
  first_seed = 74000L
)

## ---- published-design
# Partial nulls for the design in Broglio et al. (2014, Section 6 and Appendix).
# The other endpoint is perfect, so only two counts vary at each analysis.
# Rows index the number in the null stratum and columns its errors.
published_error <- function(prevalence, sens_null, last_futile = 500L) {
  p <- if (sens_null) prevalence else 1 - prevalence
  goal <- if (sens_null) 0.70 else 0.90
  other <- if (sens_null) 0.90 else 0.70
  limit <- error_limit(700, goal, 0.985)
  other_limit <- error_limit(700, other, 0.985)
  state <- matrix(1, 1, 1)
  success <- futile <- omitted <- 0

  for (n in seq(200, 700, 50)) {
    # Add the new participants to the continuing paths.
    step <- n - (nrow(state) - 1L)
    cells <- which(state > 0, arr.ind = TRUE)
    mass <- state[cells]
    state <- matrix(0, n + 1, n + 1)
    for (k in 0:step) {
      prob <- dbinom(k, step, p) * dbinom(0:k, k, 1 - goal)
      for (j in 0:k) {
        idx <- cells[, 1] + k + (cells[, 2] - 1 + j) * (n + 1)
        state[idx] <- state[idx] + mass * prob[j + 1]
      }
    }
    omitted <- omitted + sum(state[state < 1e-16])
    state[state < 1e-16] <- 0
    for (m in which(rowSums(state) > 0) - 1L) {
      positives <- if (sens_null) m else n - m
      if (positives < 35) {
        next
      }
      e <- which(state[m + 1, ] > 0) - 1L
      win <- e <= limit[m + 1] & other_limit[n - m + 1] >= 0
      success <- success + sum(state[m + 1, e[win] + 1])
      state[m + 1, e[win] + 1] <- 0
      if (n == 700 || all(win)) {
        next
      }

      # k future participants in the null stratum and r in the other.
      # Perfect true performance still allows posterior predictive errors.
      k <- 0:(700 - n)
      r <- 700 - n - k
      weight <- extraDistr::dbbinom(k, 700 - n, 0.1 + m, 0.1 + n - m)
      other_pass <- extraDistr::pbbinom(
        other_limit[n - m + r + 1],
        r,
        0.1,
        0.1 + n - m
      )
      pred <- vapply(
        e[!win],
        function(x) {
          pass <- extraDistr::pbbinom(
            limit[m + k + 1] - x,
            k,
            0.1 + x,
            0.1 + m - x
          )
          sum(weight * pass * other_pass) / sum(weight)
        },
        numeric(1)
      )
      # Appendix code uses <= 500 successes. Section 6 implies <= 499.
      stop_prob <- pbinom(last_futile, 10000, pmin(1, pmax(0, pred)))
      cols <- e[!win] + 1
      stopped <- state[m + 1, cols] * stop_prob
      futile <- futile + sum(stopped)
      state[m + 1, cols] <- state[m + 1, cols] - stopped
    }
  }
  stopifnot(omitted < 1e-10, abs(success + futile + sum(state) - 1) < 1e-9)
  success
}

published <- expand.grid(
  prevalence = c(0.10, 0.20),
  last_futile = c(500L, 499L)
)
published$sens_null <- with(
  published,
  mapply(published_error, prevalence, TRUE, last_futile)
)
published$spec_null <- with(
  published,
  mapply(published_error, prevalence, FALSE, last_futile)
)
print(published)

## ---- save-results
grid <- rbind(single_grid, joint_grid)
print(grid[, c("endpoint", "prevalence", "trials", "power", "power_lower")])
stopifnot(
  all(grid$power_lower >= 0.90),
  all(c(single$power[1], joint$power[-1]) <= 0.05)
)
results <- list(
  published = published,
  screen = screen,
  options_by_cap = options_by_cap,
  selected = selected,
  single = single,
  joint = joint,
  single_grid = single_grid,
  joint_grid = joint_grid,
  looks = looks,
  code = readLines("data-raw/vignette-sims.R"),
  session = capture.output(sessionInfo()),
  package_version = as.character(packageVersion("adaptDiag")),
  source_md5 = tools::md5sum(file.path(
    "R",
    c(
      "multi_trial.R",
      "validation.R",
      "sim_data.R",
      "single_trial.R",
      "analysis.R",
      "summarise_trials.R"
    )
  ))
)
save(results, file = "vignettes/vignette-sims.rda", compress = "xz")
