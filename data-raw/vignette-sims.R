# Run Rscript data-raw/vignette-sims.R from the repository root after installing
# adaptDiag, Rcpp, and a C++ compiler. Building the vignettes uses saved results.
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
# Illustrative marginal error bounds for the sensitivity-only vignette.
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

# The sensitivity-only trial requires at least 35 reference positives.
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

## ---- sensitivity-rules
looks <- seq(250, 1000, 150)
threshold <- 0.988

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
    succ_sens = 0.985,
    succ_spec = 0.985,
    prior_sens = c(0.1, 0.1),
    prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1),
    n_at_looks = seq(200, 700, 50),
    method = "exact",
    n_trials = trials,
    seed = seed,
    ncores = workers
  )
  assess(fit, min_pos = 60, min_neg = 0)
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

## ---- joint-calculation
# Between analyses, update probabilities conditional on the current number
# of positives. For the nth participant the conditional chance of a positive
# is m/n. Index the array by false negatives, false positives, positives,
# and futility rule. Descending indices preserve the previous probabilities.
# This loop is compiled only when regenerating the vignette data.
Rcpp::cppFunction(
  '
Rcpp::NumericVector advance_joint(Rcpp::NumericVector state, int from, int to,
                                  int upper, double se, double sp) {
  Rcpp::IntegerVector d = state.attr("dim");
  int a = d[0], b = d[1], plane = a*b;
  Rcpp::NumericVector out = Rcpp::clone(state);
  double *v = out.begin();
  for (int rule = 0; rule < d[3]; ++rule) {
    for (int n = from+1; n <= to; ++n) {
      for (int m = std::min(upper, n); m >= 0; --m) {
        double p = double(m)/n;
        for (int fp = std::min(b-1, n-m); fp >= 0; --fp) {
          int first = ((rule*d[2]+m)*b+fp)*a;
          for (int fn = std::min(a-1, m); fn >= 0; --fn) {
            int j = first+fn;
            double neg = sp*v[j];
            if (fp > 0) neg += (1-sp)*v[j-a];
            double pos = 0;
            if (m > 0) {
              pos = se*v[j-plane];
              if (fn > 0) pos += (1-se)*v[j-plane-1];
            }
            v[j] = p*pos + (1-p)*neg;
          }
        }
      }
    }
  }
  return out;
}'
)

# Each column corresponds to an observed error count. Rows correspond to
# the possible numbers of future participants in this reference group.
future_pass <- function(observed, future, errors, limit) {
  vapply(
    errors,
    function(e) {
      extraDistr::pbbinom(
        limit[observed + future + 1L] - e,
        future,
        0.1 + e,
        0.1 + (observed - e)
      )
    },
    numeric(length(future))
  )
}

joint_probabilities <- function(prevalence) {
  looks <- seq(200, 700, 50)
  cap <- max(looks)
  minimum <- 60L
  sens <- error_limit(cap, 0.70, 0.985)
  spec <- error_limit(cap, 0.90, 0.985)
  scenarios <- data.frame(
    scenario = c("alternative", "sensitivity_null", "specificity_null"),
    se = c(0.824, 0.70, 1),
    sp = c(0.963, 1, 0.90)
  )
  rules <- c("appendix", "exact", "no_futility")

  # The largest binomial tails occur at the endpoints of the prevalence
  # range. Bound the mass lost at any look or through either error count.
  p_fn <- max(prevalence) * (1 - scenarios$se)
  p_fp <- (1 - min(prevalence)) * (1 - scenarios$sp)
  upper <- function(n, p) qbinom(1e-14, n, p, lower.tail = FALSE)
  hi <- upper(looks, max(prevalence))
  fn_max <- upper(cap, p_fn)
  fp_max <- upper(cap, p_fp)
  omitted <- sum(pbinom(hi, looks, max(prevalence), lower.tail = FALSE)) +
    max(pbinom(fn_max, cap, p_fn, lower.tail = FALSE)) +
    max(pbinom(fp_max, cap, p_fp, lower.tail = FALSE))
  stopifnot(omitted < 1e-11, all(looks - hi >= 35))
  # The Appendix defines its predictive boundaries from 35 onwards.
  states <- lapply(seq_len(nrow(scenarios)), function(s) {
    array(0, c(fn_max[s] + 1, fp_max[s] + 1, max(hi) + 1, length(rules)))
  })
  events <- list()
  for (l in seq_along(looks)) {
    n <- looks[l]
    message("GeneSearch analysis at ", n)
    for (s in seq_len(nrow(scenarios))) {
      se <- scenarios$se[s]
      sp <- scenarios$sp[s]
      if (l == 1) {
        for (m in 0:hi[l]) {
          initial <- outer(
            dbinom(0:fn_max[s], m, 1 - se),
            dbinom(0:fp_max[s], n - m, 1 - sp)
          )
          states[[s]][,, m + 1, ] <- initial
        }
      } else {
        states[[s]] <- advance_joint(
          states[[s]],
          looks[l - 1],
          n,
          hi[l],
          se,
          sp
        )
      }
    }
    # At each look record first success, futility, or final failure.
    probs <- array(0, c(hi[l] + 1, length(rules), nrow(scenarios), 3))
    for (m in 0:hi[l]) {
      if (m < minimum && n < cap) {
        next
      }
      fn <- 0:min(m, max(fn_max))
      fp <- 0:min(n - m, max(fp_max))
      win <- outer(fn <= sens[m + 1], fp <= spec[n - m + 1], "&") & m >= minimum
      if (n < cap) {
        k <- 0:(cap - n)
        w <- extraDistr::dbbinom(k, cap - n, 0.1 + m, 0.1 + (n - m))
        a <- future_pass(m, k, fn, sens)
        b <- future_pass(n - m, cap - n - k, fp, spec)
        q <- crossprod(a * (w / sum(w)), b)
        # When k = 0 the Appendix uses one extra positive for sensitivity
        # while keeping the original number of negatives for specificity.
        printed <- q + w[1] / sum(w) * tcrossprod(a[2, ] - a[1, ], b[1, ])
        stop_prob <- list(
          pbinom(500, 10000, pmin(pmax(printed, 0), 1)),
          q < 0.05,
          matrix(0, length(fn), length(fp))
        )
      }
      for (s in seq_len(nrow(scenarios))) {
        i <- seq_len(min(fn_max[s], m) + 1)
        j <- seq_len(min(fp_max[s], n - m) + 1)
        success <- win[i, j, drop = FALSE]
        for (r in seq_along(rules)) {
          z <- matrix(states[[s]][i, j, m + 1, r], length(i))
          probs[m + 1, r, s, 1] <- sum(z[success])
          z[success] <- 0
          if (n == cap) {
            probs[m + 1, r, s, 3] <- sum(z)
          } else {
            lost <- z * stop_prob[[r]][i, j, drop = FALSE]
            probs[m + 1, r, s, 2] <- sum(lost)
            states[[s]][i, j, m + 1, r] <- z - lost
          }
        }
      }
    }
    # Average the conditional probabilities over the reference counts.
    weights <- vapply(
      prevalence,
      function(p) dbinom(0:hi[l], n, p),
      numeric(hi[l] + 1)
    )
    dim(probs) <- c(hi[l] + 1, length(rules) * nrow(scenarios) * 3)
    events[[l]] <- crossprod(weights, probs)
  }
  panel <- expand.grid(
    prevalence = prevalence,
    rule = rules,
    scenario = scenarios$scenario,
    stringsAsFactors = FALSE
  )
  win <- futile <- failed <- numeric(nrow(panel))
  panel$mean_n <- 0
  for (l in seq_along(looks)) {
    a <- matrix(events[[l]], ncol = 3)
    win <- win + a[, 1]
    futile <- futile + a[, 2]
    failed <- failed + a[, 3]
    panel$mean_n <- panel$mean_n + looks[l] * rowSums(a)
  }
  stopifnot(max(abs(win + futile + failed - 1)) < 1e-10)
  panel$success <- win
  panel$early <- win - a[, 1]
  panel$futility <- futile
  panel
}

joint_curves <- joint_probabilities((150:300) / 1000)

## ---- verify-joint
# Match the simulation scenarios to the exact-prediction calculation.
# These are checks of the calculation, not assertions that targets are met.
check_run <- function(sim, name) {
  ref <- subset(joint_curves, rule == "exact" & scenario == name)
  ref <- ref[match(round(sim$prevalence, 3), ref$prevalence), ]
  stopifnot(
    all(abs(ref$success - sim$power) < 5 * sim$power_mcse),
    all(abs(ref$mean_n - sim$n_avg) < 5 * sim$n_avg_mcse)
  )
}
check_run(joint_grid, "alternative")
check_run(joint[2, ], "sensitivity_null")
check_run(joint[3, ], "specificity_null")
# Check the independently computed 20% values for the Appendix rules.
primary <- subset(joint_curves, rule == "appendix" & prevalence == 0.20)
stopifnot(
  max(abs(primary$success - c(0.9235261883, 0.0453676065, 0.0471036874))) <
    1e-9,
  all(
    joint_curves$success[joint_curves$rule == "appendix"] <=
      joint_curves$success[joint_curves$rule == "no_futility"] + 1e-12
  )
)

## ---- save-results
grid <- rbind(single_grid, joint_grid)
print(grid[, c("endpoint", "prevalence", "trials", "power", "power_lower")])
stopifnot(
  all(single_grid$power_lower >= 0.90),
  single$power[1] <= 0.05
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
  joint_curves = joint_curves,
  looks = list(sensitivity = looks, joint = seq(200, 700, 50)),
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
