#' Search for a posterior threshold or maximum adaptive sample size
#'
#' `calibrate_threshold()` selects the lowest supplied common posterior threshold whose upper limits for type I error are at most `alpha` in every specified null scenario. `sample_size()` selects the smallest supplied maximum enrolment whose lower limits for power reach the target in every specified alternative scenario.
#'
#' @param scenarios A data frame with numeric columns `sens_true`, `spec_true`, and `prev_true`. Each row is one scenario. An optional `scenario` column supplies unique labels. Supply null scenarios for calibration and alternatives for sizing.
#' @param thresholds Vector of candidate posterior probabilities. For joint success the same threshold applies to both endpoints.
#' @param n_at_looks For calibration, one vector of strictly increasing cumulative sample sizes. For sizing, a list of such schedules. When schedules have the same maximum, the first qualifying schedule in the supplied order takes priority. A single vector represents one schedule.
#' @param alpha Largest acceptable one-sided type I error probability.
#' @param power Minimum acceptable power.
#' @param evaluation Use `"numerical"` (default) or `"simulation"`. Simulation requires a `seed`.
#' @param method Use `"exact"` (default) or `"mc"` for prediction at interim analyses. With numerical evaluation, `"mc"` averages over the distribution of the number of successful predictive draws without generating random numbers.
#' @param seed Integer seed required for simulation. Runs use consecutive seeds starting at `seed`, with scenarios varying fastest and candidates ordered from smallest to largest.
#' @param n_trials Number of independent trials to simulate per candidate and scenario.
#' @param conf.level Simultaneous one-sided confidence level across all simulated candidate and scenario combinations in this call.
#' @param sens_pg,spec_pg Performance goals in \eqn{[0,1]}. For a single endpoint, the other goal and success threshold are ignored.
#' @param ... Further named arguments for all candidates. Both approaches accept `prior_sens`, `prior_spec`, `prior_prev`, and `n_mc`. Simulation also accepts `ncores`. Numerical evaluation also accepts `tol` and `joint_prediction`.
#' @inheritParams multi_trial
#' @inheritParams summarise_trials
#' @details Each candidate is evaluated with its own posterior criteria and planned maximum. The first eligible success or binding futility stop determines the outcome. Set `fut = 0` to ignore futility. For co-primary endpoints, success requires both criteria at the same analysis. The null holds when either true accuracy is at or below its performance goal. Include relevant partial nulls and prevalences explicitly.
#'
#' Numerical evaluation with [operating_characteristics()] counts paths omitted by truncation as failures. Calibration uses `min(1, type1_error + truncation_bound)` for each scenario, allowing every omitted path to succeed. Sizing uses the calculated `power` directly as a lower bound. Use a smaller `tol` (default `1e-12`) near a target, or `tol = 0` to retain all paths where memory permits. Scenarios with the same true sensitivity and specificity are evaluated together across prevalences.
#'
#' The reported numerical bounds account for truncation only. To allow for rounding at equality, the search compares each bound with its target \eqn{p} using a tolerance of \eqn{8\epsilon \min(p, 1-p)}, where \eqn{\epsilon} is machine precision. This allowance does not change the reported bounds.
#'
#' To simulate trials, set `evaluation = "simulation"` and supply a `seed`. If you omit `evaluation` and supply `seed`, `n_trials`, `conf.level`, or `ncores`, the search warns that these arguments are ignored and proceeds numerically.
#'
#' With simulation, each limit is an exact one-sided binomial confidence limit for the probability of success. For \eqn{K} combinations, the tail probability is \eqn{(1-\mathrm{conf.level})/K}. This Bonferroni adjustment covers the search within a call. Few trials or many candidates can make the limits too conservative for selection, even with zero observed errors or failures.
#'
#' The search evaluates every supplied candidate without assuming monotonic power or type I error. Selection applies only to the supplied scenarios. Sizing alone does not check type I error. Reassess both operating characteristics for the selected schedule and threshold, using fresh seeds for independent simulations.
#' @return A list with the following components.
#'
#' * `selected` gives the chosen threshold or maximum sample size. It is `NA` if no candidate qualifies.
#' * `selected_looks` gives the chosen schedule or `NULL` if none qualifies.
#' * `candidates` reports the largest upper limit for type I error or the smallest lower limit for power (`worst_limit`) and whether each candidate meets the target (`pass`).
#' * `results` gives the design and operating characteristics for each candidate and scenario. Use `candidate_id` to match the two tables.
#' * `target` and `evaluation` record the target probability and the approach used to evaluate candidates.
#' * `conf.level` and `tail_probability` give the simultaneous confidence level and tail probability per comparison for simulation. Both are `NULL` for numerical evaluation.
#'
#' Calibration reports `type1_error` and `type1_error_upper`. Sizing reports `power` and `power_lower`. Numerical results include `truncation_bound`. Simulated results include the seed, number of successes, and Monte Carlo standard errors.
#' @seealso [operating_characteristics()], [multi_trial()], [binom_sample_size()]
#'
#' @examples
#' # Numerical calibration under two partial nulls, followed by sizing.
#' nulls <- data.frame(sens_true = c(0.8, 1), spec_true = c(1, 0.8), prev_true = 0.2)
#' cal <- calibrate_threshold(
#'   nulls, c(0.98, 0.999), c(50, 100, 200),
#'   min_pos = 5, min_neg = 10, fut = 0.05
#' )
#' cal$candidates
#' alt <- data.frame(sens_true = 0.995, spec_true = 0.995, prev_true = 0.2)
#' size <- sample_size(
#'   alt, list(c(50, 100), c(50, 100, 200)),
#'   succ_sens = cal$selected, succ_spec = cal$selected, fut = 0.05,
#'   min_pos = 5, min_neg = 10
#' )
#' size$results[c("max_n", "power", "power_lower", "n_avg")]
#'
#' # A small illustrative simulation. Use more trials for design decisions.
#' sim <- calibrate_threshold(
#'   nulls, c(0.98, 0.999), c(50, 100, 200),
#'   min_pos = 5, min_neg = 10, fut = 0.05,
#'   evaluation = "simulation", n_trials = 250, seed = 51
#' )
#' sim$candidates
#' @export
calibrate_threshold <- function(
  scenarios,
  thresholds,
  n_at_looks,
  ...,
  seed = NULL,
  alpha = 0.05,
  conf.level = 0.95,
  n_trials = 1000,
  endpoint = "both",
  sens_pg = 0.8,
  spec_pg = 0.8,
  min_pos = 1,
  min_neg = 0,
  fut = 0,
  method = c("exact", "mc"),
  evaluation = c("numerical", "simulation")
) {
  check_looks(n_at_looks)
  if (
    !is.numeric(thresholds) || !length(thresholds) || !is.null(dim(thresholds))
  ) {
    stop("Supply a non-empty vector of thresholds")
  }
  for (p in thresholds) {
    check_probability(p, "thresholds")
  }
  thresholds <- sort(unique(thresholds))
  check_probability(alpha, "alpha", open = TRUE)
  designs <- lapply(thresholds, function(p) {
    list(n_at_looks = n_at_looks, succ_sens = p, succ_spec = p)
  })
  search_designs(
    scenarios,
    designs,
    TRUE,
    alpha,
    conf.level,
    seed,
    n_trials,
    endpoint,
    sens_pg,
    spec_pg,
    min_pos,
    min_neg,
    fut,
    match.arg(method),
    match.arg(evaluation),
    search_arguments(match.call(), list(...))
  )
}

#' @rdname calibrate_threshold
#' @export
sample_size <- function(
  scenarios,
  n_at_looks,
  ...,
  seed = NULL,
  power = 0.9,
  conf.level = 0.95,
  n_trials = 1000,
  endpoint = "both",
  sens_pg = 0.8,
  spec_pg = 0.8,
  succ_sens = 0.95,
  succ_spec = 0.95,
  min_pos = 1,
  min_neg = 0,
  fut = 0,
  method = c("exact", "mc"),
  evaluation = c("numerical", "simulation")
) {
  if (!is.list(n_at_looks)) {
    n_at_looks <- list(n_at_looks)
  }
  if (!length(n_at_looks) || is.data.frame(n_at_looks)) {
    stop("Supply a list of schedules")
  }
  for (looks in n_at_looks) {
    check_looks(looks)
  }
  caps <- vapply(n_at_looks, max, numeric(1))
  check_probability(power, "power", open = TRUE)
  designs <- lapply(n_at_looks[order(caps)], function(looks) {
    list(n_at_looks = looks, succ_sens = succ_sens, succ_spec = succ_spec)
  })
  search_designs(
    scenarios,
    designs,
    FALSE,
    power,
    conf.level,
    seed,
    n_trials,
    endpoint,
    sens_pg,
    spec_pg,
    min_pos,
    min_neg,
    fut,
    match.arg(method),
    match.arg(evaluation),
    search_arguments(match.call(), list(...))
  )
}

# Warn when a call written for the previous default would change the analysis.
search_arguments <- function(call, extra) {
  if (!"evaluation" %in% names(call)) {
    ignored <- intersect(
      c("seed", "n_trials", "conf.level", "ncores"),
      names(call)
    )
    if (length(ignored)) {
      warning(
        "Numerical evaluation ignores ",
        paste(ignored, collapse = ", "),
        '. To simulate trials, set evaluation = "simulation" and supply a seed.',
        call. = FALSE
      )
      extra$ncores <- NULL
    }
  }
  extra
}

check_scenarios <- function(
  scenarios,
  calibration,
  endpoint,
  sens_pg,
  spec_pg
) {
  keys <- c("sens_true", "spec_true", "prev_true")
  if (
    !is.data.frame(scenarios) ||
      !nrow(scenarios) ||
      !all(keys %in% names(scenarios)) ||
      anyDuplicated(names(scenarios)) ||
      !all(names(scenarios) %in% c(keys, "scenario"))
  ) {
    stop(
      "Supply a data frame with sens_true, spec_true, prev_true, and optionally scenario"
    )
  }
  for (key in keys) {
    x <- scenarios[[key]]
    if (
      !is.numeric(x) || !is.null(dim(x)) || any(!is.finite(x) | x < 0 | x > 1)
    ) {
      stop(key, " must contain only probabilities")
    }
  }
  null <- (endpoint != "spec" & scenarios$sens_true <= sens_pg) |
    (endpoint != "sens" & scenarios$spec_true <= spec_pg)
  if (any(null != calibration)) {
    stop(
      if (calibration) {
        "Calibration requires only null scenarios"
      } else {
        "Sizing requires only alternative scenarios"
      }
    )
  }
  if (!"scenario" %in% names(scenarios)) {
    scenarios$scenario <- seq_len(nrow(scenarios))
  }
  if (
    !is.atomic(scenarios$scenario) ||
      !is.null(dim(scenarios$scenario)) ||
      anyNA(scenarios$scenario) ||
      anyDuplicated(scenarios$scenario)
  ) {
    stop("Supply unique scenario labels")
  }
  scenarios
}

search_designs <- function(
  scenarios,
  designs,
  calibration,
  target,
  conf.level,
  seed,
  n_trials,
  endpoint,
  sens_pg,
  spec_pg,
  min_pos,
  min_neg,
  fut,
  method,
  evaluation,
  extra
) {
  check_rules(min_pos, min_neg, fut)
  check_endpoint(endpoint)
  check_probability(sens_pg, "sens_pg")
  check_probability(spec_pg, "spec_pg")
  scenarios <- check_scenarios(
    scenarios,
    calibration,
    endpoint,
    sens_pg,
    spec_pg
  )
  k <- nrow(scenarios) * length(designs)
  values <- vapply(
    designs,
    function(d) if (calibration) d$succ_sens else max(d$n_at_looks),
    numeric(1)
  )
  common <- list(endpoint = endpoint, method = method)
  if (endpoint != "spec") {
    common$sens_pg <- sens_pg
  }
  if (endpoint != "sens") {
    common$spec_pg <- spec_pg
  }

  if (evaluation == "simulation") {
    if (is.null(seed)) {
      stop(
        "Supply an integer seed for simulation or use evaluation = 'numerical'"
      )
    }
    check_probability(conf.level, "conf.level", open = TRUE)
    check_count(n_trials, "n_trials")
    check_sim_names(extra)
    if (
      !all(
        names(extra) %in%
          c("prior_sens", "prior_spec", "prior_prev", "n_mc", "ncores")
      )
    ) {
      stop("Only priors, n_mc, and ncores may be supplied through ...")
    }
    seeds <- run_seeds(seed, k)
    tail <- (1 - conf.level) / k
    common <- c(common, list(n_trials = n_trials), extra)
    results <- simulate_candidates(
      scenarios,
      designs,
      values,
      common,
      seeds,
      min_pos,
      min_neg,
      fut
    )
    limit <- binomial_limit(results$successes, n_trials, tail, calibration)
  } else {
    conf.level <- tail <- NULL
    results <- numerical_candidates(
      scenarios,
      designs,
      values,
      common,
      extra,
      min_pos,
      min_neg,
      fut
    )
    # Omitted paths count as failures. They could all have succeeded.
    limit <- if (calibration) {
      pmin(1, results$power + results$truncation_bound)
    } else {
      results$power
    }
  }
  if (calibration) {
    names(results) <- sub("^power", "type1_error", names(results))
    results$type1_error_upper <- limit
  } else {
    results$power_lower <- limit
  }
  worst <- apply(
    matrix(limit, nrow = nrow(scenarios)),
    2,
    if (calibration) max else min
  )
  # Compare the final limits, retaining the full adjustment for truncation.
  tolerance <- if (evaluation == "numerical") target_tolerance(target) else 0
  pass <- if (calibration) {
    worst <= target + tolerance
  } else {
    worst >= target - tolerance
  }
  candidates <- data.frame(
    candidate_id = seq_along(values),
    candidate = unname(values),
    worst_limit = worst,
    pass = pass
  )
  names(candidates)[2] <- if (calibration) "threshold" else "max_n"
  chosen <- match(TRUE, pass)
  list(
    selected = unname(values[chosen]),
    selected_looks = if (any(pass)) designs[[chosen]]$n_at_looks,
    candidates = candidates,
    results = results,
    target = target,
    conf.level = conf.level,
    tail_probability = tail,
    evaluation = evaluation
  )
}

simulate_candidates <- function(
  scenarios,
  designs,
  values,
  common,
  seeds,
  min_pos,
  min_neg,
  fut
) {
  runs <- lapply(seq_along(seeds), function(i) {
    j <- (i - 1) %% nrow(scenarios) + 1
    candidate <- (i - 1) %/% nrow(scenarios) + 1
    truth <- list(
      sens_true = scenarios$sens_true[j],
      spec_true = scenarios$spec_true[j],
      prev_true = scenarios$prev_true[j],
      seed = seeds[i]
    )
    fit <- do.call(multi_trial, c(truth, designs[[candidate]], common))
    out <- glance(fit, min_pos = min_pos, min_neg = min_neg, fut = fut)
    tibble::add_column(
      out,
      scenario = scenarios$scenario[j],
      candidate_id = candidate,
      candidate = values[candidate],
      .before = 1
    )
  })
  do.call(rbind, runs)
}

binomial_limit <- function(wins, n_trials, tail, calibration) {
  # Use the smaller tail directly and avoid zero beta shape parameters.
  if (calibration) {
    limit <- rep(1, length(wins))
    ok <- wins < n_trials
    limit[ok] <- qbeta(
      tail,
      wins[ok] + 1,
      n_trials - wins[ok],
      lower.tail = FALSE
    )
  } else {
    limit <- numeric(length(wins))
    ok <- wins > 0
    limit[ok] <- qbeta(tail, wins[ok], n_trials - wins[ok] + 1)
  }
  limit
}

numerical_candidates <- function(
  scenarios,
  designs,
  values,
  common,
  extra,
  min_pos,
  min_neg,
  fut
) {
  defaults <- numerical_defaults()
  if (
    length(extra) &&
      (is.null(names(extra)) ||
        anyDuplicated(names(extra)) ||
        !all(names(extra) %in% names(defaults)))
  ) {
    stop(
      "For numerical evaluation, use unique named priors, n_mc, tol, or joint_prediction in ..."
    )
  }
  defaults[names(extra)] <- extra
  args <- c(
    common,
    defaults,
    list(min_pos = min_pos, min_neg = min_neg, fut = fut)
  )

  # The conditional distribution of outcomes is shared across prevalences.
  # Group exact numeric matches, preserving distinct values even when rounded
  # scenario labels would coincide.
  se <- scenarios$sens_true
  sp <- scenarios$spec_true
  groups <- split(seq_len(nrow(scenarios)), paste(match(se, se), match(sp, sp)))
  original_order <- order(unlist(groups, use.names = FALSE))

  runs <- lapply(seq_along(designs), function(i) {
    design <- designs[[i]]
    by_accuracy <- lapply(groups, function(rows) {
      truth <- list(
        sens_true = se[rows[1]],
        spec_true = sp[rows[1]],
        prev_true = scenarios$prev_true[rows]
      )
      do.call(operating_characteristics, c(truth, design, args))
    })
    oc <- do.call(rbind, by_accuracy)[original_order, , drop = FALSE]
    settings <- list(
      scenario = scenarios$scenario,
      candidate_id = i,
      candidate = values[i],
      sens_true = se,
      spec_true = sp
    )
    tibble::as_tibble(c(
      settings,
      numerical_settings(c(design, args)),
      as.list(oc)
    ))
  })
  do.call(rbind, runs)
}

numerical_defaults <- function() {
  list(
    prior_sens = c(0.1, 0.1),
    prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1),
    n_mc = 10000,
    tol = 1e-12,
    joint_prediction = NULL
  )
}

numerical_settings <- function(args) {
  looks <- args$n_at_looks
  list(
    endpoint = args$endpoint,
    sens_pg = if (args$endpoint != "spec") args$sens_pg else NA_real_,
    spec_pg = if (args$endpoint != "sens") args$spec_pg else NA_real_,
    prior_sens = list(args$prior_sens),
    prior_spec = list(args$prior_spec),
    prior_prev = list(args$prior_prev),
    succ_sens = if (args$endpoint != "spec") args$succ_sens else NA_real_,
    succ_spec = if (args$endpoint != "sens") args$succ_spec else NA_real_,
    n_at_looks = list(looks),
    max_n = max(looks),
    min_pos = args$min_pos,
    min_neg = args$min_neg,
    fut = args$fut,
    method = args$method,
    n_mc = if (args$method == "mc" && args$fut > 0 && length(looks) > 1) {
      args$n_mc
    } else {
      NA_integer_
    },
    tol = args$tol
  )
}
