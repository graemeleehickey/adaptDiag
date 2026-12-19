#' Search for a posterior threshold or maximum adaptive sample size
#'
#' `calibrate_threshold()` selects the lowest supplied common posterior threshold whose upper limits for type I error are at most `alpha` in every specified null scenario. `sample_size()` selects the smallest supplied maximum enrolment whose lower limits for power reach the target in every specified alternative scenario.
#'
#' @param scenarios A data frame with numeric columns `sens_true`, `spec_true`, and `prev_true`. Each row is one scenario. An optional `scenario` column supplies unique labels. Supply null scenarios for calibration and alternatives for sizing.
#' @param thresholds Vector of candidate posterior probabilities. For joint success the same threshold applies to both endpoints.
#' @param n_at_looks For calibration, one vector of strictly increasing cumulative sample sizes. For sizing, a list of such schedules. When schedules have the same maximum, the first qualifying schedule in the supplied order takes priority. A single vector represents one schedule.
#' @param alpha Largest acceptable one-sided type I error probability.
#' @param power Minimum acceptable power.
#' @param conf.level Simultaneous one-sided confidence level across all candidate and scenario combinations in this call.
#' @param seed Integer seed for the first run. Subsequent runs use consecutive seeds with scenarios varying fastest and candidates ordered from smallest to largest.
#' @param method Predictive calculation, either `"exact"` (default) or `"mc"`. Both simulate trial outcomes. Use the same method for calibration, sizing, and independent assessment.
#' @param ... Additional named arguments to [multi_trial()] for a single design, chosen from `prior_sens`, `prior_spec`, `prior_prev`, `n_mc`, and `ncores`.
#' @inheritParams multi_trial
#' @inheritParams summarise_trials
#' @details Every candidate is simulated with its own posterior criteria and planned maximum. The first eligible success or binding futility stop determines the outcome. Each trial generates its reference counts using the scenario prevalence. In joint designs success requires both criteria at the same look. The null holds when either true accuracy is at or below its performance goal. Only the supplied scenarios are assessed. Include relevant partial nulls and prevalences explicitly.
#'
#' Each limit is an exact one-sided binomial confidence limit for the probability of success. For \eqn{K} combinations, the tail probability is \eqn{(1-\mathrm{conf.level})/K}. This Bonferroni adjustment covers the search within a call. Few trials or many candidates can make the limits too conservative for selection, even with zero observed errors or failures.
#'
#' The search evaluates every supplied candidate, without assuming monotonic power or type I error. Sizing alone does not check type I error. Reassess both type I error and power with fresh seeds for the selected schedule and threshold, especially after changing the maximum sample size or look schedule.
#' @return A list with the following components.
#'
#' * `selected` gives the chosen threshold or maximum sample size. It is `NA` if no candidate qualifies.
#' * `selected_looks` gives the chosen schedule or `NULL` if none qualifies.
#' * `candidates` reports the least favourable confidence limit and whether each candidate meets the target.
#' * `results` gives one row per candidate and scenario. It records the design, seed, number of successes, operating characteristics, and one-sided confidence limit. Use `candidate_id` to match the two tables.
#' * `target`, `conf.level`, and `tail_probability` record the target probability, simultaneous confidence level, and tail probability per comparison.
#'
#' For calibration, the results give the estimated type I error (`type1_error`), its Monte Carlo standard error (`type1_error_mcse`), and the upper limit (`type1_error_upper`). For sizing, the corresponding columns are `power`, `power_mcse`, and `power_lower`.
#'
#' @examples
#' # Small illustrative searches. Use many more trials for design decisions.
#' nulls <- data.frame(sens_true = c(0.8, 1), spec_true = c(1, 0.8), prev_true = 0.2)
#' cal <- calibrate_threshold(
#'   nulls, c(0.98, 0.999), c(50, 100, 200),
#'   min_pos = 5, min_neg = 10, fut = 0.05, n_trials = 250, seed = 51
#' )
#' cal$candidates
#' alt <- data.frame(sens_true = 0.995, spec_true = 0.995, prev_true = 0.2)
#' size <- sample_size(
#'   alt, list(c(50, 100), c(50, 100, 200)),
#'   succ_sens = 0.999, succ_spec = 0.999, fut = 0.05,
#'   min_pos = 5, min_neg = 10, n_trials = 150, seed = 61
#' )
#' size$results[c("max_n", "power", "power_lower", "n_avg")]
#' @export
calibrate_threshold <- function(
  scenarios,
  thresholds,
  n_at_looks,
  ...,
  seed,
  alpha = 0.05,
  conf.level = 0.95,
  n_trials = 1000,
  endpoint = "both",
  sens_pg = 0.8,
  spec_pg = 0.8,
  min_pos = 1,
  min_neg = 0,
  fut = 0,
  method = c("exact", "mc")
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
    list(...)
  )
}

#' @rdname calibrate_threshold
#' @export
sample_size <- function(
  scenarios,
  n_at_looks,
  ...,
  seed,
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
  method = c("exact", "mc")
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
    list(...)
  )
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
  extra
) {
  check_rules(min_pos, min_neg, fut)
  check_endpoint(endpoint)
  check_probability(sens_pg, "sens_pg")
  check_probability(spec_pg, "spec_pg")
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
  scenarios <- check_scenarios(
    scenarios,
    calibration,
    endpoint,
    sens_pg,
    spec_pg
  )
  k <- nrow(scenarios) * length(designs)
  seeds <- run_seeds(seed, k)
  tail <- (1 - conf.level) / k
  values <- vapply(
    designs,
    function(d) if (calibration) d$succ_sens else max(d$n_at_looks),
    numeric(1)
  )
  common <- c(
    list(endpoint = endpoint, n_trials = n_trials, method = method),
    extra
  )
  if (endpoint != "spec") {
    common$sens_pg <- sens_pg
  }
  if (endpoint != "sens") {
    common$spec_pg <- spec_pg
  }

  runs <- lapply(seq_len(k), function(i) {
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
  results <- do.call(rbind, runs)
  wins <- results$successes
  # Use the smaller tail directly and avoid zero beta shape parameters.
  if (calibration) {
    names(results)[match(c("power", "power_mcse"), names(results))] <- c(
      "type1_error",
      "type1_error_mcse"
    )
    limit <- rep(1, k)
    ok <- wins < n_trials
    limit[ok] <- qbeta(
      tail,
      wins[ok] + 1,
      n_trials - wins[ok],
      lower.tail = FALSE
    )
    results$type1_error_upper <- limit
  } else {
    limit <- numeric(k)
    ok <- wins > 0
    limit[ok] <- qbeta(tail, wins[ok], n_trials - wins[ok] + 1)
    results$power_lower <- limit
  }
  worst <- apply(
    matrix(limit, nrow = nrow(scenarios)),
    2,
    if (calibration) max else min
  )
  pass <- if (calibration) worst <= target else worst >= target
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
    tail_probability = tail
  )
}
