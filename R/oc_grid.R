#' Evaluate a grid of diagnostic trial scenarios
#'
#' Calculate operating characteristics for all combinations of test accuracy, prevalence, design settings, and stopping rules. The default uses [operating_characteristics()] without simulating trials.
#'
#' @param sens_true,spec_true,prev_true Numeric vectors of true sensitivity, specificity, and prevalence. Every combination is evaluated.
#' @param n_at_looks One vector of planned cumulative enrolments or a list of such schedules.
#' @param ... Additional fully named design arguments as in [operating_characteristics()] or [multi_trial()]. Use vectors to vary scalar settings such as `endpoint`, `sens_pg`, `succ_sens`, or `method`. Supply a pair of shape parameters for each prior or a list of pairs to vary it. Numerical evaluation accepts `tol` and an optional `joint_prediction` function. Simulation accepts `n_trials` and `ncores`.
#' @param evaluation Use `"numerical"` (default) for numerical evaluation or `"simulation"` to simulate trial data with [multi_trial()].
#' @param seed Integer seed for the first scenario, required for simulation only. Subsequent scenarios use consecutive seeds.
#' @param fut,min_pos,min_neg Vectors of stopping rules as in [summarise_trials()]. Every combination is assessed for each scenario.
#' @details The prediction method is independent of the evaluation method. Exact prediction is the default. With `method = "mc"`, numerical evaluation averages over the variation from `n_mc` predictive draws without using random numbers. Simulation generates the draws. Use `method = c("exact", "mc")` to evaluate both.
#'
#' Numerical evaluation calculates all prevalences together for each combination of the other settings and stopping rules. With positive `tol`, the retained count ranges can therefore differ slightly from those in separate calculations. See [operating_characteristics()] for the truncation bound and memory requirements.
#'
#' Scenario order follows [expand.grid()] with sensitivity varying fastest, followed by specificity, prevalence, the analysis schedule, and further arguments in the order supplied. Within a scenario, `fut` varies fastest, followed by `min_pos` and `min_neg`. All rules in a simulated scenario use the same trials. Use [compare_rules()] for differences relative to the first rule.
#' @return A tibble with one row per scenario and stopping rule. The schedule and priors are list columns. Numerical results include a `scenario` number and the summary from [operating_characteristics()], including `truncation_bound`. With simulation the result is identical to [sim_grid()], with a `simulation` number, seed, and Monte Carlo standard errors. Under a null scenario, `power` is the type I error rate.
#' @examples
#' grid <- oc_grid(
#'   c(0.8, 0.9), 0.95, c(0.1, 0.2), list(c(25, 50), c(25, 50, 75)),
#'   min_pos = 5, fut = c(0, 0.05)
#' )
#' grid[c("scenario", "sens_true", "prev_true", "max_n", "fut", "power", "n_avg")]
#' oc_grid(0.9, 0.95, 0.2, c(25, 50), fut = 0.05,
#'         evaluation = "simulation", n_trials = 20, seed = 42)
#' @export
oc_grid <- function(
  sens_true,
  spec_true,
  prev_true,
  n_at_looks,
  ...,
  evaluation = c("numerical", "simulation"),
  seed = NULL,
  fut = 0,
  min_pos = 1,
  min_neg = 0
) {
  rules <- rule_grid(fut, min_pos, min_neg)
  params <- list(
    sens_true = sens_true,
    spec_true = spec_true,
    prev_true = prev_true,
    n_at_looks = n_at_looks,
    ...
  )
  evaluate_grid(params, rules, match.arg(evaluation), seed, compare = FALSE)
}

evaluate_grid <- function(params, rules, evaluation, seed, compare) {
  if (evaluation == "simulation") {
    check_sim_names(params)
    if (is.null(seed)) stop("Supply an integer seed for simulation")
  } else {
    keys <- names(params)
    if (!is.null(seed) || any(c("n_trials", "ncores") %in% keys)) {
      stop('To use seed, n_trials, or ncores, set evaluation = "simulation"')
    }
    allowed <- setdiff(names(formals(operating_characteristics)), "details")
    if (anyDuplicated(keys) || !all(keys %in% allowed)) {
      stop(
        "Use unique, fully named operating_characteristics() arguments other than details"
      )
    }
    if ("joint_prediction" %in% keys) {
      params$joint_prediction <- list(params$joint_prediction)
    }
  }
  for (key in names(params)) {
    x <- params[[key]]
    if (!length(x) || !is.null(dim(x))) {
      stop("Supply a vector or list for ", key)
    }
    if (
      key %in%
        c("n_at_looks", "prior_sens", "prior_spec", "prior_prev") &&
        !is.list(x)
    ) {
      params[[key]] <- list(x)
    }
  }
  # Warn once for the grid and preserve the order of combinations and seeds.
  if (
    "n_mc" %in%
      names(params) &&
      !"method" %in% names(params) &&
      any(lengths(params$n_at_looks) > 1L)
  ) {
    warn_unused_draws()
    params$method <- "exact"
  }
  idx <- expand.grid(lapply(params, seq_along), KEEP.OUT.ATTRS = FALSE)
  if (evaluation == "numerical") {
    return(numerical_grid(params, idx, rules, compare))
  }

  seeds <- run_seeds(seed, nrow(idx))
  rows <- lapply(seq_len(nrow(idx)), function(i) {
    args <- Map(function(x, j) x[[j]], params, idx[i, ])
    args$seed <- seeds[i]
    fit <- do.call(multi_trial, args)
    estimates <- simulated_rules(fit, rules, compare)
    tibble::add_column(estimates, simulation = i, .before = 1)
  })
  do.call(rbind, rows)
}

numerical_grid <- function(params, idx, rules, compare) {
  # Within each prevalence the other settings occur in the same order.
  by_prev <- split(seq_len(nrow(idx)), idx$prev_true)
  defaults <- c(
    list(
      endpoint = "both",
      sens_pg = .8,
      spec_pg = .8,
      succ_sens = .95,
      succ_spec = .95,
      method = "exact"
    ),
    numerical_defaults()
  )
  rows <- lapply(seq_along(by_prev[[1]]), function(i) {
    ids <- vapply(by_prev, function(x) x[i], integer(1), USE.NAMES = FALSE)
    args <- defaults
    args[names(params)] <- Map(function(x, j) x[[j]], params, idx[ids[1], ])
    args$prev_true <- params$prev_true
    args$method <- match.arg(args$method, c("exact", "mc"))
    estimates <- lapply(seq_len(nrow(rules)), function(j) {
      design <- c(args, as.list(rules[j, ]))
      oc <- do.call(operating_characteristics, design)
      tibble::as_tibble(c(
        list(
          scenario = ids,
          sens_true = args$sens_true,
          spec_true = args$spec_true
        ),
        numerical_settings(design),
        as.list(oc)
      ))
    })
    do.call(rbind, estimates)
  })
  out <- do.call(rbind, rows)
  out <- out[order(out$scenario), , drop = FALSE]
  if (compare) {
    ref <- match(out$scenario, out$scenario)
    out$power_change <- out$power - out$power[ref]
    out$futility_change <- out$stop_futility - out$stop_futility[ref]
    out$n_saved <- out$n_avg[ref] - out$n_avg
    out$change_bound <- out$truncation_bound + out$truncation_bound[ref]
    out$change_bound[unique(ref)] <- 0
    out$n_saved_bound <- out$max_n * out$change_bound
  }
  out
}
