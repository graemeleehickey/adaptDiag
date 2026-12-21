#' Compare stopping rules on the same trials
#'
#' Apply every combination of the supplied futility thresholds and reference-count minima to one simulation. The first combination is the reference.
#'
#' @param fit A result of [multi_trial()].
#' @param fut,min_pos,min_neg Vectors of stopping rules as in [summarise_trials()]. The first value of each defines the reference rule.
#' @details Differences and their Monte Carlo standard errors use paired trial outcomes. A positive `n_saved` denotes lower mean enrolment than the reference. A positive `power_change` or `futility_change` denotes a higher probability than the reference. Zero observed discordances do not establish equivalence.
#' @return A data frame with one row per rule, the operating characteristics from [summarise_trials()], paired contrasts and their Monte Carlo standard errors, and counts of successes gained and lost relative to the reference.
#' @examples
#' fit <- multi_trial(0.9, 0.95, 0.2, n_at_looks = c(50, 100),
#'                    method = "exact", n_trials = 20, seed = 42)
#' compare_rules(fit, fut = c(0, 0.05, 0.10), min_pos = c(5, 10))
#' @export
compare_rules <- function(fit, fut = 0, min_pos = 1, min_neg = 0) {
  rules <- rule_grid(fut, min_pos, min_neg)
  evaluate <- function(i) {
    summarise_trials(
      fit,
      fut = rules$fut[i],
      min_pos = rules$min_pos[i],
      min_neg = rules$min_neg[i],
      details = TRUE,
      print_table = FALSE
    )
  }
  reference <- evaluate(1)
  ref <- reference$trials
  rows <- lapply(seq_len(nrow(rules)), function(i) {
    current <- if (i == 1) reference else evaluate(i)
    z <- current$trials
    change <- is_win(z$decision) - is_win(ref$decision)
    futility <- (z$decision == "stop for futility") -
      (ref$decision == "stop for futility")
    saved <- ref$n - z$n
    data.frame(
      rules[i, ],
      current$summary,
      power_change = mean(change),
      power_change_mcse = mcse(change),
      futility_change = mean(futility),
      futility_change_mcse = mcse(futility),
      n_saved = mean(saved),
      n_saved_mcse = mcse(saved),
      gained = sum(change == 1),
      lost = sum(change == -1)
    )
  })
  do.call(rbind, rows)
}

rule_grid <- function(fut, min_pos, min_neg) {
  for (x in list(fut, min_pos, min_neg)) {
    if (!is.numeric(x) || !length(x) || !is.null(dim(x))) {
      stop("Supply non-empty vectors of stopping rules")
    }
  }
  rules <- expand.grid(
    fut = fut,
    min_pos = min_pos,
    min_neg = min_neg,
    KEEP.OUT.ATTRS = FALSE
  )
  for (i in seq_len(nrow(rules))) {
    check_rules(rules$min_pos[i], rules$min_neg[i], rules$fut[i])
  }
  rules
}

#' Simulate a grid of diagnostic trial scenarios
#'
#' @param sens_true,spec_true,prev_true Vectors of true sensitivity, specificity, and prevalence. Every combination is evaluated.
#' @param n_at_looks One vector of planned cumulative enrolments or a list of such vectors.
#' @param ... Further named arguments to [multi_trial()]. Supply vectors for alternative scalar settings and a list of pairs to vary a prior. Prediction is exact by default. Set `method = "mc"` for Monte Carlo prediction or `method = c("exact", "mc")` to include both methods in the grid.
#' @param seed Integer seed for the first simulation. Later simulations use consecutive seeds in grid order, with sensitivity varying fastest. Each row records its seed.
#' @inheritParams compare_rules
#' @details Each combination of simulation settings is run once. All stopping rules for that combination are applied to the same trials. Use [compare_rules()] for paired contrasts. Use [multi_trial()] with the recorded seed and settings to recover individual trial data.
#'
#' The grid always simulates trial data. The `method` argument controls prediction at interim analyses. Supplying `n_mc` without `method` gives one warning if any schedule includes an interim analysis. Prediction remains exact and each combination retains its own seed. To calculate operating characteristics without simulating trials, use [operating_characteristics()].
#' @return A tibble with one row per combination, including design settings, the simulation number, and the results from [trial_methods] returned by `glance()`.
#' @examples
#' grid <- sim_grid(c(0.8, 0.9), 0.95, c(0.1, 0.2), c(50, 100),
#'                  n_trials = 20, seed = 42, fut = c(0, 0.05))
#' grid[c("simulation", "seed", "sens_true", "prev_true", "fut", "power", "n_avg")]
#' @export
sim_grid <- function(
  sens_true,
  spec_true,
  prev_true,
  n_at_looks,
  ...,
  seed,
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
  check_sim_names(params)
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
  seeds <- run_seeds(seed, nrow(idx))
  rows <- lapply(seq_len(nrow(idx)), function(i) {
    args <- Map(function(x, j) x[[j]], params, idx[i, ])
    args$seed <- seeds[i]
    fit <- do.call(multi_trial, args)
    estimates <- lapply(seq_len(nrow(rules)), function(j) {
      glance(
        fit,
        fut = rules$fut[j],
        min_pos = rules$min_pos[j],
        min_neg = rules$min_neg[j]
      )
    })
    tibble::add_column(do.call(rbind, estimates), simulation = i, .before = 1)
  })
  do.call(rbind, rows)
}

check_sim_names <- function(params) {
  keys <- names(params)
  if (
    length(params) &&
      (is.null(keys) ||
        anyDuplicated(keys) ||
        !all(keys %in% names(formals(multi_trial))))
  ) {
    stop("Use unique, fully named multi_trial() arguments")
  }
}

run_seeds <- function(seed, runs) {
  check_count(seed, "seed", -.Machine$integer.max)
  if (as.double(seed) + runs - 1 > .Machine$integer.max) {
    stop("Choose a smaller seed for this many simulations")
  }
  as.double(seed) + (seq_len(runs) - 1)
}
