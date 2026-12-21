#' Compare stopping rules for a diagnostic trial
#'
#' Compare every combination of futility thresholds and reference-count minima with the first combination. Supply design parameters by name to calculate the differences numerically, or pass a simulation to compare decisions on the same trials.
#'
#' @param fit Optional result of [multi_trial()]. Supplying `fit` selects paired simulation comparisons. In this case, supply only the stopping rules.
#' @param fut,min_pos,min_neg Vectors of stopping rules as in [summarise_trials()]. The first value of each defines the reference rule.
#' @inheritParams oc_grid
#' @details With design inputs, the reference is taken separately within each scenario. The order of scenarios and rules is the same as in [oc_grid()]. With `evaluation = "simulation"`, each scenario is simulated once and all its rules are applied to the same trials.
#'
#' A positive `power_change` or `futility_change` denotes an increase in the probability of success or futility relative to the reference. Under a null scenario, `power_change` is the change in type I error. A positive `n_saved` denotes lower mean enrolment.
#'
#' Numerical evaluation uses differences of marginal probabilities and means. Apart from floating-point error, the absolute error in a probability difference is at most the sum of the two truncation bounds. Multiplying this sum by maximum enrolment gives the corresponding bound for `n_saved`. Both bounds are zero for the reference row.
#'
#' @return With design inputs, the rows of [oc_grid()] with `power_change`, `futility_change`, and `n_saved`. Numerical comparisons also give `change_bound` and `n_saved_bound` for the errors due to truncation.
#'
#' Simulation gives paired Monte Carlo standard errors and the counts of trials that gain or lose success relative to the reference (`gained` and `lost`). These counts cannot in general be obtained from the marginal probabilities. With `fit`, the original data frame of rules, [summarise_trials()] estimates, and paired comparisons is returned.
#' @examples
#' rules <- compare_rules(
#'   sens_true = 0.9, spec_true = 0.95, prev_true = c(0.2, 0.3),
#'   n_at_looks = c(50, 100), fut = c(0, 0.05, 0.10), min_pos = 5
#' )
#' rules[c("prev_true", "fut", "power", "power_change", "n_avg", "n_saved")]
#'
#' fit <- multi_trial(0.9, 0.95, 0.2, n_at_looks = c(50, 100),
#'                    n_trials = 20, seed = 42)
#' compare_rules(fit, fut = c(0, 0.05, 0.10), min_pos = c(5, 10))
#' @export
compare_rules <- function(
  fit = NULL,
  fut = 0,
  min_pos = 1,
  min_neg = 0,
  ...,
  sens_true = NULL,
  spec_true = NULL,
  prev_true = NULL,
  n_at_looks = NULL,
  evaluation = c("numerical", "simulation"),
  seed = NULL
) {
  rules <- rule_grid(fut, min_pos, min_neg)
  if (!is.null(fit)) {
    if (!missing(evaluation) && match.arg(evaluation) != "simulation") {
      stop("For numerical evaluation, supply design arguments instead of fit")
    }
    if (
      !missing(sens_true) ||
        !missing(spec_true) ||
        !missing(prev_true) ||
        !missing(n_at_looks) ||
        !missing(seed) ||
        ...length() > 0L
    ) {
      stop("With fit, supply only fut, min_pos, and min_neg")
    }
    return(simulated_rules(fit, rules, compare = TRUE, include_design = FALSE))
  }

  params <- list(
    sens_true = sens_true,
    spec_true = spec_true,
    prev_true = prev_true,
    n_at_looks = n_at_looks,
    ...
  )
  evaluate_grid(params, rules, match.arg(evaluation), seed, compare = TRUE)
}

simulated_rules <- function(fit, rules, compare, include_design = TRUE) {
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
    if (!compare) {
      return(glance(current))
    }
    z <- current$trials
    change <- is_win(z$decision) - is_win(ref$decision)
    futility <- (z$decision == "stop for futility") -
      (ref$decision == "stop for futility")
    saved <- ref$n - z$n
    contrasts <- data.frame(
      power_change = mean(change),
      power_change_mcse = mcse(change),
      futility_change = mean(futility),
      futility_change_mcse = mcse(futility),
      n_saved = mean(saved),
      n_saved_mcse = mcse(saved),
      gained = sum(change == 1),
      lost = sum(change == -1)
    )
    if (include_design) {
      tibble::add_column(glance(current), contrasts)
    } else {
      data.frame(rules[i, ], current$summary, contrasts)
    }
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
#' This function retains the original simulation interface and is equivalent to [oc_grid()] with `evaluation = "simulation"`.
#'
#' @param sens_true,spec_true,prev_true Vectors of true sensitivity, specificity, and prevalence. Every combination is evaluated.
#' @param n_at_looks One vector of planned cumulative enrolments or a list of such vectors.
#' @param ... Further named arguments to [multi_trial()]. Supply vectors for alternative scalar settings and a list of pairs to vary a prior. Prediction is exact by default. Set `method = "mc"` for Monte Carlo prediction or `method = c("exact", "mc")` to include both methods in the grid.
#' @param seed Integer seed for the first simulation. Later simulations use consecutive seeds in grid order, with sensitivity varying fastest. Each row records its seed.
#' @inheritParams compare_rules
#' @details Each combination of simulation settings is run once. All stopping rules for that combination are applied to the same trials. Use [compare_rules()] for paired contrasts. Use [multi_trial()] with the recorded seed and settings to recover individual trial data.
#'
#' The grid always simulates trial data. The `method` argument controls prediction at interim analyses. Supplying `n_mc` without `method` gives one warning if any schedule includes an interim analysis. Prediction remains exact and each combination retains its own seed. For numerical evaluation of a grid use [oc_grid()].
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
  oc_grid(
    sens_true,
    spec_true,
    prev_true,
    n_at_looks,
    ...,
    evaluation = "simulation",
    seed = seed,
    fut = fut,
    min_pos = min_pos,
    min_neg = min_neg
  )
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
