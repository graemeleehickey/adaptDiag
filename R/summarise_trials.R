#' @title Summarise operating characteristics and stopping decisions
#'
#' @description Apply the success and binding futility rules to simulations from [multi_trial()]. The same simulations can be used to compare futility thresholds and minimum reference counts.
#'
#' @param data A list returned by [multi_trial()].
#' @param min_pos,min_neg Minimum numbers of reference positives and negatives required for a decision, including success at the final analysis. Both must be non-negative integers. The defaults are `min_pos = 1` and `min_neg = 0` for all designs. For specificity alone, consider setting `min_pos = 0` and specifying a positive `min_neg`.
#' @param fut Futility threshold in \eqn{[0, 1]}. At an eligible interim analysis, stop for futility if the predictive probability of success at the maximum sample size is strictly below `fut` and the success criterion has not been met. The default `fut = 0` disables futility stopping.
#' @param details If `TRUE`, return the decision counts and trial-level results in addition to the summary.
#' @param print_table If `TRUE` (the default), print the number of trials by decision and sample size.
#'
#' @details The trial succeeds at the first analysis meeting the minimum reference counts and all posterior probability thresholds. Success takes precedence over futility. A trial stopped for futility is unsuccessful, even if it would have succeeded later. A trial that fails to attain either minimum count by the final analysis is also unsuccessful.
#'
#' The proportion of successful trials estimates power under the alternative and the type I error rate under a specified null scenario. With co-primary endpoints, the null hypothesis holds if either sensitivity or specificity is at or below its goal. Include scenarios with one endpoint at its goal and the other well above its goal when assessing type I error.
#'
#' @return By default, a data frame with one row and the following columns.
#'
#' * `power` is the proportion of trials that succeed at an interim or final analysis.
#' * `stop_futility` is the proportion of trials stopped for futility.
#' * `n_avg` is the mean sample size at stopping.
#' * `sens` and `spec` are the means of the trial-specific posterior medians of sensitivity and specificity at stopping.
#' * `mean_pos` is the mean number of reference positives at stopping.
#' * `power_mcse`, `stop_futility_mcse`, and `n_avg_mcse` give the corresponding Monte Carlo standard errors. Each is the sample standard deviation across trials divided by the square root of the number of trials, or `NA` for one trial. For rare outcomes, the estimate can be zero if no events are observed.
#'
#' With `details = TRUE`, the result is an `adapt_diag_summary` list containing `summary` (the same data frame), `decisions` (counts by decision and sample size), and `trials` (one row per trial at stopping, including the decision). The `simulation` and `rules` components retain the original simulation and stopping rules for [trial_methods] and [trial_plots].
#'
#' @export
#'
#' @examples
#' fit <- multi_trial(
#'   sens_true = 0.90,
#'   spec_true = 0.95,
#'   prev_true = 0.20,
#'   n_at_looks = c(100, 200),
#'   n_trials = 20,
#'   method = "exact",
#'   seed = 123
#' )
#' result <- summarise_trials(
#'   fit,
#'   min_pos = 10,
#'   min_neg = 10,
#'   fut = 0.05,
#'   details = TRUE,
#'   print_table = FALSE
#' )
#' result$summary
#' result$decisions
summarise_trials <- function(
  data,
  min_pos = 1,
  fut = 0,
  min_neg = 0,
  details = FALSE,
  print_table = TRUE
) {
  check_rules(min_pos, min_neg, fut)
  check_flag(details, "details")
  check_flag(print_table, "print_table")
  if (!is.list(data) || !is.data.frame(data$sims) || !is.list(data$args)) {
    stop("data must be the result of multi_trial()")
  }

  x <- data$sims
  args <- data$args
  looks <- args$n_at_looks
  if (
    nrow(x) != length(looks) * args$n_trials ||
      !all(x$trial == rep(seq_len(args$n_trials), each = length(looks))) ||
      !all(x$n == rep(looks, args$n_trials)) ||
      !all(x$tp + x$tn + x$fp + x$fn == x$n)
  ) {
    stop("Expected one complete, ordered row per trial and planned look")
  }

  status <- look_status(x, args, min_pos, min_neg, fut)
  # The first decision includes any final non-success.
  rows <- which(status$decision != "continue")
  rows <- rows[!duplicated(x$trial[rows])]
  out <- x[rows, , drop = FALSE]
  attr(out, "rng") <- NULL
  attr(out, "doRNG_version") <- NULL
  rownames(out) <- NULL
  decision <- out$decision <- status$decision[rows]
  won <- is_win(decision)
  stopped <- decision == "stop for futility"
  summary <- data.frame(
    power = mean(won),
    stop_futility = mean(stopped),
    n_avg = mean(out$n),
    sens = mean(out$sens_hat),
    spec = mean(out$spec_hat),
    mean_pos = mean(out$tp + out$fn),
    power_mcse = mcse(won),
    stop_futility_mcse = mcse(stopped),
    n_avg_mcse = mcse(out$n)
  )

  decisions <- table(decision, n = factor(out$n, levels = looks))
  if (print_table) {
    print(decisions)
  }
  if (details) {
    rules <- list(min_pos = min_pos, min_neg = min_neg, fut = fut)
    return(structure(
      list(
        summary = summary,
        decisions = decisions,
        trials = out,
        simulation = data,
        rules = rules
      ),
      class = "adapt_diag_summary"
    ))
  }
  summary
}

mcse <- function(z) stats::sd(z) / sqrt(length(z))

is_win <- function(decision) decision %in% c("early win", "late win")

look_status <- function(x, args, min_pos, min_neg, fut) {
  pos <- x$tp + x$fn >= min_pos
  neg <- x$tn + x$fp >= min_neg
  eligible <- pos & neg
  final <- x$n == max(args$n_at_looks)
  success <- eligible
  if (args$endpoint != "spec") {
    success <- success &
      posterior_success(x$pp_sens, args$sens_pg, args$succ_sens)
  }
  if (args$endpoint != "sens") {
    success <- success &
      posterior_success(x$pp_spec, args$spec_pg, args$succ_spec)
  }
  prediction <- x[[paste0("ppp_succ_", args$endpoint)]]
  futile <- eligible & !final & !success & prediction < fut

  decision <- rep("continue", nrow(x))
  decision[final] <- "no stopping"
  decision[final & !pos] <- "no stopping - insufficient positive cases"
  decision[final & !neg] <- "no stopping - insufficient negative cases"
  decision[
    final & !pos & !neg
  ] <- "no stopping - insufficient positive and negative cases"
  decision[success & !final] <- "early win"
  decision[success & final] <- "late win"
  decision[futile] <- "stop for futility"
  list(eligible = eligible, decision = decision)
}
