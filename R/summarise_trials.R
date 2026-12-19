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
#' With `details = TRUE`, the result is a list containing `summary` (the same data frame), `decisions` (counts by decision and sample size), and `trials` (one row per trial at stopping, including the decision).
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
  check_count(min_pos, "min_pos", 0)
  check_count(min_neg, "min_neg", 0)
  check_probability(fut, "fut")
  if (!is.logical(details) || length(details) != 1L || is.na(details)) {
    stop("details must be TRUE or FALSE")
  }
  if (
    !is.logical(print_table) || length(print_table) != 1L || is.na(print_table)
  ) {
    stop("print_table must be TRUE or FALSE")
  }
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

  enough_pos <- x$tp + x$fn >= min_pos
  enough_neg <- x$tn + x$fp >= min_neg
  eligible <- enough_pos & enough_neg
  final <- x$n == max(looks)
  success <- eligible
  if (args$endpoint != "spec") {
    success <- success & x$pp_sens >= args$succ_sens
  }
  if (args$endpoint != "sens") {
    success <- success & x$pp_spec >= args$succ_spec
  }
  prediction <- x[[paste0("ppp_succ_", args$endpoint)]]
  futile <- eligible & !final & !success & prediction < fut

  # Retain the first decision, or the final analysis if the trial continues.
  rows <- which(success | futile | final)
  rows <- rows[!duplicated(x$trial[rows])]
  out <- x[rows, , drop = FALSE]
  attr(out, "rng") <- NULL
  attr(out, "doRNG_version") <- NULL
  rownames(out) <- NULL
  won <- success[rows]
  stopped <- futile[rows]
  decision <- rep("no stopping", nrow(out))
  decision[!enough_pos[rows]] <- "no stopping - insufficient positive cases"
  decision[!enough_neg[rows]] <- "no stopping - insufficient negative cases"
  decision[!eligible[rows] & !enough_pos[rows] & !enough_neg[rows]] <-
    "no stopping - insufficient positive and negative cases"
  decision[won & !final[rows]] <- "early win"
  decision[won & final[rows]] <- "late win"
  decision[stopped] <- "stop for futility"
  out$decision <- decision

  mcse <- function(z) stats::sd(z) / sqrt(length(z))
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
    return(list(summary = summary, decisions = decisions, trials = out))
  }
  summary
}
