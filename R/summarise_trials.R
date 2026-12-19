#' Summarise operating characteristics and stopping decisions
#'
#' Apply binding futility and success rules to simulations from \code{\link{multi_trial}}. Reuse the same trials to compare minimum case counts and futility thresholds.
#'
#' @param data Result of \code{\link{multi_trial}}.
#' @param min_pos,min_neg Minimum numbers of reference positives and negatives required for any decision, including final success. Both are non-negative integers. Defaults of 1 and 0 retain the original rule for all endpoints. For specificity alone, consider \code{min_pos = 0} and a positive \code{min_neg}.
#' @param fut Probability in [0, 1]. At an eligible interim look without success, stop for binding futility if the predictive probability of meeting the selected endpoint criteria at maximum enrolment is strictly below this value. Zero disables futility.
#' @param details If \code{TRUE}, also return the stopping table and the decision for each trial.
#' @param print_table If \code{TRUE}, print counts by decision and sample size.
#'
#' @details At the first eligible look meeting all selected posterior thresholds, the trial succeeds. Success takes precedence over futility. A trial stopped for futility is unsuccessful even if the simulated final results would have met the success criteria. Trials still below either minimum at the final look are unsuccessful.
#'
#' For a sensitivity-only or specificity-only design the probability of success under the corresponding null measures type I error for that scenario. If both criteria must be met, the null holds whenever either test property is at or below its goal. Examine partial nulls, including cases where the other property is well above its goal.
#'
#' @return By default a one-row data frame containing the following estimates.
#' \describe{
#'   \item{\code{power}}{Proportion of trials achieving early or final success.}
#'   \item{\code{stop_futility}}{Proportion stopping for binding futility.}
#'   \item{\code{n_avg}}{Mean sample size at stopping.}
#'   \item{\code{sens}, \code{spec}}{Means of the trial-specific posterior medians at stopping.}
#'   \item{\code{mean_pos}}{Mean number of reference positives at stopping.}
#'   \item{\code{power_mcse}, \code{stop_futility_mcse}, \code{n_avg_mcse}}{Monte Carlo standard errors based on the sample standard deviation across trials divided by the square root of the number of trials. These are \code{NA} for one trial. A zero estimate for a rare outcome does not establish that it is impossible.}
#' }
#' With \code{details = TRUE}, the result is a list with \code{summary} (the same data frame), \code{decisions} (counts by decision and planned sample size), and \code{trials} (one row per trial at stopping, including the decision).
#'
#' @examples
#' fit <- multi_trial(
#'   sens_true = 0.90, spec_true = 0.95, prev_true = 0.20,
#'   n_at_looks = c(100, 200), n_trials = 20, method = "exact", seed = 123
#' )
#' result <- summarise_trials(fit, min_pos = 10, min_neg = 10, fut = 0.05,
#'                            details = TRUE, print_table = FALSE)
#' result$summary
#' result$decisions
#' @export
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

  # Keep the first decision in each trial, including every final non-success.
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
