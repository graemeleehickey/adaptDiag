#' Inspect simulations and summarise operating characteristics
#'
#' `summary()` applies stopping rules to a simulation. The result is the same as [summarise_trials()] with `details = TRUE` and `print_table = FALSE`. Methods for a detailed result reuse its stored rules.
#'
#' @param object,x A simulation from [multi_trial()] or its detailed summary.
#' @inheritParams summarise_trials
#' @param conf.int Include pointwise confidence intervals for Monte Carlo estimates.
#' @param conf.level Confidence level for each interval.
#' @param ... For simulations, additional arguments to `summary()` specify the stopping rules. Unused arguments to detailed summaries are rejected.
#' @details `tidy()` reports Monte Carlo standard errors across independent trials. Optional intervals are exact binomial intervals for probabilities and approximate Student t intervals for means. With one trial, standard errors and intervals for means are missing. These intervals describe simulation uncertainty. The trial-specific credible intervals are available in `augment()`.
#'
#' `glance()` includes the effective design, stopping rules, and operating characteristics. The priors and look schedule occupy list columns. The column `power` estimates the success probability, including under null scenarios where it estimates type I error.
#'
#' `augment()` keeps all planned looks. The last observed row for each trial has `.stopped = TRUE`, including final non-success. For later simulated looks `.after_stop = TRUE` and both `.eligible` and `.decision` are missing.
#'
#' @return Printing returns the input invisibly. `summary()` returns an `adapt_diag_summary`. The three broom methods return tibbles with one row per operating characteristic (`tidy`), per design (`glance`), or per trial and look (`augment`).
#' @examples
#' fit <- multi_trial(0.9, 0.95, 0.2, n_at_looks = c(50, 100),
#'                    n_trials = 20, method = "exact", seed = 42)
#' fit
#' result <- summary(fit, min_pos = 5, fut = 0.05)
#' result
#' tidy(result, conf.int = TRUE)
#' glance(result)
#' head(augment(result)[c("trial", "n", ".eligible", ".decision", ".after_stop")])
#' @name trial_methods
NULL

#' @rdname trial_methods
#' @importFrom generics tidy
#' @export
generics::tidy

#' @rdname trial_methods
#' @importFrom generics glance
#' @export
generics::glance

#' @rdname trial_methods
#' @importFrom generics augment
#' @export
generics::augment

#' @rdname trial_methods
#' @export
print.adapt_diag_sim <- function(x, ...) {
  a <- x$args
  cat("Diagnostic trial simulation (", a$endpoint, ")\n", sep = "")
  cat(
    "Trials:",
    a$n_trials,
    "  Planned enrolment:",
    paste(a$n_at_looks, collapse = ", "),
    "\n"
  )
  cat(
    "True sensitivity:",
    a$sens_true,
    "  Specificity:",
    a$spec_true,
    "  Prevalence:",
    a$prev_true,
    "\n"
  )
  if (a$endpoint != "spec") {
    cat(
      "Sensitivity goal:",
      a$sens_pg,
      "  Posterior threshold:",
      a$succ_sens,
      "\n"
    )
  }
  if (a$endpoint != "sens") {
    cat(
      "Specificity goal:",
      a$spec_pg,
      "  Posterior threshold:",
      a$succ_spec,
      "\n"
    )
  }
  if (length(a$n_at_looks) > 1L) {
    cat(
      "Prediction:",
      a$method,
      if (a$method == "mc") paste("with", a$n_mc, "draws"),
      "\n"
    )
  }
  if (!is.null(a$seed)) {
    cat("Seed:", a$seed, "\n")
  }
  invisible(x)
}

#' @rdname trial_methods
#' @export
print.adapt_diag_summary <- function(x, ...) {
  print.adapt_diag_sim(x$simulation)
  cat(
    "Minimum positives:",
    x$rules$min_pos,
    "  Minimum negatives:",
    x$rules$min_neg,
    "  Futility:",
    x$rules$fut,
    "\n\n"
  )
  print(x$decisions)
  cat("\n")
  print(x$summary, row.names = FALSE, ...)
  invisible(x)
}

check_unused <- function(...) {
  if (length(list(...))) {
    stop("Unused arguments. Apply new rules to the original simulation.")
  }
}

#' @rdname trial_methods
#' @export
summary.adapt_diag_sim <- function(
  object,
  min_pos = 1,
  fut = 0,
  min_neg = 0,
  ...
) {
  check_unused(...)
  summarise_trials(
    object,
    min_pos = min_pos,
    min_neg = min_neg,
    fut = fut,
    details = TRUE,
    print_table = FALSE
  )
}

#' @rdname trial_methods
#' @export
summary.adapt_diag_summary <- function(object, ...) {
  check_unused(...)
  object
}

#' @rdname trial_methods
#' @export
glance.adapt_diag_sim <- function(x, ...) glance(summary(x, ...))

#' @rdname trial_methods
#' @export
glance.adapt_diag_summary <- function(x, ...) {
  check_unused(...)
  args <- x$simulation$args
  for (key in c("n_at_looks", "prior_sens", "prior_spec", "prior_prev")) {
    args[[key]] <- list(args[[key]])
  }
  if (is.null(args$seed)) {
    args$seed <- NA_integer_
  }
  if (is.null(args$n_mc)) {
    args$n_mc <- NA_integer_
  }
  counts <- list(
    max_n = max(x$simulation$args$n_at_looks),
    successes = sum(is_win(x$trials$decision)),
    early_success = mean(x$trials$decision == "early win")
  )
  tibble::as_tibble(c(args, x$rules, counts, as.list(x$summary)))
}

#' @rdname trial_methods
#' @export
tidy.adapt_diag_sim <- function(x, conf.int = FALSE, conf.level = 0.95, ...) {
  tidy(summary(x, ...), conf.int = conf.int, conf.level = conf.level)
}

#' @rdname trial_methods
#' @export
tidy.adapt_diag_summary <- function(
  x,
  conf.int = FALSE,
  conf.level = 0.95,
  ...
) {
  check_unused(...)
  check_flag(conf.int, "conf.int")
  check_probability(conf.level, "conf.level", open = TRUE)
  z <- x$trials
  samples <- list(
    power = is_win(z$decision),
    stop_futility = z$decision == "stop for futility",
    n_avg = z$n,
    sens = z$sens_hat,
    spec = z$spec_hat,
    mean_pos = z$tp + z$fn
  )
  out <- tibble::tibble(
    term = names(samples),
    estimate = unname(vapply(samples, mean, numeric(1))),
    std.error = unname(vapply(samples, mcse, numeric(1)))
  )
  if (conf.int) {
    n <- nrow(z)
    intervals <- vapply(
      samples,
      function(values) {
        if (is.logical(values)) {
          return(as.numeric(
            stats::binom.test(sum(values), n, conf.level = conf.level)$conf.int
          ))
        }
        if (n == 1L) {
          return(c(NA_real_, NA_real_))
        }
        mean(values) +
          c(-1, 1) *
            stats::qt((1 - conf.level) / 2, n - 1, lower.tail = FALSE) *
            mcse(values)
      },
      numeric(2)
    )
    out$conf.low <- unname(intervals[1, ])
    out$conf.high <- unname(intervals[2, ])
  }
  out
}

#' @rdname trial_methods
#' @export
augment.adapt_diag_sim <- function(x, ...) augment(summary(x, ...))

#' @rdname trial_methods
#' @export
augment.adapt_diag_summary <- function(x, ...) {
  check_unused(...)
  sims <- x$simulation$sims
  stop_n <- x$trials$n[sims$trial]
  pos <- sims$tp + sims$fn
  neg <- sims$tn + sims$fp
  eligible <- pos >= x$rules$min_pos & neg >= x$rules$min_neg
  after <- sims$n > stop_n
  eligible[after] <- NA
  decision <- ifelse(
    sims$n == stop_n,
    x$trials$decision[sims$trial],
    "continue"
  )
  decision[after] <- NA_character_
  tibble::add_column(
    tibble::as_tibble(sims),
    .eligible = eligible,
    .decision = decision,
    .stopped = sims$n == stop_n,
    .after_stop = after
  )
}

#' Bias, root mean squared error, and coverage at stopping
#'
#' @param x A simulation or detailed trial summary.
#' @param ... Stopping rules passed to `summary()` for a simulation.
#' @details All trials contribute once at their actual stopping look, including trials ending in futility or with too few reference cases. Estimates are posterior medians. Coverage is the proportion of equal-tailed 95% credible intervals containing the true value, including equality. If a reference group is empty its posterior is the prior.
#' @return A data frame with one row for sensitivity and one for specificity. Bias is the mean estimate minus the true value. The reported Monte Carlo standard errors are for bias and coverage.
#' @examples
#' fit <- multi_trial(0.9, 0.95, 0.2, n_at_looks = c(50, 100),
#'                    method = "exact", n_trials = 20, seed = 42)
#' estimate_bias(fit, min_pos = 5, fut = 0.05)
#' @export
estimate_bias <- function(x, ...) {
  if (!inherits(x, c("adapt_diag_sim", "adapt_diag_summary"))) {
    stop("Supply a simulation or detailed summary")
  }
  result <- summary(x, ...)
  z <- result$trials
  assess <- function(property) {
    truth <- result$simulation$args[[paste0(property, "_true")]]
    errors <- z[[paste0(property, "_hat")]] - truth
    covered <- z[[paste0(property, "_CrI2.5")]] <= truth &
      z[[paste0(property, "_CrI97.5")]] >= truth
    data.frame(
      endpoint = property,
      truth = truth,
      bias = mean(errors),
      bias_mcse = mcse(errors),
      rmse = sqrt(mean(errors^2)),
      coverage = mean(covered),
      coverage_mcse = mcse(covered),
      stringsAsFactors = FALSE
    )
  }
  rbind(assess("sens"), assess("spec"))
}
