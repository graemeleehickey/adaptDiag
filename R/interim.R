#' Analyse a cumulative diagnostic table at one look
#'
#' Apply the stopping rules from [summarise_trials()] to an observed table. Supply cumulative counts at a planned look for a trial still open at that look.
#'
#' @param tp,tn,fp,fn Non-negative integer counts of true positives, true negatives, false positives, and false negatives. The reference-positive denominator is `tp + fn`.
#' @param n_max Planned maximum total sample size, at least the sum of the four counts.
#' @inheritParams multi_trial
#' @inheritParams summarise_trials
#' @param method Use `"exact"` (default) or `"mc"` for the predictive probability. Use the method and number of draws specified in the design.
#' @param seed Optional integer seed for Monte Carlo prediction at this look.
#' @details Success takes priority over futility. If either minimum is unmet, the trial continues until the next look or ends unsuccessfully at the final look. Predictions are for the posterior criteria at maximum enrolment, before applying count minima or subsequent interim decisions. No previous decisions are inferred from the table. The default Beta(0.1, 0.1) priors put most of their mass near zero and one. See [multi_trial()] for the posterior and predictive distributions.
#' @return A one-row data frame with the counts and estimates described in [multi_trial()], the total `n`, an `eligible` indicator, and the `decision`. Predictions are missing at maximum enrolment. A final `"no stopping"` decision denotes a trial ending without success.
#' @examples
#' analyse_interim(tp = 32, tn = 151, fp = 9, fn = 8, n_max = 400,
#'                 sens_pg = 0.70, spec_pg = 0.90, succ_sens = 0.985,
#'                 succ_spec = 0.985, min_pos = 30, min_neg = 50, fut = 0.05)
#' @export
analyse_interim <- function(
  tp,
  tn,
  fp,
  fn,
  n_max,
  endpoint = "both",
  sens_pg = 0.8,
  spec_pg = 0.8,
  prior_sens = c(0.1, 0.1),
  prior_spec = c(0.1, 0.1),
  prior_prev = c(0.1, 0.1),
  succ_sens = 0.95,
  succ_spec = 0.95,
  min_pos = 1,
  min_neg = 0,
  fut = 0,
  method = c("exact", "mc"),
  n_mc = 10000,
  seed = NULL
) {
  counts <- list(tp = tp, tn = tn, fp = fp, fn = fn)
  for (key in names(counts)) {
    check_count(counts[[key]], key, 0)
  }
  check_count(n_max, "n_max")
  n <- sum(unlist(counts))
  if (n < 1 || n > n_max) {
    stop("The total count must be between 1 and n_max")
  }
  check_rules(min_pos, min_neg, fut)
  check_endpoint(endpoint)
  if (endpoint == "sens") {
    spec_pg <- succ_spec <- 1
  }
  if (endpoint == "spec") {
    sens_pg <- succ_sens <- 1
  }
  check_analysis(
    sens_pg,
    spec_pg,
    succ_sens,
    succ_spec,
    prior_sens,
    prior_spec,
    prior_prev
  )
  method <- match.arg(method)
  if (!is.null(seed)) {
    check_count(seed, "seed", -.Machine$integer.max)
  }
  if (method == "mc" && n < n_max) {
    check_count(n_mc, "n_mc")
    if (!is.null(seed)) {
      state <- RNGseed()
      on.exit(RNGseed(state))
      set.seed(seed)
    }
  }
  design <- list(
    endpoint = endpoint,
    n_at_looks = unique(c(n, n_max)),
    sens_pg = sens_pg,
    spec_pg = spec_pg,
    succ_sens = succ_sens,
    succ_spec = succ_spec,
    prior_sens = prior_sens,
    prior_spec = prior_spec,
    prior_prev = prior_prev,
    method = method,
    n_mc = n_mc
  )
  x <- analyse_counts(counts, n, design, prediction_cutoffs(design))
  x$stage <- NULL
  data.frame(
    x,
    look_status(x, design, min_pos, min_neg, fut),
    stringsAsFactors = FALSE
  )
}

#' Minimum correct classifications for posterior success
#'
#' @param prior_sens,prior_spec Pairs of positive, finite beta prior shapes for sensitivity and specificity, respectively.
#' @param n_max Largest reference group size to tabulate, or maximum total recruitment to cover every possible reference split.
#' @inheritParams multi_trial
#' @details Each row concerns one endpoint and its own denominator. At total enrolment \eqn{n} with \eqn{m} reference positives, use the sensitivity row at \eqn{m} and the specificity row at \eqn{n-m}. Both thresholds must be met at the same look for joint success. Apply reference-count minima separately. These boundaries do not determine predictive futility.
#' @return A data frame giving the endpoint, reference count, and smallest number of correct classifications satisfying the posterior threshold. `NA` means that success is impossible at that count.
#' @examples
#' b <- stopping_boundaries(200, sens_pg = 0.70, spec_pg = 0.90,
#'                          succ_sens = 0.985, succ_spec = 0.985)
#' subset(b, (endpoint == "sens" & n_ref == 40) | (endpoint == "spec" & n_ref == 160))
#' @export
stopping_boundaries <- function(
  n_max,
  endpoint = "both",
  sens_pg = 0.8,
  spec_pg = 0.8,
  prior_sens = c(0.1, 0.1),
  prior_spec = c(0.1, 0.1),
  succ_sens = 0.95,
  succ_spec = 0.95
) {
  check_count(n_max, "n_max")
  check_endpoint(endpoint)
  boundary <- function(property, goal, threshold, prior) {
    check_probability(goal, paste0(property, "_pg"))
    check_probability(threshold, paste0("succ_", property))
    check_prior(prior, paste0("prior_", property))
    n_ref <- seq.int(0, n_max)
    cutoff <- required_correct(n_max, goal, threshold, prior)
    cutoff[cutoff > n_ref] <- NA_real_
    data.frame(
      endpoint = property,
      n_ref = n_ref,
      min_correct = cutoff,
      stringsAsFactors = FALSE
    )
  }
  rbind(
    if (endpoint != "spec") boundary("sens", sens_pg, succ_sens, prior_sens),
    if (endpoint != "sens") boundary("spec", spec_pg, succ_spec, prior_spec)
  )
}
