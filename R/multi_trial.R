#' @title Simulate Bayesian adaptive diagnostic trials
#'
#' @description Simulate paired results for an index test and a reference standard. The analysis is performed at every planned look, including those after a potential stopping decision. Use [summarise_trials()] to compare stopping rules on the same simulated trials.
#'
#' @param sens_true,spec_true True sensitivity and specificity of the index test, each in \eqn{[0, 1]}.
#' @param prev_true Prevalence, defined as the probability of a positive reference test, in \eqn{[0, 1]}.
#' @param endpoint Use `"sens"` for sensitivity, `"spec"` for specificity, or `"both"` (the default) for co-primary endpoints. With co-primary endpoints, both success criteria must be met at the same analysis.
#' @param sens_pg,spec_pg Performance goals for sensitivity and specificity, each in \eqn{[0, 1]}. For a single endpoint, the unused goal and success threshold are set to 1, giving zero probability of success for that endpoint.
#' @param prior_sens,prior_spec,prior_prev Positive, finite shape parameters for the independent beta priors on sensitivity, specificity, and prevalence, respectively. Each pair defaults to `c(0.1, 0.1)`. See Details.
#' @param succ_sens,succ_spec Minimum posterior probabilities that sensitivity and specificity exceed their respective performance goals. Each threshold lies in \eqn{[0, 1]} and applies at every analysis. A threshold of 0 is always met. A threshold of 1 is met only for a goal of 0, even if a posterior probability rounds to 1.
#' @param n_at_looks Strictly increasing vector of positive integers giving the cumulative sample size at each analysis. The last value is the maximum sample size. A single value specifies a fixed sample size.
#' @param n_mc Number of predictive draws per interim analysis. Must be a positive integer for Monte Carlo prediction. Ignored for exact prediction or a single analysis.
#' @param n_trials Number of independent trials to simulate. Must be a positive integer.
#' @param seed Optional integer seed for the simulations. The default `NULL` uses the current random number generator state.
#' @param ncores Maximum number of workers. The default is `1L` for sequential simulation. The number of workers cannot exceed `n_trials`.
#' @param method Use `"exact"` (default) to sum over the beta-binomial distributions or `"mc"` for Monte Carlo prediction. Both methods simulate the observed trial data. If an interim analysis is planned, supplying `n_mc` without `method` gives a warning and retains exact prediction.
#'
#' @details Both test results are assumed to be available for each participant at analysis. Reference status follows a Bernoulli distribution with probability `prev_true`. The probability of correct classification is `sens_true` for reference positives and `spec_true` for reference negatives.
#'
#' Let \eqn{\theta} denote sensitivity or specificity, and let \eqn{x} of the \eqn{m} participants in the corresponding reference group be correctly classified. With a \eqn{\mathrm{Beta}(a,b)} prior, the posterior distribution is
#' \deqn{\theta \mid x,m \sim \mathrm{Beta}(a+x,b+m-x).}
#' The success criterion is \eqn{P(\theta > g \mid x,m) \ge c}, where \eqn{g} is the performance goal and \eqn{c} is the posterior probability threshold.
#'
#' The default Beta(0.1, 0.1) prior assigns approximately 64% of its mass below 0.01 or above 0.99. For comparison, the Jeffreys prior for a binomial probability is Beta(0.5, 0.5), and the uniform prior is Beta(1, 1). The choice of prior is particularly important when a reference group is small. If the group is empty, the posterior equals the prior.
#'
#' @section Predictive probability of success:
#' Suppose that \eqn{y} of the first \eqn{n} participants are reference positive and that a further \eqn{r} participants would be recruited by the final analysis. The predictive distribution of the number of additional reference positives is
#' \deqn{K \mid y,n \sim \mathrm{BetaBinomial}(r,a_0+y,b_0+n-y),}
#' where \eqn{a_0} and \eqn{b_0} are the prior shape parameters for prevalence. Conditional on \eqn{K=k}, the additional numbers of true positives and true negatives are independent beta-binomial random variables with sizes \eqn{k} and \eqn{r-k} and the corresponding posterior shape parameters.
#'
#' For each possible final denominator, the exact calculation identifies the minimum number of correct classifications required for success. Let \eqn{S_k} and \eqn{C_k} denote the conditional probabilities of meeting the sensitivity and specificity criteria, respectively, given \eqn{K=k}. The joint predictive probability of success at the maximum sample size is
#' \deqn{\sum_{k=0}^{r} P(K=k \mid y,n) S_k C_k.}
#' As both endpoints depend on the same reference count, multiplying the marginal predictive probabilities generally gives a different result.
#'
#' Within a simulation, exact prediction reuses the weights for a given analysis and reference-positive count. It also reuses the conditional probabilities when the number of errors for that endpoint is the same. Each worker stores up to 64 MiB of numeric values in at most 32,768 entries, excluding R object overhead. The stored values are discarded after the simulation.
#'
#' Monte Carlo prediction uses paired draws from the same predictive distributions. When there are enough draws to justify calculating the success cutoffs in advance, each draw is assessed against the minimum correct count for its final denominator. Otherwise the posterior probabilities are calculated directly. Monte Carlo error near the futility threshold can affect the stopping decision. Use the same method and, where applicable, the same number of predictive draws when calibrating and evaluating a design.
#'
#' The prediction assumes recruitment continues to the maximum sample size, irrespective of subsequent interim decisions. The minimum reference counts specified in [summarise_trials()] determine when a decision can be made. Once attained, these minima remain satisfied at all later analyses.
#'
#' @section Random number streams:
#' Each simulated trial has its own random number stream. For a given seed and random number generator settings, sequential and parallel simulations give identical results. For parallel simulation, the function starts a local socket cluster and closes it on completion.
#'
#' @return An `adapt_diag_sim` list returned invisibly with the original `call`, the argument values used (`args`), and a data frame (`sims`) with one row per trial at each analysis. The columns of `sims` are described below.
#'
#' * `trial`, `stage`, and `n` identify the trial, analysis number, and cumulative sample size, respectively.
#' * `tp`, `tn`, `fp`, and `fn` give the cumulative numbers of true positives, true negatives, false positives, and false negatives.
#' * `pp_sens` and `pp_spec` are the posterior probabilities of exceeding the respective performance goals.
#' * `ppp_succ_sens`, `ppp_succ_spec`, and `ppp_succ_both` are the predictive probabilities of success for sensitivity, specificity, and both endpoints jointly. All three are `NA` at the final analysis.
#' * `sens_hat` and `spec_hat` are the posterior medians of sensitivity and specificity.
#' * `sens_CrI2.5` and `sens_CrI97.5` give the limits of the equal-tailed 95% credible interval for sensitivity. `spec_CrI2.5` and `spec_CrI97.5` give the corresponding limits for specificity.
#'
#' @seealso [operating_characteristics()] for numerical evaluation without simulation, [summarise_trials()] for stopping decisions, [trial_methods] for summaries and broom methods, [trial_plots] for plots, and [compare_rules()] to compare stopping rules.
#'
#' @importFrom extraDistr dbbinom pbbinom rbbinom
#' @importFrom rngtools RNGseed RNGseq
#' @importFrom stats pbeta qbeta rbinom
#' @export
#'
#' @examples
#' fit <- multi_trial(
#'   sens_true = 0.90,
#'   spec_true = 0.95,
#'   prev_true = 0.20,
#'   n_at_looks = c(100, 200),
#'   n_trials = 10,
#'   seed = 123
#' )
#' head(fit$sims)
#' summarise_trials(fit, min_pos = 15, fut = 0.05)
#'
#' # Simulate the same trials with Monte Carlo prediction at the interim analysis.
#' mc <- multi_trial(
#'   0.90, 0.95, 0.20, n_at_looks = c(100, 200),
#'   n_trials = 10, seed = 123, method = "mc", n_mc = 10000
#' )
#' summarise_trials(mc, min_pos = 15, fut = 0.05)
multi_trial <- function(
  sens_true,
  spec_true,
  prev_true,
  endpoint = "both",
  sens_pg = 0.8,
  spec_pg = 0.8,
  prior_sens = c(0.1, 0.1),
  prior_spec = c(0.1, 0.1),
  prior_prev = c(0.1, 0.1),
  succ_sens = 0.95,
  succ_spec = 0.95,
  n_at_looks,
  n_mc = 10000,
  n_trials = 1000,
  seed = NULL,
  ncores = 1L,
  method = c("exact", "mc")
) {
  Call <- match.call()
  if (
    !is.character(endpoint) ||
      length(endpoint) != 1L ||
      !endpoint %in% c("both", "sens", "spec")
  ) {
    stop("endpoint should be either 'both', 'sens', or 'spec'")
  }
  if (missing(sens_true) || missing(spec_true) || missing(prev_true)) {
    stop(
      "True values must be provided for sensitivity, specificity, and prevalence"
    )
  }
  check_probability(sens_true, "sens_true")
  check_probability(spec_true, "spec_true")
  check_probability(prev_true, "prev_true")
  if (is.null(prior_sens) || is.null(prior_spec) || is.null(prior_prev)) {
    stop(
      "Prior distribution parameters must be provided for sensitivity, specificity, and prevalence"
    )
  }

  if (endpoint == "sens") {
    if (!missing(spec_pg) && !is.null(spec_pg)) {
      warning("spec_pg is being ignored")
    }
    spec_pg <- succ_spec <- 1
  } else if (endpoint == "spec") {
    if (!missing(sens_pg) && !is.null(sens_pg)) {
      warning("sens_pg is being ignored")
    }
    sens_pg <- succ_sens <- 1
  }
  if (is.null(sens_pg) || is.null(spec_pg)) {
    stop("Missing performance goal argument")
  }
  if (is.null(succ_sens) || is.null(succ_spec)) {
    stop("Missing probability threshold argument")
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

  if (missing(n_at_looks)) {
    stop("Supply n_at_looks")
  }
  check_looks(n_at_looks)
  n_at_looks <- unname(n_at_looks)
  check_count(n_trials, "n_trials")
  if (missing(method) && !missing(n_mc) && length(n_at_looks) > 1L) {
    warn_unused_draws()
  }
  method <- match.arg(method)
  if (method == "mc" && length(n_at_looks) > 1L) {
    check_count(n_mc, "n_mc")
  } else {
    n_mc <- NULL
  }
  if (!is.null(seed)) {
    check_count(seed, "seed", minimum = -.Machine$integer.max)
  }
  check_count(ncores, "ncores", minimum = 0)
  if (ncores == 0) {
    warning("Must use at least 1 core... setting ncores = 1")
    ncores <- 1L
  }
  ncores <- min(ncores, n_trials)

  design <- list(
    sens_true = sens_true,
    spec_true = spec_true,
    prev_true = prev_true,
    endpoint = endpoint,
    sens_pg = sens_pg,
    spec_pg = spec_pg,
    prior_sens = prior_sens,
    prior_spec = prior_spec,
    prior_prev = prior_prev,
    succ_sens = succ_sens,
    succ_spec = succ_spec,
    n_at_looks = n_at_looks,
    n_mc = n_mc,
    n_trials = n_trials,
    seed = seed,
    ncores = ncores,
    method = method
  )

  cutoffs <- prediction_cutoffs(design, n_trials)
  if (method == "exact" && length(n_at_looks) > 1L && n_trials > ncores) {
    cutoffs$cache <- prediction_cache()
  }

  # Retain the trial streams used by doRNG in version 0.1.1.
  # Without a seed, the call advances the random number generator.
  if (is.null(RNGseed())) {
    rngtools::getRNG()
  }
  streams <- RNGseq(n_trials, seed = seed, simplify = FALSE)
  state <- RNGseed()
  on.exit(RNGseed(state), add = TRUE)
  if (ncores > 1L) {
    cl <- parallel::makePSOCKcluster(ncores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    # Resolve .libPaths on each worker so the change persists there.
    parallel::clusterCall(cl, ".libPaths", .libPaths())
    trials <- parallel::parLapply(cl, streams, single_trial, design, cutoffs)
  } else {
    trials <- lapply(streams, single_trial, design, cutoffs)
  }
  sims <- do.call(rbind, trials)
  sims$trial <- rep(seq_len(n_trials), each = length(n_at_looks))
  attr(sims, "rng") <- streams
  invisible(structure(
    list(sims = sims, call = Call, args = design),
    class = "adapt_diag_sim"
  ))
}

warn_unused_draws <- function() {
  warning(
    'Exact prediction is now the default. Ignoring n_mc. Set method = "mc" to use Monte Carlo prediction.',
    call. = FALSE
  )
}
