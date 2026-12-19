#' Simulate Bayesian adaptive diagnostic trials
#'
#' Simulate a new diagnostic test against a reference standard and analyse all planned looks, including those after a potential stop. Use \code{\link{summarise_trials}} to apply the stopping rules to the same simulated trials.
#'
#' @param sens_true,spec_true True sensitivity and specificity of the new test, each in [0, 1].
#' @param prev_true Probability of a positive reference test, in [0, 1].
#' @param endpoint Use \code{"sens"} for sensitivity, \code{"spec"} for specificity, or \code{"both"} to require both criteria at the same look.
#' @param sens_pg,spec_pg Performance goals in [0, 1]. For a single endpoint the unused goal and threshold are set to 1, and the corresponding probabilities of success are zero.
#' @param prior_sens,prior_spec,prior_prev Each is a pair of positive, finite shape parameters for an independent beta prior on sensitivity, specificity, or prevalence. The default Beta(0.1, 0.1) puts about 64\% of its mass below 0.01 or above 0.99. The binomial Jeffreys prior is Beta(0.5, 0.5), and Beta(1, 1) is uniform. Assess sensitivity to the prior when a reference group is small or absent.
#' @param succ_sens,succ_spec Minimum posterior probabilities for sensitivity and specificity to exceed their respective goals, each in [0, 1]. The same thresholds apply at interim and final analyses.
#' @param n_at_looks Strictly increasing positive integer cumulative sample sizes. The last value gives the maximum sample size. Supply one value for a fixed design.
#' @param n_mc Positive integer number of predictive draws per interim look when \code{method = "mc"}. Ignored for exact prediction and fixed designs.
#' @param n_trials Positive integer number of independent trials.
#' @param seed Optional integer seed for the trial streams. The default \code{NULL} uses the current random number state.
#' @param ncores Number of workers. The default is one. At most one worker is used per trial.
#' @param method Use \code{"mc"} for Monte Carlo prediction or \code{"exact"} to sum over the beta-binomial distributions. Both methods simulate the observed trial data.
#'
#' @details
#' Each participant has both test results available at their scheduled look. Reference status follows a Bernoulli distribution with probability \code{prev_true}. The probability of correct classification is \code{sens_true} for reference positives and \code{spec_true} for reference negatives.
#'
#' For a test property \eqn{\theta \sim \mathrm{Beta}(a,b)}, let \eqn{x} of \eqn{m} participants in the relevant reference group be correctly classified. Then
#' \deqn{\theta \mid x,m \sim \mathrm{Beta}(a+x,b+m-x).}
#' The endpoint criterion is met when \eqn{P(\theta > g \mid x,m) \ge c}, where \eqn{g} is the goal and \eqn{c} is the success threshold. If a group is empty, the posterior equals the prior.
#'
#' @section Predictive probability of success:
#' At a look with \eqn{y} reference positives among \eqn{n} participants and \eqn{r} participants remaining, the number of additional reference positives follows
#' \deqn{K \mid y,n \sim \mathrm{BetaBinomial}(r,a_0+y,b_0+n-y),}
#' where \eqn{a_0,b_0} are the prevalence prior shapes. Given \eqn{K=k}, the additional true positive and true negative counts are independent beta-binomial variables with sizes \eqn{k} and \eqn{r-k} and the respective posterior shapes.
#'
#' The exact calculation finds the minimum correct count for each possible final denominator. If \eqn{S_k} and \eqn{C_k} are the conditional probabilities of meeting the two criteria at maximum enrolment, the joint predictive probability is
#' \deqn{\sum_{k=0}^{r} P(K=k \mid y,n) S_k C_k.}
#' Multiplying the two marginal predictions generally gives a different answer. Monte Carlo prediction estimates the same quantity using paired draws. Simulation noise near the futility threshold can change a stopping decision. Calibrate and evaluate the design using the same method and draw count.
#'
#' Predictions concern the endpoint criteria at the maximum sample size, ignoring subsequent interim decisions. The minimum reference counts in \code{\link{summarise_trials}} determine when stopping is allowed. Once met, these minima remain satisfied at later looks.
#'
#' @section Reproducibility:
#' Each trial has its own random number stream. With a fixed seed and random number generator settings, serial and parallel runs give the same simulations. For multiple workers, the function starts and closes a local socket cluster.
#'
#' @return Invisibly, a list with the original \code{call}, effective \code{args}, and a data frame \code{sims} containing one row per trial per look.
#' \describe{
#'   \item{\code{trial}, \code{stage}, \code{n}}{Trial number, look number, and cumulative sample size.}
#'   \item{\code{tp}, \code{tn}, \code{fp}, \code{fn}}{Cumulative true positive, true negative, false positive, and false negative counts.}
#'   \item{\code{pp_sens}, \code{pp_spec}}{Current posterior probabilities of exceeding each goal.}
#'   \item{\code{ppp_succ_sens}, \code{ppp_succ_spec}, \code{ppp_succ_both}}{Predictive probabilities of success for sensitivity, specificity, and both endpoints. All three are \code{NA} at the final look.}
#'   \item{\code{sens_hat}, \code{spec_hat}}{Posterior medians of sensitivity and specificity.}
#'   \item{\code{sens_CrI2.5}, \code{sens_CrI97.5}, \code{spec_CrI2.5}, \code{spec_CrI97.5}}{Limits of the equal-tailed 95\% posterior credible intervals.}
#' }
#' @examples
#' fit <- multi_trial(
#'   sens_true = 0.90, spec_true = 0.95, prev_true = 0.20,
#'   n_at_looks = c(100, 200), n_trials = 10, seed = 123,
#'   method = "exact"
#' )
#' head(fit$sims)
#' summarise_trials(fit, min_pos = 15, fut = 0.05)
#'
#' @importFrom stats rbinom pbeta qbeta
#' @importFrom extraDistr rbbinom dbbinom pbbinom
#' @importFrom rngtools RNGseq RNGseed
#' @export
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
  method = c("mc", "exact")
) {
  Call <- match.call()
  method <- match.arg(method)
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
  check_prior(prior_sens, "prior_sens")
  check_prior(prior_spec, "prior_spec")
  check_prior(prior_prev, "prior_prev")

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
  check_probability(sens_pg, "sens_pg")
  check_probability(spec_pg, "spec_pg")
  check_probability(succ_sens, "succ_sens")
  check_probability(succ_spec, "succ_spec")

  if (
    missing(n_at_looks) ||
      !is.numeric(n_at_looks) ||
      !length(n_at_looks) ||
      !is.null(dim(n_at_looks)) ||
      any(!is.finite(n_at_looks)) ||
      any(n_at_looks != floor(n_at_looks)) ||
      any(n_at_looks < 1) ||
      any(n_at_looks > .Machine$integer.max) ||
      is.unsorted(n_at_looks, strictly = TRUE)
  ) {
    stop("n_at_looks must contain strictly increasing positive integers")
  }
  n_at_looks <- unname(n_at_looks)
  check_count(n_trials, "n_trials")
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

  cutoffs <- NULL
  if (method == "exact" && length(n_at_looks) > 1L) {
    cutoffs <- list(
      sens = required_correct(max(n_at_looks), sens_pg, succ_sens, prior_sens),
      spec = required_correct(max(n_at_looks), spec_pg, succ_spec, prior_spec)
    )
  }

  # Use the same trial streams as doRNG in version 0.1.1, without changing
  # the user's registered parallel workers. An unseeded call advances the RNG.
  if (is.null(RNGseed())) {
    rngtools::getRNG()
  }
  streams <- RNGseq(n_trials, seed = seed, simplify = FALSE)
  state <- RNGseed()
  on.exit(RNGseed(state), add = TRUE)
  if (ncores > 1L) {
    cl <- parallel::makePSOCKcluster(ncores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, .libPaths, .libPaths())
    trials <- parallel::parLapply(cl, streams, single_trial, design, cutoffs)
  } else {
    trials <- lapply(streams, single_trial, design, cutoffs)
  }
  sims <- do.call(rbind, trials)
  sims$trial <- rep(seq_len(n_trials), each = length(n_at_looks))
  attr(sims, "rng") <- streams
  invisible(list(sims = sims, call = Call, args = design))
}
