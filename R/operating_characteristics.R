#' Numerical operating characteristics of an adaptive diagnostic trial
#'
#' Calculate the probabilities of success, early success, futility, and final failure, and the mean sample size, without simulating trials. The same calculation can be used for a vector of prevalences.
#'
#' @inheritParams multi_trial
#' @inheritParams summarise_trials
#' @param sens_pg,spec_pg Performance goals in \eqn{[0,1]}. For a single endpoint, the other performance goal and success threshold are ignored.
#' @param prev_true A numeric vector of prevalences in \eqn{[0,1]}. Results follow the input order.
#' @param method Use `"exact"` (default) for exact predictive probabilities or `"mc"` to average over the variation from using `n_mc` predictive draws. Neither method uses random numbers.
#' @param n_mc Number of predictive draws per interim analysis for `method = "mc"`. Ignored with exact prediction or when there is no interim futility stopping.
#' @param details If `TRUE`, also return probabilities by analysis and, when `tol = 0`, the probability of success conditional on each possible final reference-positive count.
#' @param tol Maximum probability mass to omit in the calculation, in \eqn{[0,1)}. Set to zero to retain the full support. Smaller values can increase running time and memory use.
#' @param joint_prediction Optional function for a nonstandard joint predictive probability with `endpoint = "both"`. See Details. The default uses the same joint criterion as [multi_trial()].
#'
#' @details The model, posterior criteria, and order of decisions are those of [multi_trial()] and [summarise_trials()]. Both minimum counts apply even at the final analysis. Success takes precedence over futility. Set `fut = 0` to ignore futility recommendations when assessing a non-binding rule.
#'
#' At an eligible interim analysis without success, let \eqn{q} be the predictive probability of meeting the posterior criteria at maximum enrolment. With `method = "exact"`, the trial stops if \eqn{q} is strictly below `fut`. With `method = "mc"`, the probability of stopping is \eqn{P(X / B < f)}, where \eqn{X} is binomial with size \eqn{B} (`n_mc`) and probability \eqn{q}, and \eqn{f} denotes `fut`. This assumes fresh independent predictive draws at each analysis.
#'
#' For a nonstandard joint rule, `joint_prediction(weight, sens, spec)` receives normalised weights for 0 through all remaining participants being reference positive and two matrices of conditional success probabilities. Rows follow the weights. Columns correspond to the observed numbers of false negatives and false positives, respectively. Return a matrix with one row per sensitivity column and one column per specificity column. The usual calculation is `crossprod(weight * sens, spec)`. See the GeneSearch vignette for an example.
#'
#' @section Numerical calculation:
#' The calculation tracks the distribution of classification errors on continuing trial paths conditional on the current reference-positive count. Given \eqn{m} positives among \eqn{n} participants, the last participant is reference positive with probability \eqn{m/n}. At each look the conditional stopping probabilities are averaged over the binomial distribution of \eqn{m} at each requested prevalence.
#'
#' With positive `tol`, upper tails of the total numbers of reference positives, false negatives, and false positives may be omitted. Each count is non-decreasing, so the sum of the three final binomial tail probabilities bounds the probability of ever leaving the retained range. Omitted paths are counted as failures at maximum enrolment. Apart from floating-point error, the error in each reported probability is at most `truncation_bound`, and the error in mean sample size is at most this bound times maximum enrolment.
#'
#' With a single analysis, the calculation uses conditional binomial probabilities directly and omits no tails. For adaptive designs, memory use grows with the product of the retained count ranges. The function limits the count array to eight million entries and checks the size of the prediction and results tables before allocation. For very large designs consider [multi_trial()].
#'
#' @return A data frame with one row per `prev_true`. `power` is the probability of success at any analysis (the type I error under a null scenario), `early_success` is the probability of success before the final analysis, `stop_futility` is the probability of stopping for futility, `failure` is the probability of reaching the final analysis without success, and `n_avg` is mean enrolment. `truncation_bound` bounds the omitted probability.
#'
#' With `details = TRUE`, a list containing `summary` (the data frame above), `by_look` (unconditional probabilities of first stopping for `success`, `stop_futility`, or `failure` at analysis `stage` and enrolment `n`), and `conditional`. The latter is `NULL` unless `tol = 0`, when it gives `power` conditional on each `n_pos` among the participants who would be recruited through maximum enrolment, irrespective of stopping.
#' @seealso [oc_grid()], [compare_rules()], [calibrate_threshold()], [sample_size()], [stopping_boundaries()], [multi_trial()], [summarise_trials()]
#' @examples
#' oc <- operating_characteristics(
#'   sens_true = 0.85, spec_true = 0.95, prev_true = c(0.15, 0.20, 0.25),
#'   sens_pg = 0.70, spec_pg = 0.90, succ_sens = 0.985, succ_spec = 0.985,
#'   n_at_looks = c(50, 100), min_pos = 10, fut = 0.05, details = TRUE
#' )
#' oc$summary
#' oc$by_look
#'
#' # Bound the sensitivity type I error across all prevalences, ignoring futility.
#' null <- operating_characteristics(
#'   0.70, 0.95, 0.20, endpoint = "sens", sens_pg = 0.70, succ_sens = 0.985,
#'   n_at_looks = c(50, 100), min_pos = 10, fut = 0, tol = 0, details = TRUE
#' )
#' max(null$conditional$power)
#' @importFrom stats dbinom
#' @export
operating_characteristics <- function(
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
  min_pos = 1,
  min_neg = 0,
  fut = 0,
  method = c("exact", "mc"),
  n_mc = 10000,
  details = FALSE,
  tol = 1e-12,
  joint_prediction = NULL
) {
  method <- match.arg(method)
  check_endpoint(endpoint)
  check_probability(sens_true, "sens_true")
  check_probability(spec_true, "spec_true")
  if (
    !is.numeric(prev_true) ||
      !length(prev_true) ||
      !is.null(dim(prev_true)) ||
      any(!is.finite(prev_true)) ||
      any(prev_true < 0 | prev_true > 1)
  ) {
    stop("prev_true must be a vector of probabilities in [0, 1]")
  }
  check_looks(n_at_looks)
  check_rules(min_pos, min_neg, fut)
  check_flag(details, "details")
  check_probability(tol, "tol")
  if (tol == 1) {
    stop("tol must be less than 1")
  }
  if (
    !is.null(joint_prediction) &&
      (endpoint != "both" || !is.function(joint_prediction))
  ) {
    stop("joint_prediction must be a function for endpoint = 'both'")
  }
  if (endpoint == "sens") {
    spec_true <- 1
    spec_pg <- succ_spec <- 0
  } else if (endpoint == "spec") {
    sens_true <- 1
    sens_pg <- succ_sens <- 0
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
  last_futile <- NULL
  if (method == "mc" && fut > 0 && length(n_at_looks) > 1) {
    check_count(n_mc, "n_mc")
    # Compare fractions directly, including when n_mc * fut rounds to an integer.
    k <- floor(n_mc * fut)
    last_futile <- k - (k / n_mc >= fut)
  }

  looks <- as.double(n_at_looks)
  cap <- max(looks)
  prev <- as.double(prev_true)
  if (cap > 1e6 || length(prev) * as.double(length(looks)) > 8e6) {
    stop("Design too large for numerical calculation. Consider multi_trial().")
  }
  design <- list(
    endpoint = endpoint,
    cap = cap,
    prior_sens = unname(prior_sens),
    prior_spec = unname(prior_spec),
    prior_prev = unname(prior_prev),
    method = method,
    n_mc = n_mc,
    last_futile = last_futile,
    fut = fut,
    joint_prediction = joint_prediction
  )
  counts <- 0:cap
  limits <- list(
    sens = counts - required_correct(cap, sens_pg, succ_sens, prior_sens),
    spec = counts - required_correct(cap, spec_pg, succ_spec, prior_spec)
  )
  if (length(looks) == 1L) {
    # Given the reference counts, the two error counts are independent.
    hit <- pbinom(limits$sens, counts, 1 - sens_true) *
      pbinom(rev(limits$spec), cap - counts, 1 - spec_true)
    hit[counts < min_pos | cap - counts < min_neg] <- 0
    wins <- vapply(
      prev,
      function(p) sum(dbinom(counts, cap, p) * hit),
      numeric(1)
    )
    zero <- numeric(length(prev))
    return(oc_summary(
      prev,
      looks,
      matrix(wins),
      matrix(zero),
      zero,
      details,
      if (tol == 0) hit
    ))
  }
  # Monte Carlo draws add future counts to the current posterior shapes.
  # Check the two counts bracketing each boundary for possible rounding ties.
  if (!is.null(last_futile)) {
    design$sens_ties <- oc_ties(
      counts,
      limits$sens,
      prior_sens,
      sens_pg,
      succ_sens
    )
    design$spec_ties <- oc_ties(
      counts,
      limits$spec,
      prior_spec,
      spec_pg,
      succ_spec
    )
  }
  # Each tail is bounded at the least favourable prevalence for that count.
  upper <- function(prob) {
    if (tol == 0) {
      return(cap)
    }
    qbinom(tol / 3, cap, prob, lower.tail = FALSE)
  }
  hi <- upper(max(prev))
  fn <- if (sens_true == 1) 0 else upper(max(prev) * (1 - sens_true))
  fp <- if (spec_true == 1) 0 else upper((1 - min(prev)) * (1 - spec_true))
  omitted <- pbinom(hi, cap, prev, lower.tail = FALSE) +
    pbinom(fn, cap, prev * (1 - sens_true), lower.tail = FALSE) +
    pbinom(fp, cap, (1 - prev) * (1 - spec_true), lower.tail = FALSE)
  if (any(omitted > tol)) {
    stop("Could not bound the omitted probability by tol")
  }
  if (fut == 0) {
    # More errors can never lead to success. Count these paths as final failures.
    fn <- min(fn, max(0, limits$sens))
    fp <- min(fp, max(0, limits$spec))
  }
  dims <- c(hi, fn, fp) + 1
  if (
    prod(dims) > 8e6 || (fut > 0 && (cap - looks[1] + 1) * (fn + fp + 2) > 8e6)
  ) {
    stop("Too many count combinations. Increase tol or use multi_trial().")
  }

  m <- 0:hi
  state <- array(0, dims)
  for (y in 0:min(hi, looks[1])) {
    state[y + 1, , ] <- outer(
      dbinom(0:fn, y, 1 - sens_true),
      dbinom(0:fp, looks[1] - y, 1 - spec_true)
    )
  }
  hit <- numeric(length(m))
  wins <- futile <- matrix(0, length(prev), length(looks))
  for (stage in seq_along(looks)) {
    n <- looks[stage]
    if (stage > 1) {
      advanced <- oc_advance(
        state,
        hit,
        looks[stage - 1],
        n,
        sens_true,
        spec_true
      )
      state <- advanced$state
      hit <- advanced$hit
    }
    success <- stopped <- numeric(length(m))
    eligible <- which(m >= min_pos & n - m >= min_neg)
    for (i in eligible) {
      y <- m[i]
      f <- 0:min(y, fn)
      g <- 0:min(n - y, fp)
      mass <- matrix(state[i, f + 1, g + 1], length(f))
      if (!any(mass > 0)) {
        next
      }
      win <- outer(f <= limits$sens[y + 1], g <= limits$spec[n - y + 1], "&")
      success[i] <- sum(mass[win])
      mass[win] <- 0
      if (n < cap && fut > 0 && any(mass > 0)) {
        prob <- oc_stop(n, y, f, g, limits, design)
        lost <- mass * prob
        stopped[i] <- sum(lost)
        mass <- mass - lost
      }
      state[i, f + 1, g + 1] <- mass
    }
    hit <- hit + success
    # Average first decisions at this look over the reference counts.
    for (j in seq_along(prev)) {
      weights <- dbinom(m, n, prev[j])
      wins[j, stage] <- sum(weights * success)
      futile[j, stage] <- sum(weights * stopped)
    }
  }
  oc_summary(prev, looks, wins, futile, omitted, details, if (tol == 0) hit)
}

oc_summary <- function(prev, looks, wins, futile, omitted, details, hit) {
  cap <- max(looks)
  power <- rowSums(wins)
  stop_futility <- rowSums(futile)
  failure <- 1 - power - stop_futility
  if (any(!is.finite(failure)) || any(failure < -1e-10)) {
    stop("Invalid stopping probabilities in the numerical calculation")
  }
  failure <- pmax(0, failure)
  summary <- data.frame(
    prev_true = prev,
    power = pmin(1, power),
    early_success = rowSums(wins[, -length(looks), drop = FALSE]),
    stop_futility = pmin(1, stop_futility),
    failure = failure,
    n_avg = cap - as.vector((wins + futile) %*% (cap - looks)),
    truncation_bound = omitted
  )
  if (!details) {
    return(summary)
  }
  by_look <- data.frame(
    prev_true = rep(prev, each = length(looks)),
    stage = rep(seq_along(looks), times = length(prev)),
    n = rep(looks, times = length(prev)),
    success = as.vector(t(wins)),
    stop_futility = as.vector(t(futile)),
    failure = rep(failure, each = length(looks)) * (looks == cap)
  )
  conditional <- if (!is.null(hit)) {
    data.frame(n_pos = 0:cap, power = pmin(1, hit))
  }
  list(summary = summary, by_look = by_look, conditional = conditional)
}

# Rows are reference-positive counts. The two other dimensions count errors.
# At m = 0 a positive has weight zero, so the first row is a placeholder.
oc_advance <- function(state, hit, from, to, se, sp) {
  d <- dim(state)
  m <- seq_len(d[1]) - 1L
  previous <- pmax(1L, m)
  for (n in seq.int(from + 1, to)) {
    p <- pmin(1, m / n)
    pos <- se * state
    if (se < 1 && d[2] > 1) {
      pos[, -1, ] <- pos[, -1, , drop = FALSE] +
        (1 - se) * state[, -d[2], , drop = FALSE]
    }
    neg <- sp * state
    if (sp < 1 && d[3] > 1) {
      neg[,, -1] <- neg[,, -1, drop = FALSE] +
        (1 - sp) * state[,, -d[3], drop = FALSE]
    }
    state <- p * pos[previous, , , drop = FALSE] + (1 - p) * neg
    hit <- p * hit[previous] + (1 - p) * hit
  }
  list(state = state, hit = hit)
}

# A fractional prior can give a different last bit when counts are added
# in two steps. Only denominators close to the threshold need a second test.
oc_ties <- function(total, limit, prior, goal, threshold) {
  if (all(prior == floor(prior)) || threshold %in% c(0, 1)) {
    return(NULL)
  }
  near <- function(e) {
    a <- prior[1] + pmax(total - e, 0)
    b <- prior[2] + pmax(e, 0)
    e >= 0 &
      e <= total &
      abs(posterior_tail(goal, a, b) - threshold) < sqrt(.Machine$double.eps)
  }
  check <- near(limit) | near(limit + 1)
  if (any(check)) list(check = check, goal = goal, threshold = threshold)
}

# Columns correspond to successive observed error counts e. For a fixed
# future size k, let F(e) be the conditional probability of success, with
# u more errors allowed and posterior Beta(a, b) for the error rate.
# Subtracting the two beta-binomial sums cancels all but one term:
# F(e) - F(e + 1) = (1 + k/(a+b)) * Pr{BetaBin(k, a+1, b) = u}.
# Start at the largest observed error count and add positive increments.
oc_pass <- function(observed, future, errors, limit, prior, ties = NULL) {
  allowed <- limit[observed + future + 1]
  last <- length(errors)
  out <- matrix(0, length(future), last)
  e <- errors[last]
  out[, last] <- conditional_success(
    allowed - e,
    future,
    prior + c(observed - e, e)
  )
  factor <- 1 + future / (sum(prior) + observed)
  for (j in rev(seq_len(last - 1L))) {
    e <- errors[j]
    u <- allowed - e
    delta <- dbbinom(u, future, prior[2] + e + 1, prior[1] + (observed - e))
    out[, j] <- out[, j + 1L] + factor * delta
    out[u >= future, j] <- 1
  }
  if (!is.null(ties)) {
    for (r in which(ties$check[observed + future + 1])) {
      # Re-evaluate the last passing and first failing counts in the
      # same order as mc_success(), without simulating any draws.
      k <- future[r]
      for (step in 0:1) {
        u <- allowed[r] + step - errors
        valid <- which(u >= 0 & u <= k)
        a <- (prior[1] + (observed - errors[valid]))
        b <- (prior[2] + errors[valid])
        pp <- posterior_tail(ties$goal, a + (k - u[valid]), b + u[valid])
        pass <- posterior_success(pp, ties$goal, ties$threshold)
        changed <- which(pass != (step == 0))
        if (length(changed)) {
          cols <- valid[changed]
          mass <- dbbinom(u[cols], k, b[changed], a[changed])
          out[r, cols] <- out[r, cols] + if (step == 0) -mass else mass
        }
      }
    }
  }
  out[] <- pmin(1, pmax(0, out))
  out
}

oc_stop <- function(n, y, f, g, limits, design) {
  remaining <- design$cap - n
  k <- 0:remaining
  w <- dbbinom(
    k,
    remaining,
    design$prior_prev[1] + y,
    design$prior_prev[2] + (n - y)
  )
  if (design$endpoint != "spec") {
    a <- oc_pass(y, k, f, limits$sens, design$prior_sens, design$sens_ties)
  }
  if (design$endpoint != "sens") {
    b <- oc_pass(
      n - y,
      remaining - k,
      g,
      limits$spec,
      design$prior_spec,
      design$spec_ties
    )
  }
  q <- switch(
    design$endpoint,
    sens = t(crossprod(w, a)) / sum(w),
    spec = crossprod(w, b) / sum(w),
    both = if (is.null(design$joint_prediction)) {
      crossprod(w * a, b) / sum(w)
    } else {
      design$joint_prediction(w / sum(w), a, b)
    }
  )
  if (
    !is.numeric(q) ||
      !identical(dim(q), c(length(f), length(g))) ||
      any(!is.finite(q)) ||
      any(q < -1e-10 | q > 1 + 1e-10)
  ) {
    stop(
      "Expected a matrix of valid predictive probabilities for each pair of error counts"
    )
  }
  q[] <- pmin(1, pmax(0, q))
  if (design$method == "mc") {
    q[] <- pbinom(design$last_futile, design$n_mc, q)
    return(q)
  }
  # Match the order of summation in predict_exact() at a futility boundary.
  if (is.null(design$joint_prediction)) {
    near <- which(
      abs(q - design$fut) <= sqrt(.Machine$double.eps),
      arr.ind = TRUE
    )
    for (r in seq_len(nrow(near))) {
      i <- near[r, 1]
      j <- near[r, 2]
      terms <- w
      if (design$endpoint != "spec") {
        terms <- terms *
          oc_pass(y, k, f[i], limits$sens, design$prior_sens)[, 1]
      }
      if (design$endpoint != "sens") {
        terms <- terms *
          oc_pass(n - y, remaining - k, g[j], limits$spec, design$prior_spec)[,
            1
          ]
      }
      q[i, j] <- sum(terms) / sum(w)
    }
  }
  q < design$fut
}
