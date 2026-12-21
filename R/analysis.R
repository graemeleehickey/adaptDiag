# Avoid rounding a symmetric beta tail below an inclusive threshold of 0.5.
posterior_tail <- function(goal, a, b) {
  p <- pbeta(goal, a, b, lower.tail = FALSE)
  if (goal == 0.5) {
    p[a == b] <- 0.5
  }
  p
}

# A proper beta posterior has positive mass below every positive goal.
# Even a tail probability that rounds to 1 cannot establish certainty.
posterior_success <- function(probability, goal, threshold) {
  if (threshold == 1) {
    return(rep(goal == 0, length(probability)))
  }
  probability >= threshold
}

# Find the minimum count for success at each possible final denominator.
# A cutoff of n + 1 means that success is impossible.
required_correct <- function(n_max, goal, threshold, prior) {
  n <- seq.int(0, n_max)
  low <- rep(0, length(n))
  high <- n + 1
  while (any(low < high)) {
    active <- which(low < high)
    mid <- floor((low[active] + high[active]) / 2)
    pp <- posterior_tail(
      goal,
      prior[1] + mid,
      prior[2] + (n[active] - mid)
    )
    pass <- posterior_success(pp, goal, threshold)
    high[active[pass]] <- mid[pass]
    low[active[!pass]] <- mid[!pass] + 1
  }
  low
}

# Each worker keeps its own probabilities for one design. Limit both the
# numeric vectors (64 MiB) and the number of entries for short vectors.
prediction_cache <- function() {
  cache <- new.env(parent = emptyenv())
  cache$values_left <- 8 * 1024^2
  cache$entries_left <- 32768L
  cache
}

# R evaluates the probability calculation only on a cache miss. Once either
# limit is reached, previously stored probabilities are still available.
cached_probability <- function(cache, key, value) {
  if (is.null(cache)) {
    return(value)
  }
  saved <- cache[[key]]
  if (!is.null(saved)) {
    return(saved)
  }
  if (cache$entries_left > 0L && length(value) <= cache$values_left) {
    cache[[key]] <- value
    cache$entries_left <- cache$entries_left - 1L
    cache$values_left <- cache$values_left - length(value)
  }
  value
}

conditional_success <- function(allowed, size, posterior) {
  # Work with errors to avoid subtracting nearly equal probabilities.
  p <- pbbinom(allowed, size, posterior[2], posterior[1])
  pmax(0, pmin(1, p))
}

# Average over the same future reference counts for both endpoints.
predict_exact <- function(
  remaining,
  tp,
  tn,
  fp,
  fn,
  sens,
  spec,
  prev,
  cutoffs
) {
  pos <- seq.int(0, remaining)
  neg <- remaining - pos
  # At a given look the reference-positive count fixes both denominators.
  # Each conditional probability also needs its own observed error count.
  key <- paste(remaining, tp + fn)
  weight <- cached_probability(
    cutoffs$cache,
    key,
    dbbinom(pos, remaining, prev[1], prev[2])
  )
  se <- cached_probability(
    cutoffs$cache,
    paste(key, "sens", fn),
    conditional_success(tp + pos - cutoffs$sens[tp + fn + pos + 1], pos, sens)
  )
  sp <- cached_probability(
    cutoffs$cache,
    paste(key, "spec", fp),
    conditional_success(tn + neg - cutoffs$spec[tn + fp + neg + 1], neg, spec)
  )
  c(sum(weight * se), sum(weight * sp), sum(weight * se * sp)) / sum(weight)
}

mc_success <- function(
  correct,
  errors,
  size,
  draws,
  posterior,
  prior,
  goal,
  threshold,
  cutoff
) {
  future_errors <- size - draws
  a <- posterior[1] + draws
  b <- posterior[2] + future_errors
  if (is.null(cutoff)) {
    return(posterior_success(posterior_tail(goal, a, b), goal, threshold))
  }
  total <- correct + draws
  success <- total >= cutoff[correct + errors + size + 1]

  # With fractional priors, (prior + observed) + future can round differently
  # from prior + (observed + future). Preserve the original test even at ties.
  changed <- a != prior[1] + total | b != prior[2] + (errors + future_errors)
  if (any(changed)) {
    pp <- posterior_tail(goal, a[changed], b[changed])
    success[changed] <- posterior_success(pp, goal, threshold)
  }
  success
}

predict_mc <- function(
  remaining,
  tp,
  tn,
  fp,
  fn,
  sens,
  spec,
  prev,
  design,
  cutoffs
) {
  draws <- design$n_mc
  pos <- rbbinom(draws, remaining, prev[1], prev[2])
  neg <- remaining - pos
  new_tp <- rbbinom(draws, pos, sens[1], sens[2])
  new_tn <- rbbinom(draws, neg, spec[1], spec[2])
  se <- mc_success(
    tp,
    fn,
    pos,
    new_tp,
    sens,
    design$prior_sens,
    design$sens_pg,
    design$succ_sens,
    cutoffs$sens
  )
  sp <- mc_success(
    tn,
    fp,
    neg,
    new_tn,
    spec,
    design$prior_spec,
    design$spec_pg,
    design$succ_spec,
    cutoffs$spec
  )
  c(mean(se), mean(sp), mean(se & sp))
}
