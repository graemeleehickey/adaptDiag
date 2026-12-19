# For each possible final denominator, find the first count meeting the
# posterior criterion. A cutoff of n + 1 indicates that success is impossible.
required_correct <- function(n_max, goal, threshold, prior) {
  n <- seq.int(0, n_max)
  low <- rep(0, length(n))
  high <- n + 1
  while (any(low < high)) {
    active <- which(low < high)
    mid <- floor((low[active] + high[active]) / 2)
    pp <- pbeta(
      goal,
      prior[1] + mid,
      prior[2] + (n[active] - mid),
      lower.tail = FALSE
    )
    pass <- pp >= threshold
    high[active[pass]] <- mid[pass]
    low[active[!pass]] <- mid[!pass] + 1
  }
  low
}

# The numbers of additional successes needed depend on the final split
# between reference positives and negatives. Sum over that shared split.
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
  weight <- dbbinom(pos, remaining, prev[1], prev[2])

  # Express each upper tail as the probability of at most the allowed
  # number of errors. This avoids subtracting nearly equal probabilities.
  allowed_sens <- tp + pos - cutoffs$sens[tp + fn + pos + 1]
  allowed_spec <- tn + neg - cutoffs$spec[tn + fp + neg + 1]
  se <- pbbinom(allowed_sens, pos, sens[2], sens[1])
  sp <- pbbinom(allowed_spec, neg, spec[2], spec[1])
  se <- pmax(0, pmin(1, se))
  sp <- pmax(0, pmin(1, sp))
  c(sum(weight * se), sum(weight * sp), sum(weight * se * sp)) / sum(weight)
}

predict_mc <- function(remaining, sens, spec, prev, design) {
  draws <- design$n_mc
  pos <- rbbinom(draws, remaining, prev[1], prev[2])
  neg <- remaining - pos
  tp <- rbbinom(draws, pos, sens[1], sens[2])
  tn <- rbbinom(draws, neg, spec[1], spec[2])
  se <- pbeta(
    design$sens_pg,
    sens[1] + tp,
    sens[2] + (pos - tp),
    lower.tail = FALSE
  ) >=
    design$succ_sens
  sp <- pbeta(
    design$spec_pg,
    spec[1] + tn,
    spec[2] + (neg - tn),
    lower.tail = FALSE
  ) >=
    design$succ_spec
  c(mean(se), mean(sp), mean(se & sp))
}
