# Each stream corresponds to one trial, regardless of which worker runs it.
single_trial <- function(stream, design, cutoffs) {
  RNGseed(stream)
  n <- design$n_at_looks
  counts <- simulate_data(
    n,
    design$sens_true,
    design$spec_true,
    design$prev_true
  )
  analyse_counts(counts, n, design, cutoffs)
}

prediction_cutoffs <- function(design, n_trials = 1L) {
  interims <- length(design$n_at_looks) - 1L
  if (interims == 0L) {
    return(NULL)
  }
  n <- max(design$n_at_looks)
  if (design$method == "mc") {
    # For few draws or a very large maximum, direct posterior comparisons
    # cost less than searching for a cutoff at every possible denominator.
    draws <- as.double(n_trials) * interims * design$n_mc
    if (draws < (n + 1) * ceiling(log2(n + 2))) {
      return(NULL)
    }
  }
  list(
    sens = required_correct(
      n,
      design$sens_pg,
      design$succ_sens,
      design$prior_sens
    ),
    spec = required_correct(
      n,
      design$spec_pg,
      design$succ_spec,
      design$prior_spec
    )
  )
}

# Use the same posterior and predictive calculations for observed tables.
analyse_counts <- function(counts, n, design, cutoffs) {
  tp <- counts$tp
  tn <- counts$tn
  fp <- counts$fp
  fn <- counts$fn

  a_sens <- design$prior_sens[1] + tp
  b_sens <- design$prior_sens[2] + fn
  a_spec <- design$prior_spec[1] + tn
  b_spec <- design$prior_spec[2] + fp
  a_prev <- design$prior_prev[1] + (tp + fn)
  b_prev <- design$prior_prev[2] + (tn + fp)

  predictions <- matrix(NA_real_, nrow = length(n), ncol = 3L)
  n_max <- max(design$n_at_looks)
  for (i in which(n < n_max)) {
    remaining <- n_max - n[i]
    sens <- c(a_sens[i], b_sens[i])
    spec <- c(a_spec[i], b_spec[i])
    prev <- c(a_prev[i], b_prev[i])
    predictions[i, ] <- if (design$method == "exact") {
      predict_exact(
        remaining,
        tp[i],
        tn[i],
        fp[i],
        fn[i],
        sens,
        spec,
        prev,
        cutoffs
      )
    } else {
      predict_mc(
        remaining,
        tp[i],
        tn[i],
        fp[i],
        fn[i],
        sens,
        spec,
        prev,
        design,
        cutoffs
      )
    }
  }

  data.frame(
    stage = seq_along(n),
    pp_sens = pbeta(design$sens_pg, a_sens, b_sens, lower.tail = FALSE),
    pp_spec = pbeta(design$spec_pg, a_spec, b_spec, lower.tail = FALSE),
    ppp_succ_sens = predictions[, 1],
    ppp_succ_spec = predictions[, 2],
    ppp_succ_both = predictions[, 3],
    tp = tp,
    tn = tn,
    fp = fp,
    fn = fn,
    sens_hat = qbeta(0.5, a_sens, b_sens),
    sens_CrI2.5 = qbeta(0.025, a_sens, b_sens),
    sens_CrI97.5 = qbeta(0.975, a_sens, b_sens),
    spec_hat = qbeta(0.5, a_spec, b_spec),
    spec_CrI2.5 = qbeta(0.025, a_spec, b_spec),
    spec_CrI97.5 = qbeta(0.975, a_spec, b_spec),
    n = n,
    row.names = NULL
  )
}
