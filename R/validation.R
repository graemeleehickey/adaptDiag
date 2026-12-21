# Allow for rounding at an inclusive design target, relative to the smaller tail.
target_tolerance <- function(target) {
  8 * .Machine$double.eps * min(target, 1 - target)
}

check_probability <- function(x, name, open = FALSE) {
  if (
    !is.numeric(x) ||
      length(x) != 1L ||
      !is.null(dim(x)) ||
      !is.finite(x) ||
      x < 0 ||
      x > 1 ||
      (open && x %in% c(0, 1))
  ) {
    interval <- if (open) "(0, 1)" else "[0, 1]"
    stop(name, " must be a single probability in ", interval, call. = FALSE)
  }
}

check_count <- function(x, name, minimum = 1) {
  if (
    !is.numeric(x) ||
      length(x) != 1L ||
      !is.null(dim(x)) ||
      !is.finite(x) ||
      x != floor(x) ||
      x < minimum ||
      x > .Machine$integer.max
  ) {
    stop(
      name,
      " must be a single integer from ",
      minimum,
      " to ",
      .Machine$integer.max,
      call. = FALSE
    )
  }
}

check_prior <- function(x, name) {
  if (
    !is.numeric(x) ||
      length(x) != 2L ||
      !is.null(dim(x)) ||
      any(!is.finite(x)) ||
      any(x <= 0)
  ) {
    stop(
      name,
      " must contain two finite, positive shape parameters",
      call. = FALSE
    )
  }
}

check_looks <- function(n_at_looks) {
  if (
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
}

check_rules <- function(min_pos, min_neg, fut) {
  check_count(min_pos, "min_pos", 0)
  check_count(min_neg, "min_neg", 0)
  check_probability(fut, "fut")
}

check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x) || !is.null(dim(x))) {
    stop(name, " must be TRUE or FALSE", call. = FALSE)
  }
}

check_endpoint <- function(endpoint) {
  if (
    !is.character(endpoint) ||
      length(endpoint) != 1L ||
      !endpoint %in% c("both", "sens", "spec")
  ) {
    stop("endpoint should be either 'both', 'sens', or 'spec'", call. = FALSE)
  }
}

check_analysis <- function(
  sens_pg,
  spec_pg,
  succ_sens,
  succ_spec,
  prior_sens,
  prior_spec,
  prior_prev
) {
  check_probability(sens_pg, "sens_pg")
  check_probability(spec_pg, "spec_pg")
  check_probability(succ_sens, "succ_sens")
  check_probability(succ_spec, "succ_spec")
  check_prior(prior_sens, "prior_sens")
  check_prior(prior_spec, "prior_spec")
  check_prior(prior_prev, "prior_prev")
}
