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
