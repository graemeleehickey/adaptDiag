# Generate both test results before computing cumulative counts. This keeps
# the same random draws for a given trial across predictive methods.
simulate_data <- function(n_at_looks, sens_true, spec_true, prev_true) {
  n <- max(n_at_looks)
  positive <- rbinom(n, 1, prev_true)
  test <- rbinom(n, 1, ifelse(positive == 1, sens_true, 1 - spec_true))
  list(
    tp = cumsum(positive == 1 & test == 1)[n_at_looks],
    tn = cumsum(positive == 0 & test == 0)[n_at_looks],
    fp = cumsum(positive == 0 & test == 1)[n_at_looks],
    fn = cumsum(positive == 1 & test == 0)[n_at_looks]
  )
}
