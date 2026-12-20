# From the package root, with adaptDiag, rngtools, and VGAM installed:
# Rscript data-raw/broglio-pairs.R /path/to/Appendix.R
#
# Supply the code through sim.trial() in Broglio, Connor, and Berry (2014),
# doi:10.1080/10543406.2014.888569. An equivalent transcription for modern
# VGAM is available in this repository's history:
# git show b2d29e8:tests/testthat/test-broglio.R | sed -n '7,202p' > Appendix.R

scenarios <- data.frame(
  scenario = c("10_Se", "10_Sp", "20_Se", "20_Sp"),
  prevalence = c(0.10, 0.10, 0.20, 0.20),
  sensitivity = c(0.70, 1, 0.70, 1),
  specificity = c(1, 0.90, 1, 0.90),
  stringsAsFactors = FALSE
)
blocks <- expand.grid(
  scenario = scenarios$scenario,
  batch = seq_len(80),
  stringsAsFactors = FALSE
)
blocks$seed <- 413000L + seq_len(nrow(blocks))
blocks$trials <- 250L
# The eight original workers each started in Mersenne-Twister and then
# used L'Ecuyer-CMRG. Reproduce those streams regardless of worker count.
blocks$initial <- ifelse(blocks$batch <= 2, "Mersenne-Twister", "L'Ecuyer-CMRG")

load_appendix <- function(path) {
  library(adaptDiag)
  source(path)
  # VGAM 0.8-3 used the name in the Appendix.
  if (!exists("rbetabin.ab", mode = "function")) {
    assign("rbetabin.ab", VGAM::rbetabinom.ab, envir = .GlobalEnv)
  }
  stopifnot(identical(design.parameters$looks, seq(200, 700, 50)))
  invisible(NULL)
}

# Appendix codes for futility, failure at 700, and success at any analysis.
outcome <- function(decision) {
  ifelse(
    decision %in% c("early win", "late win"),
    3L,
    ifelse(decision == "stop for futility", 1L, 2L)
  )
}

simulate_block <- function(i) {
  b <- blocks[i, ]
  sc <- scenarios[scenarios$scenario == b$scenario, ]
  looks <- design.parameters$looks
  RNGkind(b$initial, "Inversion", "Rejection")
  rules <- list(
    endpoint = "both",
    sens_pg = 0.70,
    spec_pg = 0.90,
    prior_sens = c(0.1, 0.1),
    prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1),
    succ_sens = 0.985,
    succ_spec = 0.985
  )
  fit <- do.call(
    multi_trial,
    c(
      rules,
      list(
        sens_true = sc$sensitivity,
        spec_true = sc$specificity,
        prev_true = sc$prevalence,
        n_at_looks = looks,
        n_trials = b$trials,
        seed = b$seed,
        method = "exact"
      )
    )
  )
  exact <- summarise_trials(
    fit,
    min_pos = 35,
    min_neg = 0,
    fut = 0.05,
    details = TRUE,
    print_table = FALSE
  )$trials
  streams <- attr(fit$sims, "rng")
  trials <- lapply(seq_len(b$trials), function(j) {
    x <- fit$sims[(j - 1L) * length(looks) + seq_along(looks), ]
    # Check all cumulative tables, then run the Appendix on the same data.
    rngtools::RNGseed(streams[[j]])
    d <- make.data(700, sc$prevalence, sc$sensitivity, sc$specificity)
    stopifnot(
      all(cumsum(d[, 1])[looks] == x$tp + x$fn),
      all(cumsum(d[, 2])[looks] == x$tp + x$fp),
      all(cumsum(d[, 1] * d[, 2])[looks] == x$tp)
    )
    rngtools::RNGseed(streams[[j]])
    a <- sim.trial(
      design.parameters,
      sc$prevalence,
      sc$sensitivity,
      sc$specificity
    )
    r <- match(a[3], looks)
    stopifnot(
      a[1] == (a[2] == 3),
      abs(a[6] - x$pp_sens[r]) < 1e-12,
      abs(a[7] - x$pp_spec[r]) < 1e-12
    )

    # Use a separate substream for adaptDiag's Monte Carlo predictions.
    # Record the first continuation at exactly 500 successes in 10,000 draws.
    rngtools::RNGseed(parallel::nextRNGSubStream(streams[[j]]))
    tied <- NA_real_
    for (k in which(x$tp + x$fn >= 35 | x$n == 700)) {
      z <- do.call(
        analyse_interim,
        c(
          rules,
          list(
            tp = x$tp[k],
            tn = x$tn[k],
            fp = x$fp[k],
            fn = x$fn[k],
            n_max = 700,
            min_pos = 35,
            min_neg = 0,
            fut = 0.05,
            method = "mc",
            n_mc = 10000L
          )
        )
      )
      if (z$decision != "continue") {
        break
      }
      if (is.na(tied) && z$ppp_succ_both == 0.05) tied <- z$n
    }
    c(
      vgam = a[2],
      n_vgam = a[3],
      mc = outcome(z$decision),
      n_mc = z$n,
      exact = outcome(exact$decision[j]),
      n_exact = exact$n[j],
      inclusive = if (is.na(tied)) outcome(z$decision) else 1,
      n_inclusive = if (is.na(tied)) z$n else tied,
      equal_at_stop = as.integer(!is.na(tied))
    )
  })
  data.frame(
    scenario = b$scenario,
    batch = b$batch,
    seed = b$seed,
    trial = seq_len(b$trials),
    do.call(rbind, trials)
  )
}

simulate_pairs <- function(appendix, workers = 8L) {
  load_appendix(appendix)
  jobs <- seq_len(nrow(blocks))
  if (workers == 1L) {
    runs <- lapply(jobs, simulate_block)
  } else {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl, .libPaths, .libPaths())
    parallel::clusterExport(cl, c("scenarios", "blocks", "outcome"))
    parallel::clusterCall(cl, load_appendix, appendix)
    runs <- parallel::parLapply(cl, jobs, simulate_block)
  }
  trials <- do.call(rbind, runs)
  stopifnot(
    !anyNA(trials),
    identical(trials$seed, rep(blocks$seed, blocks$trials))
  )
  list(
    trials = trials,
    scenarios = scenarios,
    design = design.parameters,
    blocks = blocks,
    adaptDiag_version = packageDescription("adaptDiag")$Version,
    VGAM_version = packageDescription("VGAM")$Version,
    session = capture.output(sessionInfo())
  )
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) {
    stop("Supply the path to the Appendix R code.")
  }
  pairs <- simulate_pairs(normalizePath(args[1]))
  saveRDS(pairs, "vignettes/broglio-pairs.rds", compress = "xz")
}
