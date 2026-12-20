# Evaluating sensitivity and specificity for the GeneSearch assay

Julian et al. (2008) evaluated the GeneSearch Breast Lymph Node assay
for intraoperative detection of sentinel lymph node metastases in
patients with early-stage breast cancer. Histology was the reference
standard. We first consider the design described by Broglio et
al. (2014, Section 6) and then assess the effect of increasing the
minimum number of histology positives from 35 to 60.

The objective is to demonstrate that sensitivity exceeds 0.70 and
specificity exceeds 0.90. We require at least 90% power to meet both
criteria at a true sensitivity of 0.824 and specificity of 0.963, with a
one-sided type I error rate of at most 5%. The [revised
design](#revised-design) meets these targets at the anticipated
prevalence of 20%. We also assess power and type I error at prevalences
from 15% to 30%.

## The design reported by Broglio et al.

The first analysis was planned after 200 participants, with subsequent
analyses every 50 participants up to a maximum of 700. Success required
both posterior probabilities of exceeding the respective performance
goals to be at least 0.985 at the same analysis. The R code in the
Appendix requires at least 35 histology-positive participants for a
decision, with no minimum number of histology negatives. It specifies
independent Beta(0.1, 0.1) priors for sensitivity, specificity, and
prevalence. At an eligible interim analysis, the trial stops for
futility if the predictive probability of joint success at 700
participants is at most 5%.

Broglio et al. (2014, Section 6) report an overall type I error rate
below 5%. They do not give the prevalence or the combinations of
sensitivity and specificity used for that assessment. We consider two
partial nulls. Under the sensitivity null, sensitivity is 0.70 and
specificity is 1. Under the specificity null, sensitivity is 1 and
specificity is 0.90. In either case, declaring joint success at any
analysis is a type I error.

### Comparison with the Appendix R code

We ran `sim.trial()` from the Appendix using VGAM and compared it with
`adaptDiag` on 20,000 simulated trials per scenario. Each pair used the
same participants and test results. The two Monte Carlo (MC)
implementations used separate sets of 10,000 predictive draws at each
eligible interim analysis. We also ran `adaptDiag` with exact prediction
on the same trials. Here, “exact” refers to the predictive probability
of success at 700 participants. We still estimate the type I error rate
by simulation.

``` r

library(adaptDiag)

scenarios <- data.frame(
  scenario = c("10_Se", "10_Sp", "20_Se", "20_Sp"),
  prevalence = c(0.10, 0.10, 0.20, 0.20),
  sensitivity = c(0.70, 1, 0.70, 1),
  specificity = c(1, 0.90, 1, 0.90),
  stringsAsFactors = FALSE
)
```

Trial simulation from Broglio et al. (2014, Appendix) using VGAM

``` r

# Broglio, Connor, and Berry (2014, Appendix).
# The Appendix uses rbetabin.ab(), now called rbetabinom.ab() in VGAM.
rbetabin.ab <- if ("rbetabin.ab" %in% getNamespaceExports("VGAM")) {
  getExportedValue("VGAM", "rbetabin.ab")
} else {
  VGAM::rbetabinom.ab
}

design.parameters <- list(
  sens.goal = 0.7,
  spec.goal = 0.9,
  looks = seq(200, 700, by = 50),
  sens.alpha = 0.1,
  sens.beta = 0.1,
  spec.alpha = 0.1,
  spec.beta = 0.1,
  ref.alpha = 0.1,
  ref.beta = 0.1,
  sens.critv = 0.985,
  spec.critv = 0.985,
  min.hist.pos = 35,
  fut.bound = 0.05
)

needed.to.win.sens <- rep(NA, 700)
needed.to.win.spec <- rep(NA, 700)

min.right.sens <- function(N, design.parameters) {
  x <- 0
  post <- 0
  while (post < design.parameters$sens.critv) {
    x <- x + 1
    post <- 1 - pbeta(design.parameters$sens.goal, 0.1 + x, 0.1 + N - x)
  }
  return(x)
}

min.right.spec <- function(N, design.parameters) {
  x <- 0
  post <- 0
  while (post < design.parameters$spec.critv) {
    x <- x + 1
    post <- 1 - pbeta(design.parameters$spec.goal, 0.1 + x, 0.1 + N - x)
  }
  return(x)
}

for (n in 35:700) {
  needed.to.win.sens[n] <- min.right.sens(n, design.parameters)
  needed.to.win.spec[n] <- min.right.spec(n, design.parameters)
}

make.data <- function(N, true.hist.pos, true.sens, true.spec) {
  hist.pos <- rbinom(N, 1, true.hist.pos)
  test.pos <- rbinom(N, 1, ifelse(hist.pos == 1, true.sens, 1 - true.spec))
  data <- cbind(hist.pos, test.pos)
  return(data)
}

primary.analysis <- function(N, data, design.parameters, pr) {
  pm <- design.parameters
  tab2x2 <- table(data[1:N, 1], data[1:N, 2])
  PostProbSens <- 1 -
    pbeta(
      pm$sens.goal,
      pm$sens.alpha + tab2x2[2, 2],
      pm$sens.beta + tab2x2[2, 1]
    )
  PostProbSpec <- 1 -
    pbeta(
      pm$spec.goal,
      pm$spec.alpha + tab2x2[1, 1],
      pm$spec.beta + tab2x2[1, 2]
    )
  N.left <- max(pm$looks) - N
  if (N.left > 0) {
    x.left.hist.pos <- rbetabin.ab(
      10000,
      N.left,
      pm$ref.alpha + tab2x2[2, 1] + tab2x2[2, 2],
      pm$ref.beta + tab2x2[1, 1] + tab2x2[1, 2]
    )
    x.left.hist.neg <- N.left - x.left.hist.pos
    x.left.hist.pos[x.left.hist.pos == 0] <- 1
    x.left.hist.pos.test.pos <- rbetabin.ab(
      10000,
      x.left.hist.pos,
      pm$sens.alpha + tab2x2[2, 2],
      pm$sens.beta + tab2x2[2, 1]
    )
    x.left.hist.pos.test.pos[x.left.hist.pos == 0] <- 0
    x.left.hist.neg.test.neg <- rbetabin.ab(
      10000,
      x.left.hist.neg,
      pm$spec.alpha + tab2x2[1, 1],
      pm$spec.beta + tab2x2[1, 2]
    )
    hist.pos.at.max <- tab2x2[2, 1] + tab2x2[2, 2] + x.left.hist.pos
    hist.pos.test.pos.at.max <- tab2x2[2, 2] + x.left.hist.pos.test.pos
    win.sens.at.max <- (hist.pos.test.pos.at.max >=
      needed.to.win.sens[hist.pos.at.max])
    hist.neg.at.max <- tab2x2[1, 1] + tab2x2[1, 2] + x.left.hist.neg
    hist.neg.test.neg.at.max <- tab2x2[1, 1] + x.left.hist.neg.test.neg
    win.spec.at.max <- (hist.neg.test.neg.at.max >=
      needed.to.win.spec[hist.neg.at.max])
    pred.prob.both.goals.at.max <- mean(win.sens.at.max * win.spec.at.max)
  } else {
    pred.prob.both.goals.at.max <- NA
  }
  if (pr) {
    print(c(
      N,
      c(tab2x2),
      PostProbSens,
      PostProbSpec,
      pred.prob.both.goals.at.max
    ))
  }
  return(c(
    N,
    tab2x2[2, 1] + tab2x2[2, 2],
    PostProbSens,
    PostProbSpec,
    pred.prob.both.goals.at.max
  ))
}

stop.check <- function(interim.analysis, design.parameters, pr) {
  go <- 1
  if (
    interim.analysis[2] >= design.parameters$min.hist.pos &
      interim.analysis[3] >= design.parameters$sens.critv &
      interim.analysis[4] >= design.parameters$spec.critv
  ) {
    go <- 0
    win <- 1
    stop <- 3
    n.trial <- interim.analysis[1]
  } else if (interim.analysis[1] >= max(design.parameters$looks)) {
    go <- 0
    win <- 0
    stop <- 2
    n.trial <- interim.analysis[1]
  } else if (
    interim.analysis[2] >= design.parameters$min.hist.pos &
      interim.analysis[5] <= design.parameters$fut.bound
  ) {
    go <- 0
    win <- 0
    stop <- 1
    n.trial <- interim.analysis[1]
  } else {
    go <- 1
    win <- NA
    stop <- NA
    n.trial <- NA
  }
  if (pr) {
    print(c(go, win, stop, n.trial))
  }
  return(c(go, win, stop, n.trial))
}

sim.trial <- function(
  design.parameters,
  true.hist.pos,
  true.sens,
  true.spec,
  pr = FALSE
) {
  data <- make.data(
    max(design.parameters$look),
    true.hist.pos,
    true.sens,
    true.spec
  )
  go <- 1
  look <- 1
  while (go == 1) {
    n.at.look <- design.parameters$look[look]
    test.statistics <- primary.analysis(
      n.at.look,
      data,
      design.parameters,
      pr
    )
    trial.result <- stop.check(test.statistics, design.parameters, pr)
    go <- trial.result[1]
    if (go == 1) {
      look <- look + 1
    }
  }

  N <- trial.result[4]
  return(c(
    trial.result[2:4],
    mean(data[1:N, 2][data[1:N, 1] == 1]),
    1 - mean(data[1:N, 2][data[1:N, 1] == 0]),
    test.statistics[3:4]
  ))
}
```

Simulate the same participants and compare the three stopping decisions

``` r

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

# Appendix codes for futility, failure at 700, and success at any analysis.
outcome <- function(decision) {
  ifelse(
    decision %in% c("early win", "late win"),
    3L,
    ifelse(decision == "stop for futility", 1L, 2L)
  )
}
```

``` r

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
```

``` r

simulate_pairs <- function(workers) {
  stopifnot(identical(design.parameters$looks, seq(200, 700, 50)))
  jobs <- seq_len(nrow(blocks))
  if (workers == 1L) {
    runs <- lapply(jobs, simulate_block)
  } else {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl, ".libPaths", .libPaths())
    parallel::clusterEvalQ(cl, {
      library(adaptDiag)
      NULL
    })
    parallel::clusterExport(
      cl,
      c(
        "scenarios", "blocks", "outcome", "design.parameters", "rbetabin.ab",
        "make.data", "primary.analysis", "stop.check", "sim.trial",
        "needed.to.win.sens", "needed.to.win.spec"
      ),
      envir = environment()
    )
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
```

``` r

broglio <- simulate_pairs(workers = 4L)
```

For an eligible interim analysis without success, let q be the
probability that a predictive draw meets both criteria at 700
participants. The Appendix stops for futility if at most 500 of 10,000
draws meet both criteria. We can therefore average over the predictive
draws using P(X \leq 500) for X \sim \mathrm{Binomial}(10000, q). The
strict inequality in Section 6 corresponds to 499 or fewer successful
draws.

Calculate the type I error rate numerically under each partial null

``` r

# Maximum number of errors allowed by the posterior criterion at each m.
error_limit <- function(n_max, goal, threshold) {
  vapply(
    0:n_max,
    function(m) {
      errors <- 0:m
      pp <- pbeta(goal, 0.1 + (m - errors), 0.1 + errors, lower.tail = FALSE)
      sum(pp >= threshold) - 1L
    },
    integer(1)
  )
}


# Partial nulls for the design in Broglio et al. (2014, Section 6 and Appendix).
# The other endpoint is perfect, so only two counts vary at each analysis.
# Rows index the number in the null stratum and columns its errors.
published_error <- function(prevalence, sens_null, last_futile = 500L) {
  p <- if (sens_null) prevalence else 1 - prevalence
  goal <- if (sens_null) 0.70 else 0.90
  other <- if (sens_null) 0.90 else 0.70
  limit <- error_limit(700, goal, 0.985)
  other_limit <- error_limit(700, other, 0.985)
  state <- matrix(1, 1, 1)
  success <- futile <- omitted <- 0

  for (n in seq(200, 700, 50)) {
    # Add the new participants to the continuing paths.
    step <- n - (nrow(state) - 1L)
    cells <- which(state > 0, arr.ind = TRUE)
    mass <- state[cells]
    state <- matrix(0, n + 1, n + 1)
    for (k in 0:step) {
      prob <- dbinom(k, step, p) * dbinom(0:k, k, 1 - goal)
      for (j in 0:k) {
        idx <- cells[, 1] + k + (cells[, 2] - 1 + j) * (n + 1)
        state[idx] <- state[idx] + mass * prob[j + 1]
      }
    }
    omitted <- omitted + sum(state[state < 1e-16])
    state[state < 1e-16] <- 0
    for (m in which(rowSums(state) > 0) - 1L) {
      positives <- if (sens_null) m else n - m
      if (positives < 35) {
        next
      }
      e <- which(state[m + 1, ] > 0) - 1L
      win <- e <= limit[m + 1] & other_limit[n - m + 1] >= 0
      success <- success + sum(state[m + 1, e[win] + 1])
      state[m + 1, e[win] + 1] <- 0
      if (n == 700 || all(win)) {
        next
      }

      # k future participants in the null stratum and r in the other.
      # Perfect true performance still allows posterior predictive errors.
      k <- 0:(700 - n)
      r <- 700 - n - k
      weight <- extraDistr::dbbinom(k, 700 - n, 0.1 + m, 0.1 + n - m)
      other_pass <- extraDistr::pbbinom(
        other_limit[n - m + r + 1],
        r,
        0.1,
        0.1 + n - m
      )
      pred <- vapply(
        e[!win],
        function(x) {
          pass <- extraDistr::pbbinom(
            limit[m + k + 1] - x,
            k,
            0.1 + x,
            0.1 + m - x
          )
          sum(weight * pass * other_pass) / sum(weight)
        },
        numeric(1)
      )
      # Appendix code uses <= 500 successes. Section 6 implies <= 499.
      stop_prob <- pbinom(last_futile, 10000, pmin(1, pmax(0, pred)))
      cols <- e[!win] + 1
      stopped <- state[m + 1, cols] * stop_prob
      futile <- futile + sum(stopped)
      state[m + 1, cols] <- state[m + 1, cols] - stopped
    }
  }
  stopifnot(omitted < 1e-10, abs(success + futile + sum(state) - 1) < 1e-9)
  success
}
```

``` r

published <- expand.grid(
  prevalence = c(0.10, 0.20),
  last_futile = c(500L, 499L)
)
published$sens_null <- with(
  published,
  mapply(published_error, prevalence, TRUE, last_futile)
)
published$spec_null <- with(
  published,
  mapply(published_error, prevalence, FALSE, last_futile)
)
```

Estimate type I error rates, confidence intervals, and disagreements
within pairs

``` r

sc <- broglio$scenarios
trials <- broglio$trials
# Code 3 denotes joint success at any analysis.
by_scenario <- split(trials, factor(trials$scenario, levels = sc$scenario))
stopifnot(all(vapply(by_scenario, nrow, integer(1)) == 20000L))
estimates <- do.call(rbind, lapply(by_scenario, function(x) {
  ci <- binom.test(sum(x$vgam == 3), nrow(x))$conf.int
  data.frame(
    appendix = mean(x$vgam == 3),
    lower = ci[1], upper = ci[2],
    mc = mean(x$mc == 3), exact = mean(x$exact == 3)
  )
}))
original <- subset(published, last_futile == 500)
index <- match(sc$prevalence, original$prevalence)
sens_null <- sc$sensitivity == 0.70
numerical <- ifelse(sens_null, original$sens_null[index], original$spec_null[index])
```

``` r

discordant <- with(trials, (vgam == 3) != (mc == 3))
stopifnot(
  all(with(trials[discordant, ], vgam == 1 | mc == 1)),
  all((trials$inclusive == 3) == (trials$mc == 3))
)
```

| Prevalence | Null | Appendix (95% CI) | adaptDiag MC | adaptDiag exact | Numerical |
|---:|:---|---:|---:|---:|---:|
| 10% | Sensitivity | 4.505% (4.22–4.80%) | 4.510% | 4.505% | 4.509% |
| 10% | Specificity | 4.155% (3.88–4.44%) | 4.155% | 4.155% | 4.190% |
| 20% | Sensitivity | 5.970% (5.65–6.31%) | 5.980% | 5.980% | 5.788% |
| 20% | Specificity | 5.795% (5.48–6.13%) | 5.795% | 5.805% | 5.926% |

**Under both partial nulls, the one-sided type I error rate was below 5%
at 10% prevalence and above 5% at 20% prevalence.** The pointwise 95%
exact binomial confidence intervals for the Appendix estimates exclude
5% in all four scenarios. The last column gives a separate numerical
calculation that averages over the possible trial outcomes and the Monte
Carlo sampling used to assess futility. All four values lie within the
corresponding intervals.

The largest absolute difference between the Appendix (VGAM 0.8-3) and
`adaptDiag` 0.1.1.9000 with MC prediction was 0.010 percentage points.
The two implementations disagreed on joint success in 9 of 80,000 pairs.
In each case, one stopped for futility and the other continued to a
later success.

Like Section 6, `adaptDiag` uses a strict inequality for futility.
Applying the inclusive Appendix rule to the same `adaptDiag` predictions
changed the stopping sample size in 68 trials without changing any
success decisions.

### Why does the type I error depend on prevalence?

The analyses are scheduled by total enrolment. At each analysis,
however, the denominators for sensitivity and specificity are the
numbers of histology positives and negatives, respectively. These counts
determine how many classification errors each endpoint can tolerate and
still meet its posterior probability criterion. The unconditional type I
error rate averages over the possible sequences of reference counts,
whose probabilities depend on prevalence.

The effect is particularly marked at the first analysis. At prevalence
p, the number of histology positives among the first 200 participants
follows a \mathrm{Binomial}(200, p) distribution. The probability of
having at least 35 positives is therefore **0.08% at 10% prevalence**
and **83.44% at 20% prevalence**.

The minimum of 35 positives applies under **both** partial nulls. Even
with perfect sensitivity, a trial cannot declare success on the strength
of the specificity results before this minimum is met. At 20%
prevalence, more trials are eligible for early stopping. Each additional
eligible analysis provides an opportunity to meet both success criteria
by chance. An early success counts even if the criteria would no longer
be met at 700 participants.

![Cumulative probability of joint success by enrolment under each
partial null. At 20% prevalence errors accrue earlier and exceed 5% by
the final analysis. Both curves at 10% end below
5%.](julian_files/figure-html/cumulative-error-1.png)

The curves show the proportion of all Appendix trials in each scenario
that had declared joint success by each analysis. The dashed line marks
5%. Under the sensitivity null, for example, the cumulative type I error
rate at 300 participants was 0.42% at 10% prevalence and 3.35% at 20%
prevalence.

The type I error rate need not increase with prevalence in general.
Higher prevalence also reduces the number of participants contributing
to specificity, and earlier eligibility allows earlier stopping for
futility. The results at 20% prevalence are sufficient to show that the
published rules do not control the one-sided type I error rate at 5%
over the full joint null hypothesis.

## A minimum of 60 histology positives

We change one feature of the Appendix design. A decision now requires at
least **60 histology-positive participants**. There is no minimum number
of histology negatives. We assume independent observations, constant
prevalence and test performance, and complete paired test results at
each analysis.

1.  Analyse the accumulating data after 200 participants and every 50
    thereafter, up to 700. If there are fewer than 60 histology
    positives, continue to the next analysis or declare failure at 700.
2.  At an eligible analysis, declare success if both posterior
    probabilities of exceeding the performance goals are at least 0.985.
3.  If the success criteria are unmet at an eligible interim analysis,
    stop for futility if at most 500 of 10,000 predictions meet both
    criteria at 700. Otherwise, continue recruitment. At 700, declare
    failure if either criterion is unmet.

The independent Beta(0.1, 0.1) priors are unchanged. At 20% prevalence,
the probability of reaching the minimum by the first analysis drops from
83.44% to 0.05%. By 300 participants, 52.30% of recruitment sequences
contain at least 60 histology positives.

## Operating characteristics at 20% prevalence

The joint null hypothesis holds if sensitivity is at most 0.70 or
specificity is at most 0.90 (Stark and Zapf, 2020). We calculate the
probability of joint success under the alternative and at both partial
nulls. We average over the possible trial outcomes and the 10,000
predictive draws at each interim analysis. These numerical results do
not have Monte Carlo sampling error.

`joint_probabilities()` tracks the probabilities of reaching each
analysis with each possible pair of false-negative and false-positive
counts, conditional on the number of histology positives. Given m
positives among n participants, the conditional probability that
participant n is positive is m/n. This allows the same calculation to be
used at every prevalence. At each analysis we average the probabilities
of stopping over the binomial distribution of m and carry the continuing
trials forward. The excluded tails account for less than 10^{-11}
probability per scenario.

The Appendix replaces zero additional histology positives with one when
predicting sensitivity, leaving the number of negatives unchanged. We
retain this convention for the Appendix results. The numerical check for
the original design in `published_error()` and the `adaptDiag`
calculations allow zero additional positives.

Update the probabilities between analyses using Rcpp and a C++ compiler

``` r

# Between analyses, update probabilities conditional on the current number
# of positives. For the nth participant the conditional chance of a positive
# is m/n. Index the array by false negatives, false positives, positives,
# and futility rule. Descending indices preserve the previous probabilities.
# This loop is compiled only when regenerating the vignette data.
Rcpp::cppFunction(
  '
Rcpp::NumericVector advance_joint(Rcpp::NumericVector state, int from, int to,
                                  int upper, double se, double sp) {
  Rcpp::IntegerVector d = state.attr("dim");
  int a = d[0], b = d[1], plane = a*b;
  Rcpp::NumericVector out = Rcpp::clone(state);
  double *v = out.begin();
  for (int rule = 0; rule < d[3]; ++rule) {
    for (int n = from+1; n <= to; ++n) {
      for (int m = std::min(upper, n); m >= 0; --m) {
        double p = double(m)/n;
        for (int fp = std::min(b-1, n-m); fp >= 0; --fp) {
          int first = ((rule*d[2]+m)*b+fp)*a;
          for (int fn = std::min(a-1, m); fn >= 0; --fn) {
            int j = first+fn;
            double neg = sp*v[j];
            if (fp > 0) neg += (1-sp)*v[j-a];
            double pos = 0;
            if (m > 0) {
              pos = se*v[j-plane];
              if (fn > 0) pos += (1-se)*v[j-plane-1];
            }
            v[j] = p*pos + (1-p)*neg;
          }
        }
      }
    }
  }
  return out;
}'
)
```

Calculate joint success, futility, and mean enrolment under each
stopping rule

``` r

# Each column corresponds to an observed error count. Rows correspond to
# the possible numbers of future participants in this reference group.
future_pass <- function(observed, future, errors, limit) {
  vapply(
    errors,
    function(e) {
      extraDistr::pbbinom(
        limit[observed + future + 1L] - e,
        future,
        0.1 + e,
        0.1 + (observed - e)
      )
    },
    numeric(length(future))
  )
}

joint_probabilities <- function(prevalence) {
  looks <- seq(200, 700, 50)
  cap <- max(looks)
  minimum <- 60L
  sens <- error_limit(cap, 0.70, 0.985)
  spec <- error_limit(cap, 0.90, 0.985)
  scenarios <- data.frame(
    scenario = c("alternative", "sensitivity_null", "specificity_null"),
    se = c(0.824, 0.70, 1),
    sp = c(0.963, 1, 0.90)
  )
  rules <- c("appendix", "exact", "no_futility")

  # The largest binomial tails occur at the endpoints of the prevalence
  # range. Bound the mass lost at any look or through either error count.
  p_fn <- max(prevalence) * (1 - scenarios$se)
  p_fp <- (1 - min(prevalence)) * (1 - scenarios$sp)
  upper <- function(n, p) qbinom(1e-14, n, p, lower.tail = FALSE)
  hi <- upper(looks, max(prevalence))
  fn_max <- upper(cap, p_fn)
  fp_max <- upper(cap, p_fp)
  omitted <- sum(pbinom(hi, looks, max(prevalence), lower.tail = FALSE)) +
    max(pbinom(fn_max, cap, p_fn, lower.tail = FALSE)) +
    max(pbinom(fp_max, cap, p_fp, lower.tail = FALSE))
  stopifnot(omitted < 1e-11, all(looks - hi >= 35))
  # The Appendix defines its predictive boundaries from 35 onwards.
  states <- lapply(seq_len(nrow(scenarios)), function(s) {
    array(0, c(fn_max[s] + 1, fp_max[s] + 1, max(hi) + 1, length(rules)))
  })
  events <- list()
  for (l in seq_along(looks)) {
    n <- looks[l]
    for (s in seq_len(nrow(scenarios))) {
      se <- scenarios$se[s]
      sp <- scenarios$sp[s]
      if (l == 1) {
        for (m in 0:hi[l]) {
          initial <- outer(
            dbinom(0:fn_max[s], m, 1 - se),
            dbinom(0:fp_max[s], n - m, 1 - sp)
          )
          states[[s]][,, m + 1, ] <- initial
        }
      } else {
        states[[s]] <- advance_joint(
          states[[s]],
          looks[l - 1],
          n,
          hi[l],
          se,
          sp
        )
      }
    }
    # At each look record first success, futility, or final failure.
    probs <- array(0, c(hi[l] + 1, length(rules), nrow(scenarios), 3))
    for (m in 0:hi[l]) {
      if (m < minimum && n < cap) {
        next
      }
      fn <- 0:min(m, max(fn_max))
      fp <- 0:min(n - m, max(fp_max))
      win <- outer(fn <= sens[m + 1], fp <= spec[n - m + 1], "&") & m >= minimum
      if (n < cap) {
        k <- 0:(cap - n)
        w <- extraDistr::dbbinom(k, cap - n, 0.1 + m, 0.1 + (n - m))
        a <- future_pass(m, k, fn, sens)
        b <- future_pass(n - m, cap - n - k, fp, spec)
        q <- crossprod(a * (w / sum(w)), b)
        # When k = 0 the Appendix uses one extra positive for sensitivity
        # while keeping the original number of negatives for specificity.
        printed <- q + w[1] / sum(w) * tcrossprod(a[2, ] - a[1, ], b[1, ])
        stop_prob <- list(
          pbinom(500, 10000, pmin(pmax(printed, 0), 1)),
          q < 0.05,
          matrix(0, length(fn), length(fp))
        )
      }
      for (s in seq_len(nrow(scenarios))) {
        i <- seq_len(min(fn_max[s], m) + 1)
        j <- seq_len(min(fp_max[s], n - m) + 1)
        success <- win[i, j, drop = FALSE]
        for (r in seq_along(rules)) {
          z <- matrix(states[[s]][i, j, m + 1, r], length(i))
          probs[m + 1, r, s, 1] <- sum(z[success])
          z[success] <- 0
          if (n == cap) {
            probs[m + 1, r, s, 3] <- sum(z)
          } else {
            lost <- z * stop_prob[[r]][i, j, drop = FALSE]
            probs[m + 1, r, s, 2] <- sum(lost)
            states[[s]][i, j, m + 1, r] <- z - lost
          }
        }
      }
    }
    # Average the conditional probabilities over the reference counts.
    weights <- vapply(
      prevalence,
      function(p) dbinom(0:hi[l], n, p),
      numeric(hi[l] + 1)
    )
    dim(probs) <- c(hi[l] + 1, length(rules) * nrow(scenarios) * 3)
    events[[l]] <- crossprod(weights, probs)
  }
  panel <- expand.grid(
    prevalence = prevalence,
    rule = rules,
    scenario = scenarios$scenario,
    stringsAsFactors = FALSE
  )
  win <- futile <- failed <- numeric(nrow(panel))
  panel$mean_n <- 0
  for (l in seq_along(looks)) {
    a <- matrix(events[[l]], ncol = 3)
    win <- win + a[, 1]
    futile <- futile + a[, 2]
    failed <- failed + a[, 3]
    panel$mean_n <- panel$mean_n + looks[l] * rowSums(a)
  }
  stopifnot(max(abs(win + futile + failed - 1)) < 1e-10)
  panel$success <- win
  panel$early <- win - a[, 1]
  panel$futility <- futile
  panel
}
```

``` r

joint_curves <- joint_probabilities((150:300) / 1000)
```

``` r

at20 <- subset(joint_curves, rule == "appendix" & prevalence == 0.20)
```

| Scenario         | Success | Early success | Futility | Mean N |
|:-----------------|--------:|--------------:|---------:|-------:|
| Alternative      | 92.353% |        91.06% |    6.00% |  391.8 |
| Sensitivity null |  4.537% |         4.37% |   94.29% |  381.5 |
| Specificity null |  4.710% |         4.53% |   94.19% |  380.7 |

At 20% prevalence, **joint power is 92.35%**. The one-sided type I error
rates are 4.54% with sensitivity of 0.70 and perfect specificity, and
4.71% with perfect sensitivity and specificity of 0.90. Mean enrolment
under the alternative is 391.8 participants.

### What if futility is non-binding?

Ignoring every futility recommendation gives an upper bound on the
probability of success. For any fixed sequence of histology results,
changing an incorrect classification to a correct one cannot prevent a
joint crossing of the posterior boundaries when futility is ignored. The
largest crossing probability under either component of the null
therefore occurs with that endpoint at its goal and the other endpoint
perfect.

``` r

bounds <- subset(joint_curves, rule == "no_futility" & prevalence == 0.20)
```

At 20% prevalence, the two crossing probabilities are 4.68% and 4.85%.
Their maximum bounds the one-sided type I error rate over the full joint
null hypothesis **at this prevalence**.

## Power and type I error across prevalences

We evaluate the same rules from 15% to 30% prevalence in increments of
0.1 percentage points. The table shows selected values. The two null
columns give one-sided type I error rates. Mean enrolment is under the
alternative.

Identify the prevalences meeting the power and type I error targets

``` r

by_rule <- function(name) {
  x <- subset(joint_curves, rule == name)
  alt <- subset(x, scenario == "alternative")
  data.frame(
    prevalence = alt$prevalence,
    power = alt$success,
    sens_null = x$success[x$scenario == "sensitivity_null"],
    spec_null = x$success[x$scenario == "specificity_null"],
    mean_n = alt$mean_n
  )
}
grid <- by_rule("appendix")
exact <- by_rule("exact")
no_fut <- by_rule("no_futility")
eligible <- function(x) with(x, power >= 0.90 & sens_null <= 0.05 & spec_null <= 0.05)
passing <- grid$prevalence[eligible(grid)]
stopifnot(
  identical(passing, exact$prevalence[eligible(exact)]),
  all(diff(round(1000 * passing)) == 1)
)
```

| Prevalence | Joint power | Sensitivity null | Specificity null | Mean N |
|-----------:|------------:|-----------------:|-----------------:|-------:|
|      15.0% |      84.19% |           3.840% |           3.823% |  481.5 |
|      17.5% |      89.06% |           4.241% |           4.318% |  431.6 |
|      20.0% |      92.35% |           4.537% |           4.710% |  391.8 |
|      22.5% |      94.69% |           4.787% |           5.038% |  359.6 |
|      25.0% |      96.30% |           4.999% |           5.346% |  333.0 |
|      27.5% |      97.38% |           5.176% |           5.636% |  311.2 |
|      30.0% |      98.11% |           5.333% |           5.886% |  293.1 |

**The design does not meet the targets throughout the range.** With
binding futility, joint power reaches 90% and both partial-null error
rates remain at or below 5% at the grid points from 18.2% through 22.1%.
We compare unrounded probabilities with the targets. For example, at
22.2% prevalence the specificity-null error rate is 5.0007%.

![Power increases from 84% to 98% across prevalences of 15% to 30%. The
specificity-null error crosses 5% first, followed by the
sensitivity-null error.](julian_files/figure-html/prevalence-plot-1.png)

The dashed lines mark the targets. At 15% prevalence, only 105 histology
positives are expected by 700 participants. Even without futility
stopping, joint power is only 85.17%. At higher prevalence, more trials
are eligible for early success. The specificity-null error first exceeds
5% at 22.2% on the grid, followed by the sensitivity-null error at
25.1%. Both exceed 5% at 30% prevalence.

## Checking the design with `adaptDiag`

With `method = "exact"`,
[`multi_trial()`](https://graemeleehickey.github.io/adaptDiag/reference/multi_trial.md)
conditions on the number of additional histology positives, multiplies
the two conditional probabilities of meeting the posterior criteria, and
averages over the predictive distribution of this count. We stop for
futility when the resulting probability is strictly below 0.05. This
avoids the variability of 10,000 predictive draws. Across the grid, the
largest absolute difference from the Appendix calculation is 0.013
percentage points for power and 0.002 percentage points for type I
error. Both approaches identify the same grid points meeting the
targets.

We also simulate the design at 20% prevalence, including less favourable
values of the other endpoint and the scenario in which both parameters
are at their performance goals.

Summarise the simulated trials and calculate exact confidence intervals

``` r

assess <- function(fit, min_pos, min_neg) {
  out <- summarise_trials(
    fit,
    min_pos = min_pos,
    min_neg = min_neg,
    fut = 0.05,
    details = TRUE,
    print_table = FALSE
  )
  a <- fit$args
  wins <- sum(out$trials$decision %in% c("early win", "late win"))
  ci <- binom.test(wins, a$n_trials)$conf.int
  stopifnot(wins / a$n_trials == out$summary$power)
  data.frame(
    endpoint = a$endpoint,
    sensitivity = a$sens_true,
    specificity = a$spec_true,
    prevalence = a$prev_true,
    threshold = a$succ_sens,
    max_n = max(a$n_at_looks),
    min_pos,
    min_neg,
    seed = a$seed,
    trials = a$n_trials,
    successes = wins,
    lower = ci[1],
    upper = ci[2],
    early = mean(out$trials$decision == "early win"),
    out$summary
  )
}
```

``` r

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
workers <- 4L

joint_trial <- function(sensitivity, specificity, prevalence, trials, seed) {
  fit <- multi_trial(
    sens_true = sensitivity,
    spec_true = specificity,
    prev_true = prevalence,
    endpoint = "both",
    sens_pg = 0.70,
    spec_pg = 0.90,
    succ_sens = 0.985,
    succ_spec = 0.985,
    prior_sens = c(0.1, 0.1),
    prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1),
    n_at_looks = seq(200, 700, 50),
    method = "exact",
    n_trials = trials,
    seed = seed,
    ncores = workers
  )
  assess(fit, min_pos = 60, min_neg = 0)
}
```

``` r

joint <- rbind(
  joint_trial(0.824, 0.963, 0.20, 20000L, seed = 72001L),
  joint_trial(0.70, 1.00, 0.20, 20000L, seed = 72002L),
  joint_trial(1.00, 0.90, 0.20, 20000L, seed = 72003L),
  joint_trial(0.70, 0.963, 0.20, 10000L, seed = 72004L),
  joint_trial(0.824, 0.90, 0.20, 10000L, seed = 72005L),
  joint_trial(0.70, 0.90, 0.20, 20000L, seed = 72006L)
)
```

| Sensitivity | Specificity | Trials | Success |     95% interval | Mean N |
|------------:|------------:|-------:|--------:|-----------------:|-------:|
|       0.824 |       0.963 |  20000 |  92.30% | 91.92% to 92.66% |  391.6 |
|       0.700 |       1.000 |  20000 |   4.49% |   4.20% to 4.78% |  381.3 |
|       1.000 |       0.900 |  20000 |   4.83% |   4.54% to 5.14% |  380.6 |
|       0.700 |       0.963 |  10000 |   4.38% |   3.99% to 4.80% |  383.0 |
|       0.824 |       0.900 |  10000 |   4.06% |   3.68% to 4.47% |  375.7 |
|       0.700 |       0.900 |  20000 |   0.14% |   0.10% to 0.21% |  332.7 |

The pointwise 95% exact binomial intervals quantify simulation
uncertainty. The numerical results with exact prediction for the
alternative and the two partial nulls fall within the corresponding
intervals in the first three rows. When both parameters are at their
performance goals, the estimated probability of joint success is only
0.145%. Assessing that scenario alone would understate the type I error
rate under the partial nulls.

Compare the simulations with the numerical results at seven prevalences

``` r

# Reuse the primary power result at 20% and simulate the remaining points.
power_grid <- function(primary, simulate, first_seed) {
  prevalence <- seq(0.15, 0.30, by = 0.025)
  grid <- do.call(
    rbind,
    lapply(seq_along(prevalence), function(i) {
      p <- prevalence[i]
      if (p == 0.20) {
        return(primary)
      }
      simulate(
        prevalence = p,
        trials = if (p == 0.15) 20000L else 5000L,
        seed = first_seed + i
      )
    })
  )
  # One-sided exact lower limits, simultaneous across both designs.
  grid$power_lower <- with(
    grid,
    qbeta(0.05 / 14, successes, trials - successes + 1)
  )
  grid
}
```

``` r

joint_grid <- power_grid(
  joint[1, ],
  function(...) {
    joint_trial(0.824, 0.963, ...)
  },
  first_seed = 74000L
)
```

``` r

# Match the simulation scenarios to the exact-prediction calculation.
check_run <- function(sim, name) {
  ref <- subset(joint_curves, rule == "exact" & scenario == name)
  ref <- ref[match(round(sim$prevalence, 3), ref$prevalence), ]
  stopifnot(
    all(abs(ref$success - sim$power) < 5 * sim$power_mcse),
    all(abs(ref$mean_n - sim$n_avg) < 5 * sim$n_avg_mcse)
  )
}
check_run(joint_grid, "alternative")
check_run(joint[2, ], "sensitivity_null")
check_run(joint[3, ], "specificity_null")
# Check the independently computed 20% values for the Appendix rules.
primary <- subset(joint_curves, rule == "appendix" & prevalence == 0.20)
stopifnot(
  max(abs(primary$success - c(0.9235261883, 0.0453676065, 0.0471036874))) <
    1e-9,
  all(
    joint_curves$success[joint_curves$rule == "appendix"] <=
      joint_curves$success[joint_curves$rule == "no_futility"] + 1e-12
  )
)
```

## References

Broglio KR, Connor JT, Berry SM (2014). Not too big, not too small: a
Goldilocks approach to sample size selection. *Journal of
Biopharmaceutical Statistics*, **24**(3), 685–705.
[doi:10.1080/10543406.2014.888569](https://doi.org/10.1080/10543406.2014.888569).

Julian TB, Blumencranz P, Deck K, Whitworth P, Berry DA, Berry SM, et
al. (2008). Novel intraoperative molecular test for sentinel lymph node
metastases in patients with early-stage breast cancer. *Journal of
Clinical Oncology*, **26**(20), 3338–3345.
[doi:10.1200/JCO.2007.14.0665](https://doi.org/10.1200/JCO.2007.14.0665).

Stark M, Zapf A (2020). Sample size calculation and re-estimation based
on the prevalence in a single-arm confirmatory diagnostic accuracy
study. *Statistical Methods in Medical Research*, **29**(10), 2958–2971.
[doi:10.1177/0962280220913588](https://doi.org/10.1177/0962280220913588).
