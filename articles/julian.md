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
draws. When there are no additional histology positives in a predictive
draw, the Appendix substitutes one for the sensitivity calculation. The
numerical check below and `adaptDiag` allow zero.

Calculate the type I error rate numerically under each partial null

``` r

# At each denominator, -1 means that even perfect classification is insufficient.
boundaries <- stopping_boundaries(
  n_max = 700, sens_pg = 0.70, spec_pg = 0.90,
  prior_sens = c(0.1, 0.1), prior_spec = c(0.1, 0.1),
  succ_sens = 0.985, succ_spec = 0.985
)
limits <- with(boundaries, split(
  ifelse(is.na(min_correct), -1, n_ref - min_correct), endpoint
))

# Partial nulls for the design in Broglio et al. (2014, Section 6 and Appendix).
# The other endpoint is perfect, so only two counts vary at each analysis.
# Rows index the number in the null stratum and columns its errors.
published_error <- function(prevalence, sens_null, last_futile = 500L) {
  p <- if (sens_null) prevalence else 1 - prevalence
  goal <- if (sens_null) 0.70 else 0.90
  limit <- if (sens_null) limits$sens else limits$spec
  other_limit <- if (sens_null) limits$spec else limits$sens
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

The largest absolute difference between the Appendix (VGAM 1.1-15) and
`adaptDiag` 0.1.1.9000 with MC prediction was 0.010 percentage points.
The two implementations disagreed on joint success in 9 of 80,000 pairs.
In each case, one stopped for futility and the other continued to a
later success.

Like Section 6, `adaptDiag` uses a strict inequality for futility.
Applying the inclusive Appendix rule to the same `adaptDiag` predictions
changed the stopping sample size in 68 trials without changing any
success decisions. In the numerical calculation, changing the futility
cutoff from 500 to 499 successful draws changed the type I error rate by
less than 0.001 percentage points in each scenario.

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

We retain the original schedule, performance goals, posterior
thresholds, and independent Beta(0.1, 0.1) priors. A decision now
requires at least **60 histology-positive participants**. There is no
minimum number of histology negatives. We assume independent
observations, constant prevalence and test performance, and complete
paired test results at each analysis.

1.  Analyse the accumulating data after 200 participants and every 50
    thereafter, up to 700. If there are fewer than 60 histology
    positives, continue to the next analysis or declare failure at 700.
2.  At an eligible analysis, declare success if both posterior
    probabilities of exceeding the performance goals are at least 0.985.
3.  Otherwise, stop for futility at an interim analysis if the
    predictive probability of joint success at 700 is below 0.05. At
    700, declare failure if either criterion is unmet.

We use `method = "exact"` in `adaptDiag` to average over the possible
numbers of additional histology positives and the corresponding test
results. This removes the variability of the 10,000 predictive draws at
each interim analysis. We also evaluate the [Appendix
rule](#numerical-check), which stops for futility with at most 500
successful draws.

At 20% prevalence, the probability of reaching the minimum by the first
analysis drops from 83.44% to 0.05%. By 300 participants, 52.30% of
recruitment sequences contain at least 60 histology positives.

## Operating characteristics at 20% prevalence

The joint null hypothesis holds if sensitivity is at most 0.70 or
specificity is at most 0.90 (Stark and Zapf, 2020). We simulate the
alternative, both partial nulls with perfect performance on the other
endpoint, and three further null scenarios. We apply the stopping rules
with and without futility to the same trials.

Summarise each scenario and calculate a 95% confidence interval for
joint success

``` r

assess <- function(fit) {
  out <- summarise_trials(
    fit, min_pos = 60, min_neg = 0, fut = 0.05,
    details = TRUE, print_table = FALSE
  )
  no_fut <- summarise_trials(
    fit, min_pos = 60, min_neg = 0, fut = 0, print_table = FALSE
  )
  a <- fit$args
  wins <- sum(out$trials$decision %in% c("early win", "late win"))
  ci <- binom.test(wins, a$n_trials)$conf.int
  stopifnot(wins / a$n_trials == out$summary$power, no_fut$power >= out$summary$power)
  data.frame(
    endpoint = a$endpoint,
    sensitivity = a$sens_true,
    specificity = a$spec_true,
    prevalence = a$prev_true,
    threshold = a$succ_sens,
    max_n = max(a$n_at_looks),
    min_pos = out$rules$min_pos,
    min_neg = out$rules$min_neg,
    seed = a$seed,
    trials = a$n_trials,
    successes = wins,
    lower = ci[1],
    upper = ci[2],
    early = mean(out$trials$decision == "early win"),
    out$summary,
    no_futility = no_fut$power,
    no_futility_mcse = no_fut$power_mcse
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
  assess(fit)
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

| Sensitivity | Specificity | Trials | Success (95% CI) | Early success | Futility | Mean N |
|---:|---:|---:|---:|---:|---:|---:|
| 0.824 | 0.963 | 20,000 | 92.295% (91.92–92.66%) | 91.01% | 6.09% | 391.6 |
| 0.700 | 1.000 | 20,000 | 4.485% (4.20–4.78%) | 4.33% | 94.24% | 381.3 |
| 1.000 | 0.900 | 20,000 | 4.835% (4.54–5.14%) | 4.71% | 94.19% | 380.6 |
| 0.700 | 0.963 | 10,000 | 4.380% (3.99–4.80%) | 4.24% | 94.34% | 383.0 |
| 0.824 | 0.900 | 10,000 | 4.060% (3.68–4.47%) | 3.85% | 95.01% | 375.7 |
| 0.700 | 0.900 | 20,000 | 0.145% (0.10–0.21%) | 0.14% | 99.80% | 332.7 |

With binding futility, **estimated joint power is 92.295%** and mean
enrolment is 391.6 participants. The estimated one-sided type I error
rates are 4.485% under the sensitivity null and 4.835% under the
specificity null. When both endpoints are at their goals, the estimated
probability of joint success is only 0.145%. Assessing this last
scenario alone would substantially understate the type I error under the
partial nulls.

The pointwise 95% exact binomial intervals quantify simulation
uncertainty. The interval for the specificity null includes 5%, so the
simulation alone does not establish control at that level. We check the
probabilities numerically below.

## Power and type I error across prevalences

We repeat the simulations at seven prevalences from 15% to 30%. We use
20,000 trials per partial null at each prevalence. For power, we use
20,000 trials at 15% and 20% prevalence and 5,000 elsewhere. We reuse
the trials at 20%.

``` r

# Reuse the same 20% trials in the prevalence comparison.
simulate_grid <- function(primary, trials, first_seed) {
  prevalence <- seq(0.15, 0.30, by = 0.025)
  do.call(rbind, lapply(seq_along(prevalence), function(i) {
    if (prevalence[i] == 0.20) {
      return(primary)
    }
    joint_trial(
      primary$sensitivity, primary$specificity, prevalence[i],
      trials = trials[i], seed = first_seed + i
    )
  }))
}

joint_grid <- simulate_grid(joint[1, ], c(20000L, 5000L, 20000L, rep(5000L, 4)), 74000L)
sens_grid <- simulate_grid(joint[2, ], rep(20000L, 7), 75000L)
spec_grid <- simulate_grid(joint[3, ], rep(20000L, 7), 76000L)

# Simultaneous one-sided limits for power in both vignettes.
joint_grid$power_lower <- with(
  joint_grid,
  qbeta(0.05 / 14, successes, trials - successes + 1)
)
```

| Prevalence | Joint power | Lower limit | Sensitivity null | Specificity null | Mean N |
|-----------:|------------:|------------:|-----------------:|-----------------:|-------:|
|      15.0% |     84.550% |      83.85% |           3.885% |           3.830% |  480.9 |
|      17.5% |     88.840% |      87.59% |           4.335% |           4.355% |  431.7 |
|      20.0% |     92.295% |      91.77% |           4.485% |           4.835% |  391.6 |
|      22.5% |     95.120% |      94.24% |           4.640% |           5.045% |  358.4 |
|      25.0% |     96.460% |      95.70% |           5.080% |           5.385% |  334.8 |
|      27.5% |     97.360% |      96.69% |           4.900% |           5.840% |  310.0 |
|      30.0% |     98.020% |      97.43% |           5.480% |           6.010% |  294.2 |

The one-sided lower limits for power have at least 95% simultaneous
coverage across the seven prevalences in this example and the seven in
the [sensitivity-only
example](https://graemeleehickey.github.io/adaptDiag/articles/type1-error.md),
using a Bonferroni adjustment. The two null columns estimate one-sided
type I error. Mean enrolment is under the alternative.

At 25% prevalence, the estimated error rate under the sensitivity null
is just above 5%, whereas at 27.5% it is just below 5%. Both confidence
intervals include 5%. We therefore use a numerical calculation to locate
the crossings more precisely.

## Numerical check of the stopping rules

We calculate operating characteristics at 151 prevalences in increments
of 0.1 percentage points. We use
[`stopping_boundaries()`](https://graemeleehickey.github.io/adaptDiag/reference/stopping_boundaries.md)
for both posterior criteria and average over possible trial outcomes. We
compare exact prediction, the Appendix rule with 10,000 predictive
draws, and no futility stopping. For the Appendix rule, we integrate
over the binomial distribution of successful draws and retain the
Appendix convention for zero additional positives.

Calculate the probabilities of success, futility, and final failure at
each analysis

Given m histology positives among n participants, the probability that
participant n is positive is m/n. We use this result to update the
distribution of false negatives and false positives among trials still
recruiting. At each analysis, we average the conditional stopping
probabilities over the binomial distribution of m for each prevalence.
The excluded tails account for less than 10^{-11} probability per
scenario.

``` r

# Conditional on m positives among n participants, the nth is positive
# with probability m/n. Put m first so the weights apply to each table.
advance_joint <- function(state, from, to, upper, se, sp) {
  use <- seq_len(upper + 1L)
  x <- aperm(state[, , use, , drop = FALSE], c(3, 1, 2, 4))
  for (n in seq.int(from + 1L, to)) {
    p <- (0:upper) / n
    # An incorrect result adds one error in the corresponding stratum.
    pos <- se * x
    if (se < 1) {
      pos[, -1, , ] <- pos[, -1, , , drop = FALSE] +
        (1 - se) * x[, -dim(x)[2], , , drop = FALSE]
    }
    neg <- sp * x
    if (sp < 1) {
      neg[, , -1, ] <- neg[, , -1, , drop = FALSE] +
        (1 - sp) * x[, , -dim(x)[3], , drop = FALSE]
    }
    # A positive result requires m - 1 previous positives. At m = 0
    # its weight is zero, so the first row is a placeholder.
    x <- p * pos[c(1L, seq_len(upper)), , , , drop = FALSE] + (1 - p) * neg
  }
  state[, , use, ] <- aperm(x, c(2, 3, 1, 4))
  state
}
```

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
  sens <- limits$sens
  spec <- limits$spec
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

Check the simulated operating characteristics at all seven prevalences

``` r

check_run <- function(sim, scenario_name) {
  reference <- function(rule_name) {
    ref <- subset(joint_curves, rule == rule_name & scenario == scenario_name)
    ref[match(round(sim$prevalence, 3), ref$prevalence), ]
  }
  binding <- reference("exact")
  no_fut <- reference("no_futility")
  early_mcse <- with(sim, sqrt(early * (1 - early) / (trials - 1)))
  stopifnot(
    all(abs(binding$success - sim$power) < 5 * sim$power_mcse),
    all(abs(binding$early - sim$early) < 5 * early_mcse),
    all(abs(binding$mean_n - sim$n_avg) < 5 * sim$n_avg_mcse),
    all(abs(binding$futility - sim$stop_futility) < 5 * sim$stop_futility_mcse),
    all(abs(no_fut$success - sim$no_futility) < 5 * sim$no_futility_mcse)
  )
  abs(binding$success - sim$power) / sim$power_mcse
}
differences <- c(
  check_run(joint_grid, "alternative"),
  check_run(sens_grid, "sensitivity_null"),
  check_run(spec_grid, "specificity_null")
)
```

``` r

at20 <- subset(joint_curves, prevalence == 0.20)
exact <- subset(at20, rule == "exact")
appendix <- subset(at20, rule == "appendix")
bounds <- subset(at20, rule == "no_futility")
# Check against the independently calculated Appendix probabilities at 20%.
stopifnot(
  max(abs(appendix$success - c(0.9235261883, 0.0453676065, 0.0471036874))) < 1e-9
)
```

| Scenario         | Exact prediction | Appendix rule | No futility |
|:-----------------|-----------------:|--------------:|------------:|
| Alternative      |          92.366% |       92.353% |     93.478% |
| Sensitivity null |           4.538% |        4.537% |      4.680% |
| Specificity null |           4.712% |        4.710% |      4.853% |

**At 20% prevalence both futility rules meet the power and type I error
targets.** The table gives the probabilities of joint success under each
rule. Across all 21 combinations of prevalence and scenario, the largest
absolute difference between the simulated and numerical probabilities
with exact prediction was 1.79 Monte Carlo standard errors.

### What if futility is non-binding?

Ignoring every futility recommendation gives an upper bound on the
probability of success. For any fixed sequence of histology results,
changing an incorrect classification to a correct one cannot prevent a
joint crossing of the posterior boundaries when futility is ignored. The
largest crossing probability under either component of the null
therefore occurs with that endpoint at its goal and the other endpoint
perfect.

At 20% prevalence, the larger of the two crossing probabilities is
4.853%. This bounds the one-sided type I error rate over the full joint
null hypothesis **at this prevalence**.

### At which prevalences are both targets met?

Compare the unrounded probabilities with the targets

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
grid <- by_rule("exact")
appendix_grid <- by_rule("appendix")
no_fut <- by_rule("no_futility")
eligible <- function(x) with(x, power >= 0.90 & sens_null <= 0.05 & spec_null <= 0.05)
passing <- grid$prevalence[eligible(grid)]
stopifnot(
  identical(passing, appendix_grid$prevalence[eligible(appendix_grid)]),
  all(diff(round(1000 * passing)) == 1),
  all(grid$power <= no_fut$power, appendix_grid$power <= no_fut$power),
  all(grid$sens_null <= no_fut$sens_null, grid$spec_null <= no_fut$spec_null),
  all(appendix_grid$sens_null <= no_fut$sens_null,
      appendix_grid$spec_null <= no_fut$spec_null)
)
```

**The design does not meet the targets throughout the range.** With
binding futility, both methods meet the power and partial-null error
targets at the grid points from 18.2% through 22.1%. At 22.2%
prevalence, the specificity-null error rate is 5.0016% with exact
prediction and 5.0007% with the Appendix rule.

![Power rises with prevalence. The specificity-null error rate crosses
5% before the sensitivity-null error rate. Simulated estimates are close
to the numerical
curves.](julian_files/figure-html/prevalence-plot-1.png)

The solid curves show the numerical probabilities with exact prediction.
The points and vertical bars show the simulation estimates and pointwise
95% exact binomial intervals. The dashed lines mark the targets.

At 15% prevalence, only 105 histology positives are expected by 700
participants. Even without futility stopping, joint power is only
85.17%. At higher prevalence, more trials are eligible for early
success. With exact prediction the specificity-null error first exceeds
5% at 22.2% on the grid, followed by the sensitivity-null error at
25.1%. Both exceed 5% at 30% prevalence.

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
