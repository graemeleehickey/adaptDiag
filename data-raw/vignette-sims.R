# From the package root, run Rscript data-raw/vignette-sims.R after installation.
# The vignettes display these same chunks and load only the saved summaries.
## ---- setup-sim
library(adaptDiag)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
workers <- 4L

summarise_design <- function(fit, min_pos) {
  s <- summarise_trials(fit, min_pos = min_pos, min_neg = 0,
                        fut = 0.05, print_table = FALSE)
  n <- fit$args$n_trials
  wins <- round(n * s$power)
  ci <- binom.test(wins, n)$conf.int
  data.frame(
    seed = fit$args$seed, trials = n, successes = wins,
    lower = ci[1], upper = ci[2], s
  )
}

## ---- sensitivity-design
sensitivity_trial <- function(sensitivity, threshold, trials, seed) {
  fit <- multi_trial(
    sens_true = sensitivity, spec_true = 0.963, prev_true = 0.20,
    endpoint = "sens", sens_pg = 0.70, succ_sens = threshold,
    prior_sens = c(0.1, 0.1), prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1), n_at_looks = seq(100, 600, 50),
    method = "exact", n_trials = trials, seed = seed, ncores = workers
  )
  data.frame(sensitivity, threshold, summarise_design(fit, min_pos = 35))
}

## ---- screen
thresholds <- seq(0.950, 0.995, by = 0.005)
screen <- do.call(rbind, lapply(thresholds, function(threshold) {
  sensitivity_trial(0.70, threshold, trials = 5000L, seed = 1234L)
}))
eligible <- screen$threshold[screen$upper < 0.05]
if (!length(eligible)) stop("No candidate met the screening criterion.")
selected <- min(eligible)

## ---- confirm
confirmation <- sensitivity_trial(0.70, selected, trials = 20000L, seed = 2345L)
power <- sensitivity_trial(0.824, selected, trials = 10000L, seed = 5678L)

## ---- joint-design
joint_trial <- function(sensitivity, specificity, prevalence, trials, seed) {
  fit <- multi_trial(
    sens_true = sensitivity, spec_true = specificity, prev_true = prevalence,
    endpoint = "both", sens_pg = 0.70, spec_pg = 0.90,
    prior_sens = c(0.1, 0.1), prior_spec = c(0.1, 0.1),
    prior_prev = c(0.1, 0.1), succ_sens = 0.985, succ_spec = 0.985,
    n_at_looks = seq(200, 700, 50), method = "exact",
    n_trials = trials, seed = seed, ncores = workers
  )
  data.frame(sensitivity, specificity, prevalence,
             summarise_design(fit, min_pos = 30))
}

## ---- joint-scenarios
alternative <- joint_trial(0.824, 0.963, 0.20, trials = 5000L, seed = 3456L)
nulls <- rbind(
  joint_trial(0.70, 0.90, 0.20, trials = 10000L, seed = 4567L),
  joint_trial(0.70, 1.00, 0.20, trials = 10000L, seed = 5678L),
  joint_trial(1.00, 0.90, 0.20, trials = 10000L, seed = 6789L)
)

## ---- prevalence-grid
prevalence <- seq(0.15, 0.30, by = 0.025)
grid <- do.call(rbind, lapply(prevalence, function(p) {
  joint_trial(0.824, 0.963, p, trials = 2000L, seed = 7890L)
}))

## ---- save-results
results <- list(
  screen = screen, confirmation = confirmation, power = power,
  alternative = alternative, nulls = nulls, grid = grid,
  code = readLines("data-raw/vignette-sims.R"),
  session = capture.output(sessionInfo()),
  package_version = as.character(packageVersion("adaptDiag")),
  source_md5 = tools::md5sum(file.path("R", c(
    "multi_trial.R", "validation.R", "sim_data.R", "single_trial.R",
    "analysis.R", "summarise_trials.R"
  )))
)
print(screen)
print(rbind(confirmation, power))
print(rbind(alternative, nulls, grid))
save(results, file = "vignettes/vignette-sims.rda", compress = "xz")
