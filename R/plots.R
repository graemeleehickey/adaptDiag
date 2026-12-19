#' Plot diagnostic trial decisions and probabilities
#'
#' @param x,object A simulation or its detailed summary.
#' @param type Choose `"stopping"` for the probability of each decision by look, `"sample_size"` for enrolment at stopping, `"prediction"` for predictive probabilities at interim analyses, or `"trajectory"` for one trial's posterior probabilities.
#' @param trial Trial number for a trajectory.
#' @param ... For a simulation, stopping rules passed to `summary()`. For a detailed summary the stored rules are used.
#' @details All plots exclude looks after stopping. Stopping proportions use all simulated trials as the denominator. Predictive probabilities are shown for trials that reached each interim analysis. The prediction plot includes looks at which the reference counts are insufficient and shows the futility threshold as a dashed line. A prediction is not available at the final look. Trajectory plots show the posterior probability of exceeding each selected performance goal, with the corresponding threshold in the same colour.
#' @return `plot()` draws a base R graphic and returns the plotted data invisibly. With ggplot2 installed, `ggplot2::autoplot()` returns a customisable ggplot.
#' @examples
#' fit <- multi_trial(0.9, 0.95, 0.2, n_at_looks = c(50, 75, 100),
#'                    n_trials = 50, method = "exact", seed = 42)
#' result <- summary(fit, min_pos = 5, fut = 0.05)
#' plot(result)
#' plot(result, type = "sample_size")
#' plot(result, type = "prediction")
#' plot(result, type = "trajectory", trial = 1)
#' if (requireNamespace("ggplot2", quietly = TRUE)) ggplot2::autoplot(result)
#' @name trial_plots
NULL

#' @rdname trial_plots
#' @export
plot.adapt_diag_sim <- function(x, type = "stopping", trial = 1, ...) {
  plot(summary(x, ...), type = type, trial = trial)
}

#' @rdname trial_plots
#' @importFrom graphics plot
#' @export
plot.adapt_diag_summary <- function(x, type = "stopping", trial = 1, ...) {
  check_unused(...)
  p <- plot_values(x, type, trial)
  d <- p$data
  xlab <- "Participants enrolled"
  if (type %in% c("stopping", "sample_size")) {
    heights <- matrix(d$value, ncol = length(unique(d$n)))
    top <- if (type == "stopping") 1.25 else 1
    graphics::barplot(
      heights,
      names.arg = unique(d$n),
      col = p$colours,
      border = NA,
      ylim = c(0, top),
      yaxt = "n",
      xlab = xlab,
      ylab = p$y,
      main = p$title
    )
    graphics::axis(2, at = seq(0, 1, 0.2), las = 1)
  } else if (type == "prediction") {
    graphics::boxplot(
      value ~ n,
      data = d,
      las = 1,
      ylim = c(0, 1),
      col = "#96D8CD",
      xlab = xlab,
      ylab = p$y,
      main = p$title
    )
    graphics::abline(h = p$limits, lty = 2, col = "#AA481B")
  } else {
    plot(
      range(d$n),
      c(0, 1.15),
      type = "n",
      xaxt = "n",
      yaxt = "n",
      xlab = xlab,
      ylab = p$y,
      main = p$title
    )
    graphics::axis(1, at = unique(d$n))
    graphics::axis(2, at = seq(0, 1, 0.2), las = 1)
    for (key in names(p$colours)) {
      z <- d[d$series == key, ]
      graphics::abline(h = p$limits[key], lty = 2, col = p$colours[key])
      graphics::lines(
        z$n,
        z$value,
        type = "o",
        pch = 16,
        lwd = 2,
        col = p$colours[key]
      )
    }
  }
  if (type %in% c("trajectory", "stopping")) {
    graphics::legend(
      "top",
      names(p$colours),
      fill = p$colours,
      border = NA,
      ncol = min(2, length(p$colours)),
      cex = 0.85,
      bty = "n"
    )
  }
  invisible(d)
}

#' @rdname trial_plots
#' @exportS3Method ggplot2::autoplot
autoplot.adapt_diag_sim <- function(object, type = "stopping", trial = 1, ...) {
  autoplot.adapt_diag_summary(summary(object, ...), type = type, trial = trial)
}

#' @rdname trial_plots
#' @importFrom rlang .data
#' @exportS3Method ggplot2::autoplot
autoplot.adapt_diag_summary <- function(
  object,
  type = "stopping",
  trial = 1,
  ...
) {
  check_unused(...)
  p <- plot_values(object, type, trial)
  g <- ggplot2::ggplot(
    p$data,
    ggplot2::aes(x = factor(.data$n), y = .data$value)
  )
  if (type == "stopping") {
    g <- g +
      ggplot2::geom_col(
        ggplot2::aes(fill = .data$series),
        width = 0.75,
        position = ggplot2::position_stack(reverse = TRUE)
      ) +
      ggplot2::scale_fill_manual(values = p$colours)
  } else if (type == "sample_size") {
    g <- g + ggplot2::geom_col(fill = p$colours, width = 0.75)
  } else if (type == "prediction") {
    g <- g +
      ggplot2::geom_boxplot(fill = "#96D8CD", width = 0.55) +
      ggplot2::geom_hline(
        yintercept = p$limits,
        linetype = 2,
        colour = "#AA481B"
      )
  } else {
    g <- ggplot2::ggplot(
      p$data,
      ggplot2::aes(x = .data$n, y = .data$value, colour = .data$series)
    ) +
      ggplot2::geom_hline(
        data = data.frame(series = names(p$limits), limit = unname(p$limits)),
        ggplot2::aes(yintercept = .data$limit, colour = .data$series),
        linetype = 2
      ) +
      ggplot2::scale_colour_manual(values = p$colours) +
      ggplot2::scale_x_continuous(breaks = unique(p$data$n))
    if (length(unique(p$data$n)) > 1L) {
      g <- g + ggplot2::geom_line(linewidth = 0.8)
    }
    g <- g + ggplot2::geom_point(size = 2)
  }
  g +
    ggplot2::labs(
      x = "Participants enrolled",
      y = p$y,
      title = p$title,
      fill = NULL,
      colour = NULL
    ) +
    ggplot2::expand_limits(y = c(0, 1)) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank()
    )
}

plot_values <- function(x, type, trial) {
  if (
    length(type) != 1L ||
      !type %in% c("stopping", "sample_size", "prediction", "trajectory")
  ) {
    stop("Choose type 'stopping', 'sample_size', 'prediction', or 'trajectory'")
  }
  args <- x$simulation$args
  looks <- args$n_at_looks
  z <- x$trials
  if (type == "sample_size") {
    d <- data.frame(
      n = looks,
      value = as.numeric(colSums(x$decisions)) / nrow(z)
    )
    return(list(
      data = d,
      title = "Enrolment at stopping",
      y = "Proportion of trials",
      colours = "#18668A"
    ))
  }
  if (type == "stopping") {
    colours <- c(
      "Success" = "#137E72",
      "Futility" = "#CA6126",
      "Final non-success" = "#647992",
      "Insufficient cases" = "#DBC16B"
    )
    reason <- rep("Insufficient cases", nrow(z))
    reason[is_win(z$decision)] <- "Success"
    reason[z$decision == "stop for futility"] <- "Futility"
    reason[z$decision == "no stopping"] <- "Final non-success"
    d <- expand.grid(series = names(colours), n = looks, KEEP.OUT.ATTRS = FALSE)
    d$value <- as.numeric(table(
      factor(reason, levels = names(colours)),
      factor(z$n, levels = looks)
    )) /
      nrow(z)
    return(list(
      data = d,
      title = "Stopping decisions by look",
      y = "Proportion of trials",
      colours = colours
    ))
  }
  sims <- x$simulation$sims
  if (type == "prediction") {
    if (length(looks) == 1L) {
      stop("Predictive probabilities require at least one interim look")
    }
    keep <- sims$n <= z$n[sims$trial] & sims$n < max(looks)
    d <- data.frame(
      n = sims$n[keep],
      value = sims[[paste0("ppp_succ_", args$endpoint)]][keep]
    )
    return(list(
      data = d,
      title = "Predictions at interim looks",
      y = "Predictive probability of success",
      limits = x$rules$fut
    ))
  }
  check_count(trial, "trial")
  if (trial > nrow(z)) {
    stop("trial exceeds the number of simulations")
  }
  path <- sims[sims$trial == trial & sims$n <= z$n[trial], ]
  colours <- c(Sensitivity = "#166392", Specificity = "#B7531F")
  limits <- c(
    Sensitivity = unname(args$succ_sens),
    Specificity = unname(args$succ_spec)
  )
  d <- rbind(
    if (args$endpoint != "spec") {
      data.frame(n = path$n, value = path$pp_sens, series = "Sensitivity")
    },
    if (args$endpoint != "sens") {
      data.frame(n = path$n, value = path$pp_spec, series = "Specificity")
    }
  )
  keys <- unique(as.character(d$series))
  list(
    data = d,
    title = paste("Trial", trial, "at observed looks"),
    y = "Posterior probability above goal",
    colours = colours[keys],
    limits = limits[keys]
  )
}
