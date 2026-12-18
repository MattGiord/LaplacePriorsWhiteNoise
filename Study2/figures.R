# Study 2 (Section 4.2): figures of the largest RMSEs against n (one per loss), and
# posterior means and marginal credible intervals of the wavelet coefficients for
# the flat, dense and sparse ground truths. Run from the main folder of the repository with
# Study2/run_study2.R, after Study2/risks.R.
source("Core/posterior.R")
source("Core/risks.R")
source("Core/plot_helpers.R")
source("Core/settings.R")

# Colours of the priors, in the order of the table of priors.
study2_colours <- c("#007982", "#AB4C29", "#75659A", "#376CB2", "#B07D2B", "#4F7F3A")

# Largest RMSE in the loss H^s against n, for each prior: raw (or normalised by the
# minimax rate) and, if the grid extends beyond rebase_at, rebased at rebase_at with
# the predicted slopes. The marker shows which truth attains the maximum.
draw_study2_maximum <- function(risks, priors, path, beta, s, rebase_at = 1e12) {
  extended <- max(risks$n) > rebase_at
  modes <- if (extended) c("normalised", "rebased") else c("raw", "normalised")
  panels <- length(modes)
  if (!is.null(path)) {  # path = NULL: draw on the current device (e.g. the Plots pane)
    pdf(path, width = 7.5, height = 3.9, pointsize = 10, useDingbats = FALSE)
    on.exit(dev.off())
  }
  colours <- rep_len(study2_colours, nrow(priors))
  labels <- pretty_prior_label(priors$prior)
  truths <- c("Flat", "Dense", "Sparse")
  markers <- setNames(c(16, 15, 17), truths)
  shown <- risks[risks$max_posterior_rms, ]
  # Monte Carlo RMSEs (largest over all truths), if available, shown as open circles.
  monte_carlo <- NULL
  if ("mc_rms" %in% names(risks) && any(!is.na(risks$mc_rms))) {
    monte_carlo <- aggregate(mc_rms ~ n + prior, risks[!is.na(risks$mc_rms), ], max)
  }
  decade <- seq.int(ceiling(log10(min(shown$n))), floor(log10(max(shown$n))))
  loss_symbol <- if (s == 0) quote(L^2) else bquote(H^.(s))
  # Predicted exponents from (3.3) of the article, used for the rebased reference lines.
  lambda <- setNames(contraction_exponent(beta, priors$alpha, priors$kappa, s), priors$prior)
  target_rate <- (beta - s) / (2 * beta + 1)
  exponent_label <- round(target_rate, 4)
  # Priors whose predicted growth over the rebased range exceeds a factor 3 are
  # shown only in the first panel, so that the closer priors remain readable.
  growth <- (max(risks$n) / rebase_at)^(target_rate - lambda)
  rebased_priors <- priors$prior[growth <= 3]
  line_types <- rep_len(1:6, nrow(priors))
  layout(rbind(rep(1L, panels), seq_len(panels) + 1L, rep(panels + 2L, panels)),
         heights = c(.28, 1, .14))
  par(oma = c(.03, .7, .12, .23), mgp = c(2.2, .62, 0), las = 1, tcl = -.28)

  par(mar = rep(0, 4))
  plot.new()
  legend("center", legend = labels, col = colours, lwd = 1.8, lty = line_types,
         ncol = 2L, bty = "n", cex = .9)

  for (mode in modes) {
    rebased <- mode == "rebased"
    par(mar = c(3, 4.55, if (extended) 1.65 else .6, .9))
    panel <- shown
    ticks <- if (extended) decade[decade == min(decade) | decade %% 2L == 0L] else decade
    if (rebased) {
      panel <- panel[panel$n >= rebase_at & panel$prior %in% rebased_priors, ]
      ticks <- decade[decade >= log10(rebase_at)]
    }
    error <- panel$posterior_rms
    if (mode != "raw") error <- error * panel$n^target_rate
    if (rebased) {
      base <- which(panel$n == rebase_at)
      stopifnot(length(base) == length(unique(panel$prior)))
      base_value <- setNames(error[base], panel$prior[base])
      error <- error / base_value[panel$prior]
      reference_n <- 10^seq(log10(rebase_at), log10(max(panel$n)), length.out = 60L)
      predicted <- lapply(unique(panel$prior), function(prior) {
        (reference_n / rebase_at)^(target_rate - lambda[[prior]])
      })
      names(predicted) <- unique(panel$prior)
      ylim <- range(error, unlist(predicted))
    } else {
      ylim <- range(error)
    }
    ylabel <- switch(mode, raw = bquote("Max." ~ .(loss_symbol) ~ "RMSE"),
                     normalised = bquote(n^.(exponent_label) %*% "max." ~ .(loss_symbol) ~ "RMSE"),
                     rebased = "Relative scaled error")
    plot(panel$n, error, type = "n", log = if (rebased) "x" else "xy",
         xaxt = "n", yaxt = if (mode == "raw") "n" else "s", ylim = ylim,
         xlab = expression(n), ylab = "", cex.axis = .91)
    if (rebased) {
      title(bquote("Rebased at" ~ n == 10^.(log10(rebase_at))), line = .93, cex.main = .95)
    }
    if (mode == "raw") {
      powers <- seq.int(ceiling(log10(min(error))), floor(log10(max(error))))
      axis(2, at = 10^powers, cex.axis = .91,
           labels = as.expression(lapply(powers, function(k) bquote(10^.(k)))))
    }
    mtext(ylabel, side = 2, line = 3.2, las = 0)
    abline(v = 10^ticks, col = "#E8EDEE")
    if (rebased) {
      abline(h = 1, col = "#D2DCDD")
      for (p in seq_len(nrow(priors))) if (priors$prior[p] %in% names(predicted)) {
        lines(reference_n, predicted[[priors$prior[p]]], col = adjustcolor(colours[p], .32),
              lwd = 4.5)
      }
      reference_label <- bquote("Predicted" ~ (n / 10^.(log10(rebase_at)))^{.(exponent_label) - lambda})
      legend("topleft", legend = as.expression(list(reference_label)),
             col = adjustcolor("#263841", .32), lwd = 4.5, bty = "n", cex = .82)
    }
    axis(1, at = 10^ticks, cex.axis = .91,
         labels = as.expression(lapply(ticks, function(k) bquote(10^.(k)))))
    for (p in seq_len(nrow(priors))) {
      rows <- which(panel$prior == priors$prior[p])
      if (!length(rows)) next
      rows <- rows[order(panel$n[rows])]
      lines(panel$n[rows], error[rows], col = colours[p], lty = line_types[p], lwd = 1.8)
      marked <- rows[panel$n[rows] %in% 10^ticks]
      points(panel$n[marked], error[marked], pch = markers[panel$maximising_truth[marked]],
             col = colours[p], cex = 1.2)
      if (!is.null(monte_carlo)) {
        d <- monte_carlo[monte_carlo$prior == priors$prior[p], ]
        if (rebased) d <- d[d$n >= rebase_at & d$prior %in% names(base_value), ]
        if (nrow(d)) {
          value <- d$mc_rms
          if (mode != "raw") value <- value * d$n^target_rate
          if (rebased) value <- value / base_value[d$prior]
          points(d$n, value, pch = 1, col = colours[p], cex = .75)
        }
      }
    }
  }
  par(mar = rep(0, 4))
  plot.new()
  entries <- c("Risk driver", truths, if (!is.null(monte_carlo)) "Monte Carlo")
  legend("center", entries, pch = c(NA, markers, if (!is.null(monte_carlo)) 1),
         col = "#263841", pt.cex = c(1.2, 1.2, 1.2, 1.2, if (!is.null(monte_carlo)) .75),
         text.width = strwidth(entries, cex = .91) + .028,
         horiz = TRUE, bty = "n", cex = .91)
}

coefficient_summaries <- function(examples, specs, n, cutoff = 128L, draws = 5000L) {
  set.seed(43133L)
  index <- seq_len(cutoff)
  rows <- list()
  for (kind in names(examples)) {
    example <- examples[[kind]]
    x <- example$observations[index]
    for (p in seq_len(nrow(specs))) {
      g <- g_seq(cutoff, specs$alpha[p], specs$delta[p])
      mean <- posterior_mean_m2(x, g, n)$mean
      intervals <- apply(posterior_sample(x, g, n, draws), 2L, quantile,
                         probs = c(.025, .975), names = FALSE)
      rows[[length(rows) + 1L]] <- data.frame(
        kind, prior = specs$prior[p], n, index, truth = example$coefficients[index],
        observed = x, mean, lower = intervals[1L, ], upper = intervals[2L, ], draws
      )
    }
  }
  do.call(rbind, rows)
}

draw_coefficient_intervals <- function(x, d, colour, marker) {
  segments(x, d$lower, x, d$upper, col = colour, lwd = 1.35)
  points(x, d$mean, col = colour, pch = marker, cex = .85)
}

draw_grouped_coefficients <- function(d, indices, priors, colours, heading) {
  d <- d[d$index %in% indices, ]
  at <- seq_along(indices)
  # Positions within each group: the truth first, then the priors in the given order.
  offsets <- seq(-.3, .3, length.out = length(priors) + 1L)
  plot(range(at) + c(-.46, .46), range(d$lower, d$upper, d$truth), type = "n", xaxt = "n",
       xlab = "Coefficient index", ylab = "", main = heading)
  axis(1, at = at, labels = indices)
  abline(h = 0, col = "#DCE4E6")
  truth <- d[d$prior == priors[1L], ]
  for (p in seq_along(priors)) {
    rows <- d[d$prior == priors[p], ]
    x <- match(rows$index, indices) + offsets[p + 1L]
    draw_coefficient_intervals(x, rows, colours[p], 16)
  }
  points(match(truth$index, indices) + offsets[1L], truth$truth, pch = 5, cex = .95,
         col = "#242424")
}

# Posterior means (circles) and 95%-credible intervals of the wavelet coefficients
# under each prior, at the flat, dense and sparse ground truths, with a shared
# legend below the three panels.
study2_coefficient_figure <- function(summary, specs, path) {
  if (!is.null(path)) {  # path = NULL: draw on the current device (e.g. the Plots pane)
    pdf(path, width = 8.5, height = 3.55, pointsize = 10, useDingbats = FALSE)
    on.exit(dev.off())
  }
  priors <- specs$prior
  colours <- rep_len(study2_colours, length(priors))
  # Order of the priors in the panels and in the legend: as in Table Tab:Tuning
  # (when these labels are used); the colours stay attached to the priors.
  table_order <- c("H1-tuned", "L2-tuned", "Smoothness matching", "Unscaled undersmoothing")
  shown <- if (all(priors %in% table_order)) order(match(priors, table_order)) else seq_along(priors)
  priors <- priors[shown]
  colours <- colours[shown]
  labels <- pretty_prior_label(priors)
  n <- unique(summary$n)
  stopifnot(length(n) == 1L)
  summary[c("truth", "mean", "lower", "upper")] <-
    sqrt(n) * summary[c("truth", "mean", "lower", "upper")]

  layout(rbind(c(1, 2, 3), c(4, 4, 4)), heights = c(1, .22))
  # layout() shrinks the text in multi-panel figures: use the same size throughout.
  par(cex = 1, cex.axis = .9, cex.lab = 1, cex.main = 1, font.main = 1,
      oma = c(0, 1.7, 0, .17), mgp = c(2.1, .62, 0), las = 1, tcl = -.28)
  par(mar = c(3.3, 2.9, 1.6, .68))
  flat <- summary[summary$kind == "Flat zero truth", ]
  draw_grouped_coefficients(flat, c(4, 8, 16, 32, 64, 128), priors, colours, "Zero")

  block <- summary[summary$kind == "Coefficient block", ]
  block_indices <- sort(unique(block$index[block$truth != 0]))
  draw_grouped_coefficients(block, block_indices, priors, colours, "Dense")

  # Sparse: the non-zero coefficient and the three (zero) coefficients before it.
  spike <- summary[summary$kind == "Single-coefficient spike", ]
  spike_index <- unique(spike$index[spike$truth != 0])
  stopifnot(length(spike_index) == 1L)
  draw_grouped_coefficients(spike, max(1L, spike_index - 3L):spike_index, priors, colours,
                            "Sparse")
  mtext("Coefficient / noise SD", side = 2, outer = TRUE, line = .32, las = 0)

  # Legend in two centred lines: the truth first, then the priors.
  par(mar = rep(0, 4))
  plot.new()
  entries <- c("Truth", as.list(labels))
  entry_colours <- c("#242424", colours)
  is_truth <- c(TRUE, rep(FALSE, length(priors)))
  rows <- split(seq_along(entries), rep(1:2, c(ceiling(length(entries) / 2),
                                              floor(length(entries) / 2))))
  for (r in seq_along(rows)) {
    k <- rows[[r]]
    row_labels <- as.expression(entries[k])
    legend(.5, c(.78, .3)[r], legend = row_labels, xjust = .5, yjust = .5, col = entry_colours[k],
           pch = ifelse(is_truth[k], 5, 16), lty = ifelse(is_truth[k], NA, 1), lwd = 1.35,
           pt.cex = ifelse(is_truth[k], .95, .85), seg.len = 1.2, x.intersp = .7,
           text.width = strwidth(row_labels) + .02, horiz = TRUE, bty = "n")
  }
}

# Full-budget truths at the maximisers of the RMSE in the given loss: the sparse
# spike that maximises the RMSE of the prior spike_of and the dense block that
# maximises the RMSE of the prior block_of. Same constructions as full_budget_truths() in
# Study2/risks.R, with sum_l l^(beta - 1/2) |f_l| = radius.
full_budget_examples <- function(risks, n, spike_of, block_of, beta, loss = "H1",
                                 size = 1024L, seed = 43132L) {
  at_n <- risks[abs(risks$n / n - 1) < 1e-9 & risks$loss == loss, ]
  pick <- function(prior, truth) {
    row <- at_n[at_n$prior == prior & at_n$truth == truth, ]
    stopifnot(nrow(row) == 1L)
    row
  }
  spike <- pick(spike_of, "Sparse")
  block <- pick(block_of, "Dense")
  radius <- spike$radius
  weights <- seq_len(size)^(beta - .5)
  zero <- numeric(size)
  spike_truth <- zero
  spike_truth[spike$first_index] <- radius / weights[spike$first_index]
  index <- block$first_index:block$last_index
  block_truth <- zero
  block_truth[index] <- radius * weights[index] / sum(weights[index]^2)
  stopifnot(block$last_index == 2L * block$first_index, max(index) <= size,
            abs(sum(weights * spike_truth) / radius - 1) < 1e-12,
            abs(sum(weights * block_truth) / radius - 1) < 1e-12)
  set.seed(seed)
  noise <- rnorm(size)
  truths <- list("Flat zero truth" = zero, "Coefficient block" = block_truth,
                 "Single-coefficient spike" = spike_truth)
  lapply(truths, function(truth) {
    list(coefficients = truth, observations = simulate_white_noise(truth, n, noise))
  })
}

run_study2_figures <- function(coefficient_n = 10^(5:7), spike_of = "Smoothness matching",
                               block_of = "L2-tuned", rebase_at = 1e12,
                               results = "Study2/Results", output = "Figures") {
  risk_file <- file.path(results, "risks.csv")
  prior_file <- file.path(results, "priors.csv")
  if (!file.exists(risk_file) || !file.exists(prior_file)) {
    stop("No results of Study 2 in ", results, ": run Study2/risks.R first ",
         "(figures_only = FALSE in run_study2.R).", call. = FALSE)
  }
  risks <- read.csv(risk_file)
  priors <- read.csv(prior_file)
  beta <- priors$beta[1L]
  for (label in c(spike_of, block_of)) {
    if (!label %in% priors$prior) {
      stop("'", label, "' is not one of the priors of the saved results: ",
           paste(priors$prior, collapse = ", "), call. = FALSE)
    }
  }
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  grid <- sort(unique(risks$n))
  if (rebase_at < max(grid)) rebase_at <- snap_to_grid(rebase_at, grid, "rebase-at")
  losses <- unique(risks$loss)
  for (loss in losses) {
    path <- file.path(output, sprintf("study2_max_%s_error.pdf", tolower(loss)))
    draw_study2_maximum(risks[risks$loss == loss, ], priors, path, beta = beta,
                        s = c(L2 = 0, H1 = 1)[[loss]], rebase_at = rebase_at)
  }
  # Coefficient figures, for the maximisers of the H1-RMSE (or of the first loss).
  example_loss <- if ("H1" %in% losses) "H1" else losses[1L]
  coefficient_n <- snap_to_grid(coefficient_n, grid, "coefficient-n")
  summaries <- lapply(coefficient_n, function(n) {
    specs <- make_priors(priors$prior, priors$alpha, priors$kappa, n)
    examples <- full_budget_examples(risks, n, spike_of, block_of, beta, loss = example_loss)
    summary <- coefficient_summaries(examples, specs, n)
    stopifnot(all(is.finite(summary$lower)), all(is.finite(summary$upper)),
              all(summary$lower < summary$upper))
    name <- sprintf("study2_coefficients_n%s.pdf", gsub("+", "", format(n, scientific = TRUE),
                                                      fixed = TRUE))
    study2_coefficient_figure(summary, specs, file.path(output, name))
    summary
  })
  summary <- do.call(rbind, summaries)
  write.csv(summary, file.path(results, "coefficient_recovery.csv"), row.names = FALSE)
  message("Study 2 figures saved in ", output, ": ",
          paste(c(sprintf("study2_max_%s_error.pdf", tolower(losses)),
                  sprintf("study2_coefficients_n%s.pdf",
                          gsub("+", "", format(coefficient_n, scientific = TRUE), fixed = TRUE))),
                collapse = ", "))
  invisible(summary)
}

# Redraws the saved figures of Study 2 on the current device (in RStudio, the Plots
# pane), from the results saved by the last run of risks.R and figures.R.
show_study2_figures <- function(rebase_at = 1e12, results = "Study2/Results") {
  files <- file.path(results, c("risks.csv", "priors.csv", "coefficient_recovery.csv"))
  if (!all(file.exists(files))) {
    stop("No results of Study 2 in ", results, ": run run_study2.R first.", call. = FALSE)
  }
  risks <- read.csv(files[1L])
  priors <- read.csv(files[2L])
  coefficients <- read.csv(files[3L])
  beta <- priors$beta[1L]
  grid <- sort(unique(risks$n))
  if (rebase_at < max(grid)) rebase_at <- snap_to_grid(rebase_at, grid, "rebase-at")
  draw <- function(expr, label) {
    tryCatch(expr, error = function(e) {
      message("Could not draw ", label, " (", conditionMessage(e), "). ",
              "If the Plots pane is too small, enlarge it and run show_study2_figures().")
    })
  }
  for (loss in unique(risks$loss)) {
    draw(draw_study2_maximum(risks[risks$loss == loss, ], priors, NULL, beta = beta,
                             s = c(L2 = 0, H1 = 1)[[loss]], rebase_at = rebase_at),
         paste("the figure of the largest", loss, "RMSEs"))
  }
  for (n in sort(unique(coefficients$n))) {
    specs <- make_priors(priors$prior, priors$alpha, priors$kappa, n)
    draw(study2_coefficient_figure(coefficients[coefficients$n == n, ], specs, NULL),
         paste("the coefficient figure at n =", format(n)))
  }
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  # All settings are made in run_study2.R; the values below are the defaults.
  run_study2_figures(
    coefficient_n = study_setting("coefficient-n", 10^(5:7)),
    spike_of = study_setting_text("spike-of", "Smoothness matching"),
    block_of = study_setting_text("block-of", "L2-tuned"),
    rebase_at = study_setting("rebase-at", 1e12))
}
