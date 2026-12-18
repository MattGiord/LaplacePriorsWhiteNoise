# Study 1 (Section 4.1): the paper figures, from the saved results.
# Run from the main folder of the repository with Rscript --vanilla Study1/figures.R, after
# Study1/reconstructions.R and Study1/error_rates.R.
source("Study1/error_rates.R")

study1_truth_ids <- c("Ground truth 1" = "ground_truth_1",
                      "Ground truth 2" = "ground_truth_2",
                      "Ground truth 3" = "ground_truth_3")

# Horizontal legend at the bottom of the whole figure, with text of the given
# size (that of the axis labels).
study1_bottom_legend <- function(text_cex, ..., equal_width = FALSE) {
  par(fig = c(0, 1, 0, 1), oma = rep(0, 4), mar = rep(0, 4), new = TRUE)
  par(cex = text_cex, lend = "butt")
  plot.new()
  args <- list(...)
  # Equal widths for all entries avoid overlaps between long labels and the
  # symbols of the next entry.
  if (equal_width) args$text.width <- max(strwidth(args$legend))
  do.call(legend, c(list("bottom", horiz = TRUE, bty = "n", xpd = NA, cex = 1), args))
}

study1_reconstruction <- function(curves, n, path, legend = TRUE) {
  # With path = NULL, draw on the current device (e.g. the RStudio Plots pane).
  # Without the legend, the bottom margin and the PDF are shorter by the same
  # amount, so that the panels have the same size as with the legend.
  bottom <- if (legend) 3.1 else 1.3
  if (is.null(path)) {
    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par))
  } else {
    pdf(path, width = 7.5, height = 3.55 - (3.1 - bottom) * 1.2 * 10 / 72, pointsize = 10,
        useDingbats = FALSE)
    on.exit(dev.off())
  }
  par(mfrow = c(2, length(n)), oma = c(bottom, .66, .66, .28),
      mgp = c(2.25, .6, 0), las = 1, tcl = -.28)

  colour <- "#007982"
  derivative_range <- c(.01, .99)
  y_labels <- expression(f(t), f * minute * (t))
  centres <- numeric(0)  # horizontal centres of the bottom panels, for the labels t
  for (s in 0:1) {
    d <- curves[curves$order == s, ]
    x_limits <- if (s == 0L) c(0, 1) else derivative_range
    d <- d[d$t >= x_limits[1L] & d$t <= x_limits[2L], ]
    y_limits <- range(d$lower, d$upper, d$truth)
    ticks <- if (s == 0L) seq(0, 1, .2) else seq(.2, .8, .2)
    for (precision in n) {
      z <- d[d$n == precision, ]
      z <- z[order(z$t), ]
      par(mar = if (s == 0L) c(.52, 4.3, 1.7, .55) else c(1.7, 4.3, .24, .55))
      plot(z$t, z$truth, type = "n", xlab = "", ylab = "", xlim = x_limits,
           ylim = y_limits, xaxs = "i", xaxt = "n", cex.axis = .85)
      axis(1, at = ticks, labels = s == 1L, cex.axis = .85)
      abline(h = 0, col = "#DFE6E7")
      polygon(c(z$t, rev(z$t)), c(z$lower, rev(z$upper)),
              col = adjustcolor(colour, .27), border = NA)
      lines(z$t, z$truth, col = "#222222", lwd = 1.45)
      lines(z$t, z$mean, col = colour, lwd = 1.5)
      if (s == 0L) mtext(precision_label(precision), side = 3, line = .4, cex = .95)
      if (s == 1L) centres <- c(centres, grconvertX(mean(par("usr")[1:2]), "user", "nic"))
      if (precision == n[1L]) {
        mtext(y_labels[s + 1L], side = 2, line = 3.02, las = 0)
      }
    }
  }
  # The label t under each column, in the outer margin (so the panels keep their size).
  mtext(expression(t), outer = TRUE, side = 1, line = .15, at = centres)
  # The axis labels f(t) and f'(t) are drawn by mtext() at size 1, which, unlike
  # most text, is not shrunk by the multi-panel layout.
  if (legend) study1_bottom_legend(
    1,
    legend = c("Ground truth", "Posterior mean", "Pointwise 95% credible bands"),
    # The band is shown as a thick translucent strip, like the shaded region.
    col = c("#222222", colour, adjustcolor(colour, .27)), lty = 1,
    lwd = c(1.45, 1.5, 9), seg.len = 2.5)
}

study1_reconstruction_figures <- function(curves, n, output,
                                          legend_last_only = study_setting("legend-last-only", 0) == 1) {
  stopifnot(setequal(names(study1_truth_ids), unique(curves$kind)))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  last <- names(study1_truth_ids)[length(study1_truth_ids)]
  for (kind in names(study1_truth_ids)) {
    path <- file.path(output, paste0("reconstruction_", study1_truth_ids[[kind]], ".pdf"))
    study1_reconstruction(curves[curves$kind == kind, ], n, path,
                          legend = !legend_last_only || kind == last)
  }
}

study1_error_decay <- function(risks, anchor, path) {
  # With path = NULL, draw on the current device (e.g. the RStudio Plots pane).
  if (is.null(path)) {
    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par))
  } else {
    pdf(path, width = 7.5, height = 3.15, pointsize = 10, useDingbats = FALSE)
    on.exit(dev.off())
  }
  par(mfrow = c(1, 2), mar = c(1.7, 4.85, .55, .65), oma = c(3.1, .64, .5, .28),
      mgp = c(2.25, .6, 0), las = 1, tcl = -.28)
  decade <- seq.int(ceiling(log10(min(risks$n))), floor(log10(max(risks$n))))
  for (norm in c("L2", "H1")) {
    d <- risks[risks$norm == norm, ]
    d <- d[order(d$n), ]
    slope <- unique(d$theoretical_slope)
    # Monte Carlo RMSEs, with the 5%-95% range of the per-dataset errors, at the
    # values of n where computed; otherwise the quadrature RMSEs.
    band <- if (is.null(d$mc_lower)) d[0, ] else d[!is.na(d$mc_lower), ]
    monte_carlo <- nrow(band) > 1L
    if (monte_carlo) d <- band
    value <- if (monte_carlo) d$mc_rms else d$posterior_rms
    at_anchor <- value[d$n == anchor]
    stopifnot(length(slope) == 1L, length(at_anchor) == 1L)
    reference <- at_anchor * (d$n / anchor)^slope
    span <- c(value, if (monte_carlo) c(band$mc_lower, band$mc_upper))
    norm_label <- if (norm == "L2") expression("Posterior" ~ L^2 * "-RMSE") else
      expression("Posterior" ~ H^1 * "-RMSE")
    plot(d$n, value, type = "n", log = "xy", xaxt = "n",
         xlab = "", ylab = "", ylim = range(span, reference), cex.axis = .86)
    abline(v = 10^decade, col = "#E8EDEE")
    axis(1, at = 10^decade, cex.axis = .92,
         labels = as.expression(lapply(decade, function(k) bquote(10^.(k)))))
    mtext(norm_label, side = 2, line = 3.48, las = 0, cex = .94)
    if (monte_carlo) {
      # 5%-95% range of the per-dataset errors.
      polygon(c(band$n, rev(band$n)), c(band$mc_lower, rev(band$mc_upper)),
              col = adjustcolor("#007982", .22), border = NA)
    }
    lines(d$n, reference, col = "#A55530", lwd = 1.75, lty = 3)
    points(d$n, value, pch = 16, col = "#007982", cex = .8)
  }
  monte_carlo <- !is.null(risks$mc_lower) && sum(!is.na(risks$mc_lower)) > 1L
  mtext(expression(n), outer = TRUE, side = 1, line = .15)
  # The axis labels are drawn by mtext() at size .94.
  if (monte_carlo) {
    study1_bottom_legend(
      .94,
      legend = c("RMSE", "5%-95% range over datasets", "Predicted rate"),
      col = c("#007982", adjustcolor("#007982", .22), "#A55530"),
      pch = c(16, NA, NA), lty = c(NA, 1, 3), lwd = c(NA, 9, 1.75), pt.cex = .8,
      seg.len = 2.5, equal_width = TRUE)
  } else {
    study1_bottom_legend(
      .94,
      legend = c("RMSE", "Predicted rate"), col = c("#007982", "#A55530"),
      pch = c(16, NA), lty = c(NA, 3), lwd = c(NA, 1.75), pt.cex = .8)
  }
}

study1_error_decay_figures <- function(risks, anchor, output) {
  stopifnot(setequal(names(study1_truth_ids), unique(risks$kind)))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  for (kind in names(study1_truth_ids)) {
    path <- file.path(output, paste0("error_decay_", study1_truth_ids[[kind]], ".pdf"))
    study1_error_decay(risks[risks$kind == kind, ], anchor, path)
  }
}

# Fitted against predicted rate exponents, for all the priors of the grid and
# the three ground truths, in L2 (left) and H1 (right).
study1_slope_figure <- function(fitted, path) {
  if (is.null(path)) {
    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par))
  } else {
    pdf(path, width = 7.5, height = 3.6, pointsize = 10, useDingbats = FALSE)
    on.exit(dev.off())
  }
  par(mfrow = c(1, 2), mar = c(3.4, 4.6, 1.6, .65), oma = c(3.1, .4, .3, .28),
      mgp = c(2.25, .6, 0), las = 1, tcl = -.28)
  alphas <- sort(unique(fitted$alpha))
  colours <- rep_len(c("#007982", "#AB4C29", "#376CB2", "#75659A", "#B07D2B"), length(alphas))
  markers <- setNames(c(16, 15, 17), names(study1_truth_ids))
  predicted <- -fitted$theoretical_slope
  # Monte Carlo exponents where available, otherwise the quadrature ones.
  mc <- if (is.null(fitted$monte_carlo_fitted_slope)) NA_real_ else fitted$monte_carlo_fitted_slope
  observed <- -ifelse(is.na(mc), fitted$posterior_fitted_slope, mc)
  for (norm in c("L2", "H1")) {
    at <- fitted$norm == norm
    limits <- range(predicted[at], observed[at])
    limits <- limits + c(-1, 1) * .05 * diff(limits)
    plot(predicted[at], observed[at], type = "n", xlim = limits, ylim = limits,
         xlab = "Predicted exponent", ylab = "Fitted exponent", cex.axis = .86,
         main = if (norm == "L2") expression("Posterior" ~ L^2 * "-RMSE") else
           expression("Posterior" ~ H^1 * "-RMSE"), cex.main = .95, font.main = 1)
    abline(0, 1, col = "#8A9599", lty = 3, lwd = 1.5)
    points(predicted[at], observed[at], pch = markers[fitted$kind[at]],
           col = colours[match(fitted$alpha[at], alphas)], cex = .95)
  }
  study1_bottom_legend(
    .94,
    legend = as.expression(c(lapply(alphas, function(a) bquote(alpha == .(a))),
                             as.list(names(study1_truth_ids)))),
    col = c(colours, rep("#555555", 3L)), pch = c(rep(15, length(alphas)), markers),
    pt.cex = .95, x.intersp = .6, text.width = NULL)
}

# Values of n at which the predicted-rate lines can be anchored: those with
# Monte Carlo results if available, otherwise the whole grid.
study1_anchor_grid <- function(risks) {
  at <- if (is.null(risks$mc_rms)) rep(TRUE, nrow(risks)) else !is.na(risks$mc_rms)
  sort(unique(risks$n[at]))
}

# The saved reconstructions must be those of the requested prior.
study1_check_curves <- function(curves, alpha, kappa) {
  if (!is.null(curves$alpha) &&
      (abs(curves$alpha[1L] - alpha) > 1e-9 || abs(curves$kappa[1L] - kappa) > 1e-9)) {
    stop("The saved reconstructions are for alpha = ", curves$alpha[1L], ", kappa = ",
         curves$kappa[1L], ", not for alpha = ", alpha, ", kappa = ", kappa,
         "; run the full study (figures_only <- FALSE) for this prior.", call. = FALSE)
  }
}

run_study1_figures <- function(results = "Study1/Results",
                               figures = "Figures") {
  curves <- read.csv(file.path(results, "reconstruction_curves.csv"))
  study1_check_curves(curves, study1_alpha, study1_kappa)
  all_risks <- read.csv(file.path(results, "baseline_rates.csv"))
  fitted <- read.csv(file.path(results, "baseline_rate_slopes.csv"))
  # Error-decay figures for the prior of the reconstruction figures.
  risks <- all_risks[abs(all_risks$alpha - study1_alpha) < 1e-9 &
                       abs(all_risks$kappa - study1_kappa) < 1e-9, ]
  if (!nrow(risks)) stop("No error curves for alpha = ", study1_alpha, ", kappa = ",
                         study1_kappa, "; rerun Study1/error_rates.R.", call. = FALSE)
  kinds <- unique(curves$kind)
  n <- sort(unique(curves$n))
  # Point of the grid at which the predicted-rate lines are anchored.
  anchor <- snap_to_grid(study_setting("anchor", 1e7), study1_anchor_grid(risks), "anchor")
  stopifnot(length(kinds) == 3L, setequal(kinds, unique(risks$kind)),
            setequal(unique(curves$order), 0:1),
            all(curves$lower <= curves$upper), all(risks$posterior_rms > 0),
            all(table(curves$kind, curves$n, curves$order) > 0),
            all(table(risks$kind, risks$n, risks$norm) == 1L))
  study1_reconstruction_figures(curves, n, figures)
  study1_error_decay_figures(risks, anchor = anchor, output = figures)
  study1_slope_figure(fitted, file.path(figures, "slopes_fitted_vs_predicted.pdf"))
}

# Draws the Study 1 figures on the current device, e.g. the RStudio Plots pane,
# from the saved results; called by run_study1.R after the computations.
show_study1_figures <- function(results = "Study1/Results", anchor = 1e7,
                                alpha = study1_alpha, kappa = study1_kappa) {
  curves <- read.csv(file.path(results, "reconstruction_curves.csv"))
  study1_check_curves(curves, alpha, kappa)
  all_risks <- read.csv(file.path(results, "baseline_rates.csv"))
  fitted <- read.csv(file.path(results, "baseline_rate_slopes.csv"))
  risks <- all_risks[abs(all_risks$alpha - alpha) < 1e-9 & abs(all_risks$kappa - kappa) < 1e-9, ]
  n <- sort(unique(curves$n))
  anchor <- snap_to_grid(anchor, study1_anchor_grid(risks), "anchor")
  draw <- function(expr, label) {
    tryCatch(expr, error = function(e) {
      message("Could not draw ", label, " (", conditionMessage(e), "). ",
              "If the Plots pane is too small, enlarge it and run show_study1_figures().")
    })
  }
  for (kind in names(study1_truth_ids)) {
    draw(study1_reconstruction(curves[curves$kind == kind, ], n, NULL),
         paste("the reconstruction figure for", kind))
  }
  for (kind in names(study1_truth_ids)) {
    draw(study1_error_decay(risks[risks$kind == kind, ], anchor = anchor, NULL),
         paste("the error-decay figure for", kind))
  }
  draw(study1_slope_figure(fitted, NULL), "the figure of fitted and predicted exponents")
  invisible(NULL)
}

if (sys.nframe() == 0L) run_study1_figures()
