# Diagnostic (not part of run_study1.R): decay of the wavelet coefficients of the
# Study 1 ground truths (trigonometric polynomials with vanishing third derivatives
# at the endpoints), in the single-index ordering used by the prior, compared with
# the sine-series truths of an earlier version.
# In RStudio: open this file and click "Source". The figure is shown in the Plots
# pane and saved to Study1/Results/coefficient_decay.pdf.

local({
  # Work from the main folder of the repository, i.e. the parent of this file's folder.
  this_folder <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
  candidates <- c(dirname(this_folder), this_folder)
  found <- file.exists(file.path(candidates, "Core", "posterior.R"))
  if (!any(found)) {
    stop("Please source this file, or set the working directory to the main folder of the repository.",
         call. = FALSE)
  }
  old <- setwd(candidates[which(found)[1L]])
  on.exit(setwd(old))
  source("Study1/reconstructions.R", local = TRUE)

  # Wavelet coefficients for l <= 2^11 = 2048, as in error_rates.R, normalised to
  # unit L2 norm (the amplitude does not affect the shape of the decay).
  bank <- order_interval_details(smooth_coarse_bank(interval_bank(Jmax = 11L)))
  coefficients_of <- function(frequency, modes) {
    raw <- interval_fourier_coefficients(bank, bank$Jmax, frequency, modes)
    raw / sqrt(sum(raw^2))
  }
  sine_case <- function(c) list(frequency = pi * seq_along(c), modes = -.5i * c)
  k <- seq_len(80L)
  earlier <- list(
    "Ground truth 1" = sine_case(k^(-2.25) * sin(10 * k) * exp(-.5 * (.085 * pi * k)^2)),
    "Ground truth 2" = sine_case(c(.65, .30, -.18)),
    "Ground truth 3" = sine_case(c(1, .08, .30)))
  versions <- list(current = illustration_truths(1, include_bimodal = TRUE),
                   earlier_sine = earlier)
  decay <- lapply(setNames(names(earlier), names(earlier)), function(kind) {
    lapply(versions, function(truths) coefficients_of(truths[[kind]]$frequency, truths[[kind]]$modes))
  })

  # Decay exponent r in |f_l| ~ l^(-r), fitted over 16 <= l <= 128 (the coarse
  # level), ignoring coefficients at round-off level; and the largest coefficient
  # beyond the coarse level.
  fit_decay <- function(f) {
    l <- 16:128
    keep <- abs(f[l]) > 1e-14
    if (sum(keep) < 5L) return(NA_real_)
    -unname(coef(lm(log(abs(f[l][keep])) ~ log(l[keep])))[2L])
  }
  summary <- do.call(rbind, lapply(names(decay), function(kind) {
    data.frame(kind, version = names(decay[[kind]]),
               decay_exponent_16_128 = sapply(decay[[kind]], fit_decay),
               largest_beyond_128 = sapply(decay[[kind]], function(f) max(abs(f[-(1:128)]))),
               row.names = NULL)
  }))
  print(summary, digits = 3, row.names = FALSE)

  draw <- function() {
    old_par <- par(mfrow = c(1, 3), mar = c(4, 4.4, 2, .6), las = 1, mgp = c(2.6, .6, 0))
    on.exit(par(old_par))
    l <- seq_len(2048L)
    for (kind in names(decay)) {
      plot(NA, xlim = c(1, 2048), ylim = c(1e-17, 1), log = "xy",
           xlab = "Index l", ylab = expression("|" * f["0,l"] * "|"), main = kind,
           font.main = 1, cex.main = 1)
      abline(v = 128, col = "grey70", lty = 2)
      lines(l, l^(-4) * 50, col = "grey40", lty = 3)
      points(l, pmax(abs(decay[[kind]]$earlier_sine), 1e-17), pch = 16, cex = .35, col = "grey60")
      points(l, pmax(abs(decay[[kind]]$current), 1e-17), pch = 16, cex = .35, col = "#007982")
      if (kind == names(decay)[1L]) {
        legend("bottomleft", c("current truths", "earlier sine series", "slope -4", "l = 128"),
               col = c("#007982", "grey60", "grey40", "grey70"),
               pch = c(16, 16, NA, NA), lty = c(NA, NA, 3, 2), bty = "n", cex = .85)
      }
    }
  }
  dir.create("Study1/Results", showWarnings = FALSE, recursive = TRUE)
  pdf("Study1/Results/coefficient_decay.pdf", width = 10, height = 3.6, pointsize = 10)
  draw()
  dev.off()
  draw()
  message("Saved Study1/Results/coefficient_decay.pdf.")
})
