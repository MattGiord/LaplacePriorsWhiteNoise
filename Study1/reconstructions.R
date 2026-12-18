# Study 1 (Section 4.1): reconstructions of the three ground truths and their
# first derivatives, with pointwise credible bands, on one dataset per truth.
# Run from the main folder of the repository with Rscript --vanilla Study1/reconstructions.R.
source("Core/posterior.R")
source("Core/wavelets.R")
source("Core/plot_helpers.R")
source("Core/settings.R")

# Common L2 norm of the three ground truths. It fixes their signal-to-noise ratio
# at each n; used by both reconstructions.R and error_rates.R. The settings are
# made in run_study1.R; the values below are the defaults.
study1_amplitude <- study_setting("amplitude", 0.04)
stopifnot(length(study1_amplitude) == 1L, study1_amplitude > 0)
# Prior of the reconstruction and error-decay figures: regularity alpha and
# scaling delta_n = n^(-kappa).
study1_alpha <- study_setting("alpha", 1.5)
study1_kappa <- study_setting("kappa", 0.3)
if (!(study1_alpha > 1)) stop("Study 1 needs alpha > 1 (H1-errors and derivatives).", call. = FALSE)
# Noise precisions of the reconstruction figures.
study1_reconstruction_n <- study_setting("reconstruction-n", 10^(5:7))
stopifnot(all(study1_reconstruction_n > 0))

# Ground truths: trigonometric polynomials sum_{k <= 6} c_k sin(pi k t), with L2-norm
# 1 up to 0.05% (and rescaled to `amplitude` exactly in the computations), stored as
# the frequencies pi k and the modes -i c_k / 2. Their third derivatives vanish
# at both endpoints, i.e. c_1 + 27 c_3 + 125 c_5 = 0 and c_2 + 8 c_4 + 27 c_6 = 0;
# with this, their wavelet coefficients decay quickly also within the coarsest
# resolution level.
sine_polynomial <- function(c, amplitude) {
  k <- seq_along(c)
  stopifnot(abs(sum(c * k^3 * (k %% 2 == 1))) < 1e-10, abs(sum(c * k^3 * (k %% 2 == 0))) < 1e-10)
  list(frequency = pi * k, modes = -.5i * c, amplitude = amplitude)
}

illustration_truths <- function(amplitude = study1_amplitude, include_bimodal = FALSE) {
  # Ground truth 1: asymmetric hump. Ground truth 2: asymmetric dip.
  # Ground truth 3: bimodal.
  cases <- list(
    "Ground truth 1" = sine_polynomial(c(1.12, .84, .19, .03, -.05, -.04), amplitude),
    "Ground truth 2" = sine_polynomial(c(-1.22, .70, -.14, -.02, .04, -.02), amplitude)
  )
  if (include_bimodal) {
    cases[["Ground truth 3"]] <- sine_polynomial(c(1.20, .33, .65, .06, -.15, -.03), amplitude)
  }
  cases
}

fit_illustration <- function(f, truth, basis, B, precision, g, draws, noise) {
  x <- simulate_white_noise(f, precision, noise)
  fit <- posterior_projection(x, g, precision, B, nsamp = draws)
  npoints <- nrow(basis[[1L]])
  data.frame(order = rep(seq_along(basis) - 1L, each = npoints),
             truth = unlist(truth, use.names = FALSE), fit)
}

run_illustration <- function(output = "Study1/Results",
                             n = study1_reconstruction_n, alpha = study1_alpha,
                             kappa = study1_kappa, amplitude = study1_amplitude,
                             max_order = 1L, include_bimodal = TRUE) {
  stopifnot(length(max_order) == 1L, max_order %in% 1:2, alpha > max_order)
  orders <- 0:max_order
  J <- 10L
  Jgrid <- 14L
  bank <- smooth_coarse_bank(interval_bank(Jmax = J + 1L))
  bank <- order_interval_details(bank)
  regular <- seq.int(0L, 2^Jgrid, by = 32L)
  edge <- seq.int(0L, 32L, by = 2L)
  index <- sort(unique(c(edge, regular, 2^Jgrid - edge)))
  t <- index / 2^Jgrid
  basis <- interval_basis_values(bank, J, Jgrid, index, orders)
  dense_basis <- do.call(rbind, basis)
  coarse_basis <- interval_basis_values(bank, J - 1L, Jgrid, index, orders)
  fine_basis <- interval_basis_values(bank, J + 1L, Jgrid, index, orders)
  cases <- illustration_truths(amplitude, include_bimodal)
  curves <- refinement <- list()
  for (kind in names(cases)) {
    id <- match(kind, names(cases))
    scenario <- cases[[kind]]
    raw <- interval_fourier_coefficients(bank, J + 1L, scenario$frequency, scenario$modes)
    scale <- scenario$amplitude / sqrt(sum(raw^2))
    fine_truth <- raw * scale
    retained <- seq_len(2^J)
    f <- fine_truth[retained]
    harmonic <- exp(1i * outer(t, scenario$frequency))
    truth <- lapply(orders, function(s) {
      2 * Re(drop(harmonic %*% (scenario$modes * scale * (1i * scenario$frequency)^s)))
    })
    projection_error <- vapply(seq_along(orders), function(s) {
      max(abs(drop(basis[[s]] %*% f) - truth[[s]])) / max(abs(truth[[s]]))
    }, numeric(1L))
    stopifnot(max(projection_error) < 1e-6)
    set.seed(14081L + id)
    # One dataset per truth, shared across precisions (common random numbers).
    noise <- matrix(rnorm(length(raw)), nrow = length(raw))
    display_grid <- rep(t, length(orders))
    for (precision in n) {
      delta <- precision^(-kappa)
      rates <- g_seq(length(raw), alpha, delta)
      set.seed(21093L + id)
      fit <- fit_illustration(f, truth, basis, dense_basis, precision, rates[retained],
                              5000L, noise[retained, 1L])
      curves[[length(curves) + 1L]] <- data.frame(kind, n = precision, t = display_grid, fit)

      fine_moments <- posterior_mean_m2(
        simulate_white_noise(fine_truth, precision, noise[, 1L]), rates, precision)
      fine_mean <- lapply(fine_basis, function(B) drop(B %*% fine_moments$mean))
      fine_sd <- lapply(fine_basis, function(B) sqrt(drop(B^2 %*% fine_moments$variance)))
      coarse <- seq_len(2^(J - 1L))
      coarse_sd <- lapply(coarse_basis, function(B) sqrt(drop(B^2 %*% fine_moments$variance[coarse])))
      refinement[[length(refinement) + 1L]] <- do.call(rbind, lapply(seq_along(orders), function(s) {
        d <- fit[fit$order == s - 1L, ]
        sd <- sqrt(d$variance)
        data.frame(kind, n = precision, order = s - 1L, projection_error = projection_error[s],
                   max_mean_change_over_peak = max(abs(fine_mean[[s]] - d$mean)) / max(abs(d$truth)),
                   median_sd_change_doubling = median(fine_sd[[s]] / sd - 1),
                   max_sd_change_doubling = max(fine_sd[[s]] / sd - 1),
                   max_sd_change_from_halved = max(sd / coarse_sd[[s]] - 1))
      }))

      cat(kind, "at precision", format(precision, scientific = TRUE), "\n")
    }
  }
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  curves <- do.call(rbind, curves)
  curves$alpha <- alpha
  curves$kappa <- kappa
  write.csv(curves, file.path(output, "reconstruction_curves.csv"), row.names = FALSE)
  write.csv(do.call(rbind, refinement), file.path(output, "reconstruction_refinement.csv"), row.names = FALSE)
}

if (sys.nframe() == 0L) run_illustration()
