# Study 1 (Section 4.1): L2- and H1-errors of the posterior as functions of n,
# averaged over the noise by Gauss-Hermite quadrature, for a grid of priors,
# with fitted and predicted slopes.
# Run from the main folder of the repository with Rscript --vanilla Study1/error_rates.R.
source("Study1/reconstructions.R")
source("Core/risks.R")

baseline_truths <- function(bank, include_bimodal) {
  lapply(illustration_truths(study1_amplitude, include_bimodal), function(truth) {
    raw <- interval_fourier_coefficients(bank, bank$Jmax, truth$frequency, truth$modes)
    scale <- truth$amplitude / sqrt(sum(raw^2))
    list(coefficients = scale * raw, modes = scale * truth$modes, frequency = truth$frequency)
  })
}

# Cutoff L for given n and prior: the smallest power of 2, at least `minimum`,
# beyond which the prior dominates the likelihood, sqrt(n) / gamma_L < 0.01, so
# that the posterior beyond L can be added via the Laplace-prior tail sums
# (capped at `maximum`). A computational device only: the true coefficients
# beyond the stored ones are numerically zero.
adaptive_cutoff <- function(precision, alpha, delta, minimum, maximum = 2^18) {
  L <- minimum
  while (sqrt(precision) * delta / L^(.5 + alpha) >= .01 && L < maximum) L <- 2 * L
  L
}

# noise_averaged_moments in blocks of coefficients, to limit memory for large L.
blockwise_moments <- function(f0, g, precision, rule, block = 16384L) {
  parts <- split(seq_along(f0), ceiling(seq_along(f0) / block))
  pieces <- lapply(parts, function(at) noise_averaged_moments(f0[at], g[at], precision, rule))
  part <- function(name) unlist(lapply(pieces, `[[`, name), use.names = FALSE)
  list(mean = part("mean"), sampling_variance = part("sampling_variance"),
       posterior_variance = part("posterior_variance"))
}

# L2- and H1-errors in the wavelet norms (2.1) of the article with p = 2, i.e. with
# weights 1 and l^2 on the squared wavelet coefficients. The truths are stored up
# to 2^(J+1) coefficients and set to zero beyond; for each n, the cutoff L is
# cutoff_factor times adaptive_cutoff(n, ..., min_cutoff). Stored coefficients
# beyond L enter the bias, and the posterior spread beyond L is added via the
# Laplace-prior tail sums. cutoff_factor = 2 gives the truncation check.
average_baseline_risks <- function(truths, n, alpha, kappa, order, min_cutoff = 1024L,
                                   cutoff_factor = 1L, prior_multiplier = 1) {
  rule <- normal_quadrature(order)
  s <- 0:1
  # Predicted exponents for these smooth truths, in L2 and H1.
  rate <- smooth_truth_exponent(alpha, kappa, s)

  rows <- list()
  not_dominated <- numeric(0)
  for (kind in names(truths)) {
    stored <- truths[[kind]]$coefficients
    for (precision in n) {
      delta <- prior_multiplier * precision^(-kappa)
      cutoff <- cutoff_factor * adaptive_cutoff(precision, alpha, delta, min_cutoff)
      f0 <- c(stored, numeric(max(0, cutoff - length(stored))))
      index <- seq_along(f0)
      keep <- seq_len(cutoff)
      beyond <- index[index > cutoff]
      g <- g_seq(cutoff, alpha, delta)
      # Only if the cap in adaptive_cutoff is reached: then warn (the truncation
      # check in run_baseline_rates measures the effect).
      if (sqrt(precision) / g[cutoff] >= .01) not_dominated <- c(not_dominated, precision)
      m <- blockwise_moments(f0[keep], g, precision, rule)
      values <- t(vapply(s, function(order_s) {
        w <- keep^(2 * order_s)
        # Zero-truth tail beyond the cutoff: E[posterior second moment] and
        # E[(posterior mean)^2], in their large-rate limits.
        tail_second <- 2 * delta^2 * power_tail(cutoff, 1 + 2 * alpha - 2 * order_s)
        tail_mean <- 4 * precision * delta^4 * power_tail(cutoff, 2 + 4 * alpha - 2 * order_s)
        c(bias_squared = sum(w * (m$mean - f0[keep])^2) + sum(beyond^(2 * order_s) * f0[beyond]^2),
          sampling_variance = sum(w * m$sampling_variance) + tail_mean,
          posterior_variance = sum(w * m$posterior_variance) + tail_second - tail_mean)
      }, numeric(3L)))
      rows[[length(rows) + 1L]] <- data.frame(
        kind, alpha, kappa, n = precision, cutoff, order = s, norm = c("L2", "H1"),
        values,
        posterior_rms = sqrt(rowSums(values)),
        rmse = sqrt(values[, "bias_squared"] + values[, "sampling_variance"]),
        theoretical_slope = -rate, row.names = NULL)
    }
  }
  if (length(not_dominated)) {
    warning("For alpha = ", alpha, " and kappa = ", kappa, ", the posterior is not yet ",
            "dominated by the prior at the largest allowed cutoff for n >= ",
            format(min(not_dominated)), "; the tail beyond the cutoff is only approximate there.",
            call. = FALSE)
  }
  do.call(rbind, rows)
}

# Monte Carlo version of the posterior risks: for each of `replications`
# independently simulated datasets, the posterior risk int ||f - f0||^2 dPi(f | X)
# in the L2- and H1-norms, computed in closed form coefficientwise (in blocks of
# coefficients, with the cutoff of adaptive_cutoff). Beyond the cutoff, where the
# truth is zero and the prior dominates, the expected tail is added as in
# average_baseline_risks. Returns the root of the average risk (mc_rms), its
# standard error (delta method), and the 5% and 95% quantiles of the per-dataset
# root risks.
monte_carlo_baseline_risks <- function(truths, n, alpha, kappa, replications,
                                       min_cutoff = 1024L, block = 4096L) {
  rows <- list()
  for (kind in names(truths)) {
    stored <- truths[[kind]]$coefficients
    for (precision in n) {
      message("Monte Carlo: ", kind, ", alpha = ", alpha, ", kappa = ", kappa,
              ", n = ", format(precision))
      delta <- precision^(-kappa)
      cutoff <- adaptive_cutoff(precision, alpha, delta, min_cutoff)
      f0 <- c(stored, numeric(max(0, cutoff - length(stored))))
      beyond <- seq_along(f0)[seq_along(f0) > cutoff]
      risk <- matrix(0, replications, 2L)
      for (start in seq.int(1L, cutoff, by = block)) {
        at <- start:min(cutoff, start + block - 1L)
        g <- at^(.5 + alpha) / delta
        x <- f0[at] + matrix(rnorm(length(at) * replications), length(at)) / sqrt(precision)
        m2 <- posterior_mean_m2(x, g, precision, centre = f0[at])$m2
        risk[, 1L] <- risk[, 1L] + colSums(m2)
        risk[, 2L] <- risk[, 2L] + colSums(at^2 * m2)
      }
      for (s in 0:1) {
        r <- risk[, s + 1L] + 2 * delta^2 * power_tail(cutoff, 1 + 2 * alpha - 2 * s) +
          sum(beyond^(2 * s) * f0[beyond]^2)
        rms <- sqrt(mean(r))
        rows[[length(rows) + 1L]] <- data.frame(
          kind, alpha, kappa, n = precision, norm = c("L2", "H1")[s + 1L],
          mc_rms = rms, mc_se = sd(r) / sqrt(replications) / (2 * rms),
          mc_lower = unname(quantile(sqrt(r), .05)), mc_upper = unname(quantile(sqrt(r), .95)))
      }
    }
  }
  do.call(rbind, rows)
}

baseline_slope_checks <- function(risks, fit_min) {
  cells <- split(risks, list(risks$kind, risks$norm, risks$alpha, risks$kappa), drop = TRUE)
  fitted <- do.call(rbind, lapply(cells, function(d) {
    d <- d[d$n >= fit_min, ]
    data.frame(kind = d$kind[1L], alpha = d$alpha[1L], kappa = d$kappa[1L], norm = d$norm[1L],
               fit_min_n = min(d$n), fit_max_n = max(d$n),
               fitted_slope = unname(coef(lm(log(rmse) ~ log(n), data = d))[2L]),
               posterior_fitted_slope = unname(coef(lm(log(posterior_rms) ~ log(n), data = d))[2L]),
               monte_carlo_fitted_slope = if (is.null(d$mc_rms) || sum(!is.na(d$mc_rms)) < 2L)
                 NA_real_ else unname(coef(lm(log(mc_rms) ~ log(n), data = d))[2L]),
               theoretical_slope = d$theoretical_slope[1L])
  }))
  fitted <- fitted[order(fitted$alpha, fitted$kappa, fitted$norm != "L2", fitted$kind), ]
  rownames(fitted) <- NULL
  fitted
}

run_baseline_rates <- function(output = "Study1/Results", include_bimodal = TRUE) {
  # Priors: all combinations of the regularities alpha and scaling exponents kappa
  # set in run_study1.R; the prior of the figures must be one of them.
  priors <- unique(expand.grid(alpha = study_setting("alpha-grid", c(1.5, 3)),
                               kappa = study_setting("kappa-grid", c(0, .1))))
  if (!any(abs(priors$alpha - study1_alpha) < 1e-9 & abs(priors$kappa - study1_kappa) < 1e-9)) {
    stop("The prior of the figures (alpha = ", study1_alpha, ", kappa = ", study1_kappa,
         ") is not in the grid of priors.", call. = FALSE)
  }
  if (any(priors$alpha <= 1) || any(priors$kappa >= .5)) {
    stop("All priors need alpha > 1 and kappa < 1/2.", call. = FALSE)
  }
  # Grid of n (10^from to 10^to, log-equispaced) and start of the slope fit.
  n <- log_grid(study_setting("n-from", 3), study_setting("n-to", 8),
                study_setting("n-step", .25))
  fit_from <- study_setting("fit-from", 1e6)
  if (sum(n >= fit_from) < 2L) {
    stop("The slope fit needs at least two values of n from fit-from = ",
         format(fit_from), " onwards.", call. = FALSE)
  }
  J <- 10L
  bank <- order_interval_details(smooth_coarse_bank(interval_bank(Jmax = J + 1L)))
  truths <- baseline_truths(bank, include_bimodal)
  all_priors <- function(f) do.call(rbind, lapply(seq_len(nrow(priors)), function(i) {
    f(priors$alpha[i], priors$kappa[i])
  }))
  risks <- all_priors(function(alpha, kappa) {
    average_baseline_risks(truths, n, alpha, kappa, order = 64L, min_cutoff = 2^J)
  })
  # Reported errors: Monte Carlo averages over simulated datasets (if
  # replications > 0), for all priors, at the values of n on a coarser grid (every
  # mc-n-step decades). The quadrature RMSEs above serve as internal checks.
  replications <- study_setting("replications", 0)
  if (replications > 0) {
    set.seed(study_setting("seed", 1))
    step <- study_setting("mc-n-step", 1)
    # Tolerance allows for the rounding of n to integers in log_grid.
    on_grid <- abs(log10(n) / step - round(log10(n) / step)) < 1e-3
    if (sum(on_grid & n >= fit_from) < 2L) {
      stop("The Monte Carlo slope fit needs at least two values of n on its grid ",
           "from fit-from onwards.", call. = FALSE)
    }
    mc <- all_priors(function(alpha, kappa) {
      monte_carlo_baseline_risks(truths, n[on_grid], alpha, kappa, replications,
                                 min_cutoff = 2^J)
    })
    risks <- merge(risks, mc, by = c("kind", "alpha", "kappa", "n", "norm"),
                   all.x = TRUE, sort = FALSE)
    risks <- risks[order(risks$alpha, risks$kappa, risks$kind, risks$n, risks$order), ]
    rownames(risks) <- NULL
  }
  fitted <- baseline_slope_checks(risks, fit_min = fit_from)

  # Truncation check: doubling the cutoff L (at least 2^J = 1024, see adaptive_cutoff).
  # Quadrature check: 96 instead of 64 Gauss-Hermite nodes.
  # Checks at the smallest, a middle and the largest value of n.
  check_n <- unique(n[c(1L, ceiling(length(n) / 2), length(n))])
  doubled <- all_priors(function(alpha, kappa) {
    average_baseline_risks(truths, check_n, alpha, kappa, order = 64L, min_cutoff = 2^J,
                           cutoff_factor = 2L)
  })
  refined <- all_priors(function(alpha, kappa) {
    average_baseline_risks(truths, check_n, alpha, kappa, order = 96L, min_cutoff = 2^J)
  })
  keys <- c("kind", "alpha", "kappa", "n", "norm")
  columns <- c(keys, "rmse", "posterior_rms")
  base <- risks[risks$n %in% check_n, columns]
  refinement <- merge(base, doubled[, columns], by = keys, suffixes = c("", "_doubled_L"))
  refinement <- merge(refinement, refined[, columns], by = keys, suffixes = c("", "_96_nodes"))
  refinement$relative_cutoff_change <- abs(refinement$rmse_doubled_L / refinement$rmse - 1)
  refinement$posterior_relative_cutoff_change <-
    abs(refinement$posterior_rms_doubled_L / refinement$posterior_rms - 1)
  refinement$relative_quadrature_change <- abs(refinement$rmse_96_nodes / refinement$rmse - 1)
  refinement$posterior_relative_quadrature_change <-
    abs(refinement$posterior_rms_96_nodes / refinement$posterior_rms - 1)
  changes <- grep("_change$", names(refinement), value = TRUE)

  stopifnot(all(is.finite(risks$rmse)), all(is.finite(risks$posterior_rms)),
            all(risks$rmse > 0), all(risks$posterior_rms >= risks$rmse),
            nrow(refinement) == nrow(base))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  write.csv(risks, file.path(output, "baseline_rates.csv"), row.names = FALSE)
  write.csv(fitted, file.path(output, "baseline_rate_slopes.csv"), row.names = FALSE)
  write.csv(refinement, file.path(output, "baseline_rate_refinement.csv"), row.names = FALSE)
  shown <- fitted[, c("alpha", "kappa", "norm", "kind")]
  if (replications > 0) shown$monte_carlo <- round(fitted$monte_carlo_fitted_slope, 3)
  shown$quadrature <- round(fitted$posterior_fitted_slope, 3)
  shown$predicted <- round(fitted$theoretical_slope, 3)
  print(shown, row.names = FALSE)
  message("Largest change when doubling L or using 96 quadrature nodes: ",
          format(max(refinement[changes]), digits = 3))
  # Flag (without stopping) the priors and values of n at which doubling L or
  # using 96 nodes changes an error by 0.1% or more: there, the errors are
  # inaccurate (the cutoff L is too small for the prior).
  failed <- refinement[apply(refinement[changes], 1L, max) >= 1e-3, ]
  if (nrow(failed)) {
    cells <- unique(failed[, c("alpha", "kappa", "n")])
    worst <- vapply(seq_len(nrow(cells)), function(i) {
      at <- failed$alpha == cells$alpha[i] & failed$kappa == cells$kappa[i] & failed$n == cells$n[i]
      max(failed[at, changes])
    }, numeric(1L))
    warning(paste0("Truncation/quadrature check: change of ", signif(100 * worst, 2),
                   "% for alpha = ", cells$alpha, ", kappa = ", cells$kappa, " at n = ",
                   format(cells$n), collapse = "; "),
            ". The errors of these priors are inaccurate at large n; see ",
            "baseline_rate_refinement.csv.", call. = FALSE)
  }
  invisible(risks)
}

if (sys.nframe() == 0L) run_baseline_rates()
