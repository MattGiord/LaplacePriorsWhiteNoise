# Study 2 (Section 4.2): largest L2- and H1-RMSEs of several priors over the flat,
# dense and sparse ground truths, approximated by Monte Carlo averages over
# replicated datasets (reported) and computed by Gauss-Hermite quadrature (check),
# and the fitted exponents of their polynomial decay. Run from the main folder of the repository with
# Study2/run_study2.R, where the priors, the losses and the grid of n are set.
source("Core/posterior.R")
source("Core/risks.R")
source("Core/settings.R")

# Sobolev orders s of the available losses.
loss_order <- c(L2 = 0, H1 = 1)

# Full-budget truths: the flat (zero) truth, the blocks [j, 2j], j = 1, ..., max_block,
# and the single spikes at l = 1, ..., max_spike, each with
# sum_l l^(beta - 1/2) |f_{0,l}| = radius.
full_budget_truths <- function(radius, max_spike, max_block, beta = 4.5) {
  exponent <- beta - .5
  spike <- lapply(seq_len(max_spike), function(j) {
    list(index = j, height = radius / j^exponent, besov_norm = radius)
  })
  block <- lapply(seq_len(max_block), function(j) {
    index <- j:(2L * j)
    shape <- index^exponent
    list(index = index, height = radius * shape / sum(shape^2), besov_norm = radius)
  })
  c(list(Flat = list(index = integer(), height = numeric(), besov_norm = 0)),
    setNames(block, rep("Dense", length(block))), setNames(spike, rep("Sparse", length(spike))))
}

study2_noise_moments <- function(f0, g, n, rule) {
  index <- seq_along(f0)
  chunks <- split(index, (index - 1L) %/% 8192L)
  do.call(rbind, lapply(chunks, function(at) {
    as.data.frame(noise_averaged_moments(f0[at], g[at], n, rule))
  }))
}

# RMSEs (wavelet norms, weights l^(2s)) of each prior at every truth, for each loss,
# at one precision n. posterior_rms is the RMSE of the paper, i.e. the root of
# E int ||f - f0||^2 dPi(f|X); mean_rmse is the root of E ||posterior mean - f0||^2.
study2_risks <- function(n, radius, cutoff, rule, truths, priors, losses) {
  specs <- make_priors(priors$prior, priors$alpha, priors$kappa, n)
  supports <- lapply(truths, "[[", "index")
  at <- unlist(supports, use.names = FALSE)
  height <- unlist(lapply(truths, "[[", "height"), use.names = FALSE)
  group <- rep.int(seq_along(truths), lengths(supports))
  active <- lengths(supports) > 0L
  bounds <- t(vapply(supports, function(index) {
    if (length(index)) range(index) else c(0, 0)
  }, numeric(2L)))

  rows <- lapply(seq_len(nrow(specs)), function(p) {
    alpha <- specs$alpha[p]
    delta <- specs$delta[p]
    g <- g_seq(cutoff, alpha, delta)
    stopifnot(sqrt(n) / g[cutoff] < .01)
    m0 <- study2_noise_moments(numeric(cutoff), g, n, rule)
    m <- study2_noise_moments(height, g[at], n, rule)
    do.call(rbind, lapply(losses, function(loss) {
      s <- loss_order[[loss]]
      weights <- seq_len(cutoff)^(2 * s)
      # Zero-truth contributions, including the tail beyond the cutoff.
      posterior_zero <- sum(weights * m0$posterior_risk) +
        2 * delta^2 * power_tail(cutoff, 1 + 2 * alpha - 2 * s)
      mean_zero <- sum(weights * m0$sampling_variance) +
        4 * n * delta^4 * power_tail(cutoff, 2 + 4 * alpha - 2 * s)
      increments <- weights[at] *
        cbind(m$posterior_risk - m0$posterior_risk[at],
              m$sampling_variance + (m$mean - height)^2 - m0$sampling_variance[at])
      total <- matrix(c(posterior_zero, mean_zero), length(truths), 2L, byrow = TRUE)
      total[active, ] <- total[active, , drop = FALSE] +
        rowsum(increments, group, reorder = FALSE)
      data.frame(n, radius, prior = specs$prior[p], loss, truth = names(truths),
                 first_index = bounds[, 1L], last_index = bounds[, 2L],
                 besov_norm = vapply(truths, "[[", numeric(1L), "besov_norm"),
                 posterior_rms = sqrt(total[, 1L]), mean_rmse = sqrt(total[, 2L]),
                 row.names = NULL)
    }))
  })
  do.call(rbind, rows)
}

# Monte Carlo RMSEs at one precision n: for each of the replicated datasets, one
# noise vector W is shared by all truths and priors (X_l = f_{0,l} + W_l / sqrt(n)),
# the posterior risk int ||f - f0||^2 dPi(f|X) is computed in closed form for every
# truth, and the risks are averaged over the datasets. Returns, for each prior, loss
# and family (flat, dense, sparse), the truth with the largest average: its RMSE
# mc_rms, standard error mc_se and the 5% and 95% quantiles of the per-dataset roots.
study2_mc_risks <- function(n, cutoff, truths, priors, losses, replications, seed) {
  specs <- make_priors(priors$prior, priors$alpha, priors$kappa, n)
  supports <- lapply(truths, "[[", "index")
  at <- unlist(supports, use.names = FALSE)
  height <- unlist(lapply(truths, "[[", "height"), use.names = FALSE)
  group <- rep.int(seq_along(truths), lengths(supports))
  active <- lengths(supports) > 0L
  family <- names(truths)
  stopifnot(max(at) <= cutoff)
  set.seed(seed)
  noise <- matrix(rnorm(cutoff * replications), cutoff, replications)
  rows <- list()
  for (p in seq_len(nrow(specs))) {
    alpha <- specs$alpha[p]
    delta <- specs$delta[p]
    g <- g_seq(cutoff, alpha, delta)
    stopifnot(sqrt(n) / g[cutoff] < .01)
    risk <- lapply(setNames(losses, losses), function(loss) {
      matrix(0, replications, length(truths))
    })
    for (r in seq_len(replications)) {
      m0 <- posterior_mean_m2(noise[, r] / sqrt(n), g, n)$m2
      m <- posterior_mean_m2(height + noise[at, r] / sqrt(n), g[at], n, centre = height)$m2
      for (loss in losses) {
        s <- loss_order[[loss]]
        weights <- seq_len(cutoff)^(2 * s)
        zero <- sum(weights * m0) + 2 * delta^2 * power_tail(cutoff, 1 + 2 * alpha - 2 * s)
        total <- rep(zero, length(truths))
        total[active] <- total[active] +
          drop(rowsum(weights[at] * (m - m0[at]), group, reorder = FALSE))
        risk[[loss]][r, ] <- total
      }
    }
    for (loss in losses) {
      average <- colMeans(risk[[loss]])
      for (kind in unique(family)) {
        j <- which(family == kind)[which.max(average[family == kind])]
        rms <- sqrt(average[j])
        index <- supports[[j]]
        rows[[length(rows) + 1L]] <- data.frame(
          n, prior = specs$prior[p], loss, truth = kind,
          mc_first_index = if (length(index)) min(index) else 0,
          mc_last_index = if (length(index)) max(index) else 0,
          mc_rms = rms, mc_se = sd(risk[[loss]][, j]) / sqrt(replications) / (2 * rms),
          mc_lower = unname(quantile(sqrt(risk[[loss]][, j]), .05)),
          mc_upper = unname(quantile(sqrt(risk[[loss]][, j]), .95)))
      }
    }
  }
  do.call(rbind, rows)
}

# Largest RMSE within each family (flat, dense, sparse), for each n, prior and loss.
study2_family_maximum <- function(risks) {
  by_family <- split(risks, list(risks$n, risks$prior, risks$loss, risks$truth), drop = TRUE)
  out <- do.call(rbind, lapply(by_family, function(d) d[which.max(d$posterior_rms), ]))
  out <- out[order(out$loss, out$prior, out$n, out$truth), ]
  rownames(out) <- NULL
  out
}

# The three terms of (3.3) of the article for d = p = 1.
lambda_terms <- function(beta, alpha, kappa, s) {
  c(variance = (alpha - s + kappa * (1 + 2 * s)) / (1 + 2 * alpha),
    dense = (1 - kappa) * (beta - s) / (beta + alpha + 1),
    sparse = (1 - kappa) * (beta - s - .5) / (beta + alpha))
}

# Fitted exponents of the polynomial decay of the largest RMSE over all truths
# ("All") and within each family, by least squares on the log scale for n >= fit_from,
# with the exponents predicted by (3.3) of the article: the flat truth only sees the variance
# term, each bias configuration the smaller of the variance term and its own term.
study2_exponents <- function(risks, priors, beta, fit_from, column = "posterior_rms") {
  fitted_rows <- risks[risks$n >= fit_from * (1 - 1e-9) & !is.na(risks[[column]]), ]
  fitted_rows$posterior_rms <- fitted_rows[[column]]
  if (length(unique(fitted_rows$n)) < 2L) {
    stop("At least two values of n >= fit-from are needed for the fits.", call. = FALSE)
  }
  slope <- function(d) -unname(coef(lm(log(d$posterior_rms) ~ log(d$n)))[2L])
  out <- list()
  for (loss in unique(fitted_rows$loss)) for (p in seq_len(nrow(priors))) {
    s <- loss_order[[loss]]
    d <- fitted_rows[fitted_rows$loss == loss & fitted_rows$prior == priors$prior[p], ]
    terms <- lambda_terms(beta, priors$alpha[p], priors$kappa[p], s)
    stopifnot(abs(min(terms) -
                    contraction_exponent(beta, priors$alpha[p], priors$kappa[p], s)) < 1e-12)
    largest <- aggregate(posterior_rms ~ n, d, max)
    families <- list(All = largest, Flat = d[d$truth == "Flat", ],
                     Dense = d[d$truth == "Dense", ], Sparse = d[d$truth == "Sparse", ])
    predicted <- c(All = min(terms), Flat = terms[["variance"]],
                   Dense = min(terms[c("variance", "dense")]),
                   Sparse = min(terms[c("variance", "sparse")]))
    out[[length(out) + 1L]] <- data.frame(
      prior = priors$prior[p], alpha = priors$alpha[p], kappa = priors$kappa[p], loss,
      truths = names(families), fitted = vapply(families, slope, numeric(1L)),
      predicted = unname(predicted[names(families)]), row.names = NULL)
  }
  do.call(rbind, out)
}

show_study2_exponents <- function(exponents, fit_from, max_n) {
  monte_carlo <- "monte_carlo" %in% names(exponents) && !all(is.na(exponents$monte_carlo))
  reported <- if (monte_carlo) exponents$monte_carlo else exponents$quadrature
  shown <- exponents
  for (column in intersect(c("monte_carlo", "quadrature", "predicted"), names(shown))) {
    shown[[column]] <- sprintf("%.4f", shown[[column]])
  }
  shown$difference <- sprintf("%+.4f", reported - exponents$predicted)
  message("\nFitted and predicted exponents of the largest RMSEs, fits for n from ",
          format(fit_from), " to ", format(max_n),
          " (truths: All = over all truths, else within each family; difference = ",
          if (monte_carlo) "monte_carlo" else "quadrature", " - predicted):")
  columns <- c("prior", "alpha", "kappa", "truths",
               if (monte_carlo) "monte_carlo", "quadrature", "predicted", "difference")
  for (loss in unique(shown$loss)) {
    message("\n", loss, ":")
    message(paste(capture.output(print(shown[shown$loss == loss, columns], row.names = FALSE)),
                  collapse = "\n"))
  }
}

run_study2_risks <- function(priors, beta = 4.5, radius = 100, losses = c("L2", "H1"),
                             n = log_grid(3, 15, .25), fit_from = 1e12,
                             replications = 100L, mc_n_step = .5,
                             results = "Study2/Results") {
  if (!all(losses %in% names(loss_order))) {
    stop("The losses must be among: ", paste(names(loss_order), collapse = ", "), call. = FALSE)
  }
  if (any(priors$alpha <= max(loss_order[losses]))) {
    stop("All priors need alpha > s for every loss H^s (alpha > 1 for H1).", call. = FALSE)
  }
  fit_from <- snap_to_grid(fit_from, n, "fit-from")
  # Cutoffs beyond which every prior dominates the likelihood (g_l > 100 sqrt(n)).
  tail_start <- vapply(n, function(m) {
    max((m^(.5 - priors$kappa) / .009)^(1 / (priors$alpha + .5)))
  }, numeric(1L))
  cutoffs <- pmax(4096, 2^ceiling(log2(tail_start)))
  # Locations scanned: beyond the most distant spike and block whose coefficients
  # are of the order of a prior's threshold, cf. the discussion of (3.3) of the article.
  last_spike <- max((radius * max(n)^(1 - priors$kappa) / 2)^(1 / (priors$alpha + beta)))
  last_block <- max((radius * max(n)^(1 - priors$kappa))^(1 / (priors$alpha + beta + 1)))
  max_spike <- 2^ceiling(log2(max(64, last_spike)))
  max_block <- 2^ceiling(log2(max(64, last_block)))
  message("Scanning ", max_spike, " spikes and ", max_block, " blocks at ", length(n),
          " values of n, for ", nrow(priors), " priors and the losses ",
          paste(losses, collapse = ", "), ".")
  rule <- normal_quadrature()
  truths <- full_budget_truths(radius, max_spike, max_block, beta)
  started <- Sys.time()
  risks <- do.call(rbind, lapply(seq_along(n), function(i) {
    out <- study2_risks(n[i], radius, cutoffs[i], rule, truths, priors, losses)
    message(sprintf("  n = %s done (%d of %d, %.1f min elapsed)", format(n[i]), i, length(n),
                    as.numeric(difftime(Sys.time(), started, units = "mins"))))
    study2_family_maximum(out)
  }))
  stopifnot(all(risks$posterior_rms >= risks$mean_rmse), all(risks$mean_rmse > 0),
            all(risks$besov_norm <= risks$radius))

  # Accuracy check at the extreme values of n: doubled cutoff, 1.5 times as many
  # spikes and blocks, and 96 instead of 64 Gauss-Hermite nodes.
  message("Accuracy check at n = ", paste(format(range(n)), collapse = " and "), " ...")
  edge_n <- range(n)
  edge <- risks[risks$n %in% edge_n, ]
  refined_truths <- full_budget_truths(radius, 1.5 * max_spike, 1.5 * max_block, beta)
  refined <- do.call(rbind, Map(function(precision, cutoff) {
    study2_family_maximum(study2_risks(precision, radius, 2L * cutoff, normal_quadrature(96L),
                                       refined_truths, priors, losses))
  }, edge_n, cutoffs[match(edge_n, n)]))
  key <- function(d) paste(d$n, d$prior, d$loss, d$truth)
  change <- abs(edge$posterior_rms / refined$posterior_rms[match(key(edge), key(refined))] - 1)
  message(sprintf("Largest relative change: %.2e", max(change)))
  if (max(change) >= .001) {
    bad <- edge[change >= .001, ]
    warning("The accuracy check changed the RMSE by more than 0.1% for: ",
            paste(unique(paste0(bad$prior, " (", bad$loss, ", ", bad$truth, ", n = ",
                                format(bad$n), ")")), collapse = "; "),
            call. = FALSE, immediate. = TRUE)
  }
  at_edge <- with(risks, (truth == "Sparse" & first_index >= max_spike) |
                    (truth == "Dense" & first_index >= max_block))
  if (any(at_edge)) {
    warning("The largest RMSE is attained at the end of the scanned range for: ",
            paste(unique(paste0(risks$prior[at_edge], " (", risks$loss[at_edge], ", ",
                                risks$truth[at_edge], ")")), collapse = "; "),
            call. = FALSE, immediate. = TRUE)
  }

  risks$max_posterior_rms <- with(risks,
    posterior_rms == ave(posterior_rms, n, prior, loss, FUN = max))
  # Every non-flat truth's risk is the flat risk plus an increment, so a non-flat
  # truth always attains the maximum. Attribute the maximum to the flat truth
  # (posterior spread) when the increment is under 1% of the squared risk.
  flat <- risks[risks$truth == "Flat", ]
  flat_rms <- flat$posterior_rms[match(paste(risks$n, risks$prior, risks$loss),
                                       paste(flat$n, flat$prior, flat$loss))]
  stopifnot(!anyNA(flat_rms))
  risks$maximising_truth <- ifelse(1 - (flat_rms / risks$posterior_rms)^2 < .01,
                                   "Flat", risks$truth)
  exponents <- study2_exponents(risks, priors, beta, fit_from)
  names(exponents)[names(exponents) == "fitted"] <- "quadrature"

  # Monte Carlo RMSEs (the reported ones), every mc_n_step decades of n.
  if (replications > 0L) {
    on_grid <- abs(log10(n) / mc_n_step - round(log10(n) / mc_n_step)) < 1e-3
    mc_n <- n[on_grid]
    message("\nMonte Carlo with ", replications, " datasets at ", length(mc_n), " values of n ...")
    started <- Sys.time()
    mc <- do.call(rbind, lapply(seq_along(mc_n), function(i) {
      out <- study2_mc_risks(mc_n[i], cutoffs[match(mc_n[i], n)], truths, priors, losses,
                             replications, seed = 20261210L + i)
      message(sprintf("  n = %s done (%d of %d, %.1f min elapsed)", format(mc_n[i]), i,
                      length(mc_n), as.numeric(difftime(Sys.time(), started, units = "mins"))))
      out
    }))
    risks <- merge(risks, mc, by = c("n", "prior", "loss", "truth"), all.x = TRUE, sort = FALSE)
    risks <- risks[order(risks$loss, risks$prior, risks$n, risks$truth), ]
    rownames(risks) <- NULL
    # Check of the Monte Carlo against the quadrature (largest RMSE in each family).
    checked <- risks[!is.na(risks$mc_rms), ]
    z <- (checked$mc_rms - checked$posterior_rms) / checked$mc_se
    relative <- abs(checked$mc_rms / checked$posterior_rms - 1)
    message(sprintf(paste0("Monte Carlo against quadrature: %d cases, largest |z| %.2f, ",
                           "%.1f%% beyond 2, largest relative difference %.2f%%"),
                    length(z), max(abs(z)), 100 * mean(abs(z) > 2), 100 * max(relative)))
    if (max(relative) > .05) {
      warning("The Monte Carlo and quadrature RMSEs differ by more than 5% in some cases.",
              call. = FALSE, immediate. = TRUE)
    }
    mc_exponents <- study2_exponents(risks, priors, beta, fit_from, column = "mc_rms")
    key <- function(d) paste(d$prior, d$loss, d$truths)
    exponents$monte_carlo <- mc_exponents$fitted[match(key(exponents), key(mc_exponents))]
  }
  show_study2_exponents(exponents, fit_from, max(n))

  dir.create(results, recursive = TRUE, showWarnings = FALSE)
  write.csv(risks, file.path(results, "risks.csv"), row.names = FALSE)
  write.csv(exponents, file.path(results, "exponents.csv"), row.names = FALSE)
  # The priors, beta and the radius are saved for figures.R.
  write.csv(data.frame(priors, beta = beta, radius = radius), file.path(results, "priors.csv"),
            row.names = FALSE)
  invisible(risks)
}

if (sys.nframe() == 0L) {
  # All settings are made in run_study2.R; the values below are the defaults.
  beta <- study_setting("beta", 4.5)
  priors <- data.frame(
    prior = study_setting_text("prior-labels", c("H1-tuned", "Smoothness matching",
                                                 "Unscaled undersmoothing", "L2-tuned")),
    alpha = study_setting("prior-alpha", c(beta - 3, beta, beta - 3, beta - 1)),
    kappa = study_setting("prior-kappa", c(3 / (2 * beta + 1), 0, 0, 1 / (2 * beta + 1))))
  n <- log_grid(study_setting("n-from", 3), study_setting("n-to", 15),
                study_setting("n-step", .25))
  run_study2_risks(priors, beta = beta, radius = study_setting("radius", 100),
                   losses = study_setting_text("losses", c("L2", "H1")), n = n,
                   fit_from = study_setting("fit-from", 1e12),
                   replications = as.integer(study_setting("replications", 100)),
                   mc_n_step = study_setting("mc-n-step", .5))
}
