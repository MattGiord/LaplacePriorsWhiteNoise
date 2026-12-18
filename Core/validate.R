# Run from the main folder of the repository with Rscript --vanilla Core/validate.R.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
root <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE), mustWork = TRUE))
source(file.path(root, "posterior.R"))
source(file.path(root, "wavelets.R"))

check_close <- function(observed, expected, tolerance, label) {
  error <- max(abs(observed - expected) / pmax(abs(expected), 1e-12))
  if (!is.finite(error) || error > tolerance) {
    stop(label, ": relative error ", format(error), " exceeds ", tolerance)
  }
}

quadrature_posterior <- function(x, g, n) {
  mode <- sign(x) * max(abs(x) - g / n, 0)
  scale <- if (g > n * abs(x)) min(1 / sqrt(n), 1 / (g - n * abs(x))) else 1 / sqrt(n)
  kernel <- function(u) {
    shift <- scale * u
    result <- exp(-n * shift^2 / 2 - n * (mode - x) * shift -
                    g * (abs(mode + shift) - abs(mode)))
    result[!is.finite(u)] <- 0
    result
  }
  cut <- -mode / scale
  moment <- function(k) {
    f <- function(u) u^k * kernel(u)
    integrate(f, -Inf, cut, rel.tol = 1e-10, abs.tol = 1e-12, subdivisions = 1000L)$value +
      integrate(f, cut, Inf, rel.tol = 1e-10, abs.tol = 1e-12, subdivisions = 1000L)$value
  }
  den <- moment(0)
  u1 <- moment(1) / den
  u2 <- moment(2) / den
  positive <- integrate(kernel, cut, Inf, rel.tol = 1e-10, abs.tol = 1e-12)$value
  c(mean = mode + scale * u1, variance = scale^2 * (u2 - u1^2),
    weight = positive / den)
}

set.seed(314159)
n <- 400
truth <- c(-.2, 0, .4)
noise <- matrix(rnorm(3L * 30000L), nrow = 3L)
x <- vapply(seq_len(ncol(noise)), function(i) simulate_white_noise(truth, n, noise[, i]),
            numeric(length(truth)))
residuals <- sqrt(n) * (x - truth)
stopifnot(max(abs(rowMeans(residuals))) < .02,
          max(abs(cov(t(residuals)) - diag(3L))) < .025)
set.seed(5)
x_default <- simulate_white_noise(truth, n)
set.seed(5)
stopifnot(identical(x_default, truth + rnorm(length(truth)) / sqrt(n)))
cat("White noise draws have the prescribed mean and covariance.\n")

cases <- rbind(c(0, 3, 10), c(.8, 5, 100), c(-.2, 4, 40),
               c(0, 1e4, 100), c(.1, 10, 100), c(3, .1, 1))
for (i in seq_len(nrow(cases))) {
  x <- cases[i, 1L]
  g <- cases[i, 2L]
  n <- cases[i, 3L]
  moments <- posterior_mean_m2(x, g, n, centre = x)
  ref <- quadrature_posterior(x, g, n)
  stopifnot(abs(posterior_components(x, g, n)$weight - ref["weight"]) < 2e-8,
            abs(moments$mean - ref["mean"]) < 2e-8 * sqrt(ref["variance"]))
  check_close(moments$variance, ref["variance"], 2e-8, "Posterior variance")
  check_close(moments$m2, ref["variance"] + (ref["mean"] - x)^2,
              2e-8, "Posterior second moment about x")

  draws <- drop(posterior_sample(x, g, n, 100000L))
  stopifnot(abs(mean(draws) - moments$mean) < 6 * sqrt(moments$variance / length(draws)))
  check_close(var(draws), moments$variance, .035, "Draw variance")
}
for (a in c(0, 5, 11.9, 12, 20, 100, 1e8)) {
  scale <- max(1, a)
  integrals <- vapply(0:2, function(k) {
    integrate(function(v) v^k * exp(-v^2 / (2 * scale^2) - a * v / scale),
              0, Inf, rel.tol = 1e-11)$value / scale^k
  }, numeric(1L))
  observed <- half_normal_moments(a)
  check_close(observed$mean, integrals[2L] / integrals[1L], 2e-9, "Half-normal mean")
  check_close(observed$variance, integrals[3L] / integrals[1L] -
                (integrals[2L] / integrals[1L])^2, 2e-8, "Half-normal variance")
}
cat("Marginal posterior moments and sampling agree with numerical integration.\n")

frequencies <- 2 * pi * c(1L, 3L)
modes <- c(-.25i, .125)
fourier_truth <- function(t, order) {
  2 * Re(drop(exp(1i * outer(t, frequencies)) %*% (modes * (1i * frequencies)^order)))
}

J <- 8L
bank <- interval_bank(Jmax = J, filters = interval_db32(file.path(root, "interval_db32_balanced.tsv")))
grid <- interval_quadrature(J, resolution = 5L)
B <- interval_basis_values(bank, J, grid$Jgrid, grid$index, orders = 0L)[[1L]]
stopifnot(max(abs(crossprod(B, B * grid$weights) - diag(ncol(B)))) < 1e-8)

indices <- c(0L, 7L, 311L, 2^10)
basis <- interval_basis_values(bank, J, Jgrid = 10L, index = indices)
dense <- interval_basis_values(bank, J, Jgrid = 10L)
f <- interval_fourier_coefficients(bank, J, frequencies, modes)
for (order in 0:2) {
  pointwise_truth <- fourier_truth(indices / 2^10, order)
  stopifnot(max(abs(basis[[order + 1L]] - dense[[order + 1L]][indices + 1L, ])) < 1e-11,
            max(abs(drop(basis[[order + 1L]] %*% f) - pointwise_truth)) < 1e-7)
}
cat("Interval point evaluations agree with analytic functions and derivatives.\n")

n <- 1e5
g <- g_seq(length(f), alpha = 2.5, delta = calibrated_delta(n, beta = 5, alpha = 2.5))
x <- simulate_white_noise(f, n)
moments <- posterior_mean_m2(x, g, n)
for (B in basis) {
  fit <- posterior_projection(x, g, n, B, nsamp = 4096L)
  stopifnot(max(abs(fit$mean - drop(B %*% moments$mean))) < 1e-12,
            max(abs(fit$variance - drop(B^2 %*% moments$variance))) < 1e-12)
  values <- tcrossprod(posterior_sample(x, g, n, 12000L), B)
  mass <- colMeans(sweep(values, 2L, fit$lower, ">=") & sweep(values, 2L, fit$upper, "<="))
  stopifnot(all(abs(mass - .95) < .02),
            all(abs(colMeans(values) - fit$mean) < 6 * sqrt(fit$variance / nrow(values))))
  check_close(apply(values, 2L, var), fit$variance, .065, "Draw variance after projection")
}
cat("Pointwise bands contain the expected posterior mass on fresh draws.\n")
