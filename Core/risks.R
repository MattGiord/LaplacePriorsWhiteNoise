# Shared code: noise-averaged posterior moments by Gauss-Hermite quadrature,
# tail sums, the specification of the compared priors and the
# contraction exponent lambda in (3.3) of the article.

# Deterministic integration over the standard normal observations.
normal_quadrature <- function(order = 64L) {
  jacobi <- matrix(0, order, order)
  at <- seq_len(order - 1L)
  jacobi[cbind(at, at + 1L)] <- sqrt(at)
  eig <- eigen(jacobi + t(jacobi), symmetric = TRUE)
  list(nodes = eig$values, weights = eig$vectors[1L, ]^2)
}

noise_averaged_moments <- function(f0, g, n, rule) {
  observations <- outer(f0, rep(1, length(rule$nodes))) +
    outer(rep(1, length(f0)), rule$nodes / sqrt(n))
  moments <- posterior_mean_m2(observations, g, n, centre = f0)
  mean <- drop(moments$mean %*% rule$weights)
  list(mean = mean,
       sampling_variance = drop((moments$mean - mean)^2 %*% rule$weights),
       posterior_variance = drop(moments$variance %*% rule$weights),
       posterior_risk = drop(moments$m2 %*% rule$weights))
}

# Priors compared: labels, regularities alpha and scaling exponents kappa, with
# the scalings delta = n^(-kappa) at the precision n.
make_priors <- function(label, alpha, kappa, n) {
  stopifnot(length(label) == length(alpha), length(alpha) == length(kappa),
            !anyDuplicated(label))
  data.frame(prior = label, alpha = alpha, kappa = kappa, delta = n^(-kappa))
}

# Euler-Maclaurin approximation to sum_{l > cutoff} l^-exponent.
power_tail <- function(cutoff, exponent) {
  cutoff^(1 - exponent) / (exponent - 1) - .5 * cutoff^(-exponent) +
    (exponent / 12) * cutoff^(-exponent - 1) -
    (exponent * (exponent + 1) * (exponent + 2) / 720) * cutoff^(-exponent - 3)
}

# Exponent lambda in (3.3) of the article for d = p = 1, i.e. the H^s-contraction rate
# n^(-lambda) of the prior with regularity alpha and scaling delta_n = n^(-kappa),
# uniformly over balls in B^beta_1.
contraction_exponent <- function(beta, alpha, kappa, s) {
  pmin((alpha - s + kappa * (1 + 2 * s)) / (1 + 2 * alpha),
       (1 - kappa) * (beta - s) / (beta + alpha + 1),
       (1 - kappa) * (beta - s - .5) / (beta + alpha))
}

# Exponent lambda_s for a ground truth lying in B^beta_1 for every beta (e.g. a
# smooth one): letting beta grow in (3.3) of the article, the second and third terms
# increase to 1 - kappa, which exceeds the first term since kappa < 1/2.
smooth_truth_exponent <- function(alpha, kappa, s) {
  (alpha - s + kappa * (1 + 2 * s)) / (1 + 2 * alpha)
}
