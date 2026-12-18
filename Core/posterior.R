# Shared code: data generation in the Gaussian white noise sequence model and
# exact posterior inference for rescaled Besov-Laplace priors (closed-form
# moments of the truncated Gaussian mixtures and exact sampling).

check_precision <- function(n) {
  stopifnot(is.numeric(n), length(n) == 1L, is.finite(n), n > 0)
}

simulate_white_noise <- function(f0, n, noise = rnorm(length(f0))) {
  check_precision(n)
  stopifnot(is.numeric(f0), is.null(dim(f0)), length(f0) > 0L, all(is.finite(f0)),
            is.numeric(noise), is.null(dim(noise)), length(noise) == length(f0),
            all(is.finite(noise)))
  f0 + noise / sqrt(n)
}

half_normal_moments <- function(a) {
  # U >= 0 has density proportional to exp(-U^2/2 - a U).
  # Work at unit noise scale. For large a, converged integral expansions avoid
  # subtracting two large terms in a^2/2 + log(Phi(-a)).
  shape <- dim(a)
  a <- as.numeric(a)
  mean <- variance <- log_integral <- numeric(length(a))
  ordinary <- a < 12
  if (any(ordinary)) {
    b <- a[ordinary]
    log_tail <- pnorm(b, lower.tail = FALSE, log.p = TRUE)
    mills <- exp(dnorm(b, log = TRUE) - log_tail)
    mean[ordinary] <- mills - b
    variance[ordinary] <- pmax(0, 1 + b * mills - mills^2)
    log_integral[ordinary] <- .5 * b^2 + log_tail + .5 * log(2 * pi)
  }
  if (any(!ordinary)) {
    b <- a[!ordinary]
    series <- lapply(0:2, function(order) {
      term <- rep(factorial(order), length(b))
      total <- term
      for (k in 0:99) {
        next_term <- -term * (order + 2 * k + 2) * (order + 2 * k + 1) /
          (2 * (k + 1) * b^2)
        total <- total + next_term
        if (all(abs(next_term) <= 2e-16 * abs(total))) break
        term <- next_term
      }
      total
    })
    mean[!ordinary] <- series[[2]] / series[[1]] / b
    second <- series[[3]] / series[[1]] / b^2
    variance[!ordinary] <- pmax(0, second - mean[!ordinary]^2)
    log_integral[!ordinary] <- log(series[[1]]) - log(b)
  }
  restore <- function(x) if (is.null(shape)) x else array(x, shape)
  list(mean = restore(mean), variance = restore(variance),
       log_integral = restore(log_integral))
}

posterior_components <- function(x, g, n) {
  check_precision(n)
  stopifnot(is.numeric(x), length(x) > 0L, all(is.finite(x)),
            is.numeric(g), all(is.finite(g)), all(g > 0))
  shape <- dim(x)
  if (length(shape) > 0L) stopifnot(length(shape) == 2L)
  stopifnot(length(g) %in% c(1L, NROW(x), length(x)))
  x <- as.numeric(x)
  g <- rep_len(as.numeric(g), length(x))
  a_positive <- (g - n * x) / sqrt(n)
  a_negative <- (g + n * x) / sqrt(n)
  stopifnot(all(is.finite(a_positive)), all(is.finite(a_negative)))
  plus <- half_normal_moments(a_positive)
  minus <- half_normal_moments(a_negative)
  list(weight = plogis(plus$log_integral - minus$log_integral),
       plus = plus, minus = minus, shape = shape, n = n,
       a_positive = a_positive, a_negative = a_negative)
}

posterior_mean_m2 <- function(x, g, n, centre = 0) {
  parts <- posterior_components(x, g, n)
  w <- parts$weight
  mp <- parts$plus$mean / sqrt(n)
  mm <- -parts$minus$mean / sqrt(n)
  vp <- parts$plus$variance / n
  vm <- parts$minus$variance / n
  stopifnot(is.numeric(centre), all(is.finite(centre)),
            length(centre) %in% c(1L, NROW(x), length(x)))
  centre <- rep_len(as.numeric(centre), length(w))
  mean <- w * mp + (1 - w) * mm
  variance <- w * vp + (1 - w) * vm + w * (1 - w) * (mp - mm)^2
  m2 <- w * (vp + (mp - centre)^2) + (1 - w) * (vm + (mm - centre)^2)
  restore <- function(a) if (is.null(parts$shape)) a else array(a, parts$shape)
  list(mean = restore(mean), m2 = restore(m2), variance = restore(variance))
}

sample_half_normal <- function(a) {
  # Exact rejection sampling for a > 0, inverse CDF otherwise. Sampling the
  # distance from the truncation point avoids cancellation in extreme tails.
  a <- as.numeric(a)
  out <- numeric(length(a))
  ordinary <- which(a <= 0)
  if (length(ordinary)) {
    b <- a[ordinary]
    prob <- pnorm(b) + runif(length(b)) * pnorm(-b)
    prob <- pmin(prob, 1 - .Machine$double.eps)
    out[ordinary] <- pmax(0, qnorm(prob) - b)
  }
  pending <- which(a > 0)
  while (length(pending)) {
    b <- a[pending]
    shift <- 2 / (sqrt(b^2 + 4) + b)
    proposal <- rexp(length(b), rate = b + shift)
    accept <- log(runif(length(b))) <= -.5 * (proposal - shift)^2
    out[pending[accept]] <- proposal[accept]
    pending <- pending[!accept]
  }
  out
}

posterior_sample <- function(x, g, n, nsamp) {
  stopifnot(is.null(dim(x)), length(nsamp) == 1L, is.finite(nsamp),
            nsamp >= 1, nsamp == floor(nsamp))
  parts <- posterior_components(x, g, n)
  positive <- runif(nsamp * length(x)) < rep(parts$weight, each = nsamp)
  z <- rep(sqrt(n) * x, each = nsamp)
  r <- rep(rep_len(g, length(x)) / sqrt(n), each = nsamp)
  a <- ifelse(positive, r - z, r + z)
  u <- sample_half_normal(a) / sqrt(n)
  matrix(ifelse(positive, u, -u), nrow = nsamp)
}

g_seq <- function(lmax, alpha, delta) {
  stopifnot(length(lmax) == 1L, is.finite(lmax), lmax >= 1, lmax == floor(lmax),
            length(alpha) == 1L, is.finite(alpha), alpha > 0,
            length(delta) == 1L, is.finite(delta), delta > 0)
  seq_len(lmax)^(.5 + alpha) / delta
}

calibrated_delta <- function(n, beta, alpha) n^(-(beta - alpha) / (2 * beta + 1))

# Rows of basis are the requested locations or linear functionals, columns
# are the retained coefficients. Each row has an equal-tailed interval.
posterior_projection <- function(x, g, n, basis, nsamp = 5000L, level = .95) {
  stopifnot(is.null(dim(x)), is.matrix(basis), is.numeric(basis),
            nrow(basis) > 0L, ncol(basis) == length(x), all(is.finite(basis)),
            length(nsamp) == 1L, is.finite(nsamp), nsamp >= 2,
            length(level) == 1L, is.finite(level), level > 0, level < 1)
  moments <- posterior_mean_m2(x, g, n)
  draws <- posterior_sample(x, g, n, nsamp)
  alpha <- (1 - level) / 2
  band <- apply(tcrossprod(draws, basis), 2L, quantile,
                probs = c(alpha, 1 - alpha), names = FALSE)
  list(mean = drop(basis %*% moments$mean),
       variance = drop(basis^2 %*% moments$variance),
       lower = band[1L, ], upper = band[2L, ])
}
