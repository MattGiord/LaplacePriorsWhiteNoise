# Shared code: boundary-corrected Daubechies wavelets on [0, 1] with 32 vanishing
# moments (Cohen, Daubechies and Vial, 1993), exact wavelet coefficients of
# trigonometric functions, point values of the basis functions and their
# derivatives, quadrature on [0, 1], and the basis ordering used in the paper.
# The table interval_db32_balanced.tsv holds the filter and its boundary
# refinement data.

scaling_fourier <- function(omega, h) {
  # phi_hat(omega) = product_{r>=1} m0(omega/2^r), phi_hat(0)=1.
  value <- 1 + 0i
  for (r in 1:55) {
    argument <- omega / 2^r
    value <- value * sum(h * exp(-1i * argument * (0:(length(h) - 1L)))) / sqrt(2)
    if (abs(argument) < 1e-15) break
  }
  value
}

interval_db32 <- function(path = "Core/interval_db32_balanced.tsv") {
  rows <- readLines(path)
  fields <- lapply(strsplit(rows, "\t", fixed = TRUE), as.numeric)
  h <- fields[[1L]]
  N <- length(h) / 2L
  stopifnot(N == 32L, length(fields) == 2L * N + 10L)
  list(h = h,
       left = do.call(rbind, fields[1L + seq_len(N)]),
       right = do.call(rbind, fields[1L + N + seq_len(N)]), N = N,
       phi = fields[1L + 2L*N + (1:3)],
       left_endpoints = fields[1L + 2L*N + (4:6)],
       right_endpoints = fields[1L + 2L*N + (7:9)])
}

interval_refinement <- function(m, filters, edges = NULL) {
  N <- filters$N
  h <- filters$h
  g <- (-1)^(seq_along(h) - 1L) * rev(h)
  H <- matrix(0, 2L*m, m)
  start <- seq_len(ncol(filters$left))
  H[start, seq_len(N)] <- t(filters$left)
  H[2L*m + 1L - start, m + 1L - seq_len(N)] <- t(filters$right)
  interior <- seq_len(m - 2L*N)
  G <- matrix(0, 2L*m, length(interior))
  for (k in interior) {
    at <- N + 2L*k + (seq_along(h) - 1L)
    H[at, N+k] <- h
    G[at, k] <- g
  }
  if (is.null(edges)) {
    existing <- cbind(H, G)
    # Complete each edge locally in V_{j+1}, leaving interior wavelets intact.
    complete_edge <- function(indices) {
      decomp <- svd(t(existing[indices, ]), nu = 0L, nv = length(indices))
      rank <- length(indices) - N
      stopifnot(decomp$d[rank] > 1e-7, decomp$d[rank+1L] < 1e-11)
      projector <- tcrossprod(decomp$v[, rank + seq_len(N)])
      result <- matrix(0, length(indices), N)
      # Fix the orientation using projected coordinate vectors.
      for (i in seq_len(N)) {
        at <- which.max(round(diag(projector), 12L))
        column <- projector[, at] / sqrt(projector[at, at])
        result[, i] <- column
        projector <- projector - tcrossprod(column)
      }
      result
    }
    edges <- list(left = complete_edge(seq_len(m)),
                  right = complete_edge(2L*m + 1L - seq_len(m)))
  }
  left <- right <- matrix(0, 2L*m, N)
  left[seq_len(nrow(edges$left)), ] <- edges$left
  right[2L*m + 1L - seq_len(nrow(edges$right)), ] <- edges$right
  Q <- cbind(H, left, G, right[, N:1L])
  stopifnot(max(abs(crossprod(Q) - diag(2L*m))) < 1e-10)
  list(transform = Q, edges = edges)
}

interval_bank <- function(J0 = 7L, Jmax = 10L, filters = interval_db32()) {
  stopifnot(J0 >= 7L, Jmax >= J0, J0 == floor(J0), Jmax == floor(Jmax))
  transforms <- setNames(list(diag(2^J0)), J0)
  edges <- NULL
  for (j in seq_len(Jmax - J0) + J0 - 1L) {
    m <- 2^j
    previous <- transforms[[as.character(j)]]
    level <- interval_refinement(m, filters, edges)
    Q <- level$transform
    edges <- level$edges
    transforms[[as.character(j + 1L)]] <-
      cbind(Q[, seq_len(m)] %*% previous, Q[, (m + 1L):(2L * m)])
  }
  list(J0 = J0, Jmax = Jmax, transforms = transforms, filters = filters)
}

# Refinement samples on a dyadic grid, including one-sided endpoint derivatives.
interval_scaling_samples <- function(h, edge_filter, phi, endpoint, resolution, order) {
  N <- nrow(edge_filter)
  L <- length(h) - 1L
  B <- edge_filter[, seq_len(N)]
  A <- edge_filter[, N + seq_len(L)]
  multiplier <- sqrt(2) * 2^order
  boundary <- matrix(0, N, L + 1L)
  for (x in L:1L) {
    at <- 2L*x - seq_len(L)
    part <- numeric(L)
    use <- at >= 0L & at <= L
    part[use] <- phi[at[use] + 1L]
    boundary[, x+1L] <- multiplier * drop(A %*% part)
    if (2L*x <= L)
      boundary[, x+1L] <- boundary[, x+1L] + multiplier * drop(B %*% boundary[, 2L*x+1L])
  }

  # These endpoint anchors are computed before rounding the refinement filters.
  boundary[, 1L] <- endpoint
  for (level in seq_len(resolution)) {
    stride <- 2^(level-1L)
    refined_phi <- numeric(2L * L * stride + 1L)
    for (i in seq_along(h)) {
      at <- (i-1L)*stride + seq_along(phi)
      refined_phi[at] <- refined_phi[at] + h[i] * phi
    }
    boundary_fine <- matrix(0, N, length(refined_phi))
    boundary_fine[, seq_len(ncol(boundary))] <- B %*% boundary
    for (i in seq_len(L)) {
      at <- i*stride + seq_along(phi)
      boundary_fine[, at] <- boundary_fine[, at] + tcrossprod(A[, i], phi)
    }
    even_points <- seq.int(1L, length(refined_phi), by = 2L)
    refined_phi <- multiplier * refined_phi
    boundary_fine <- multiplier * boundary_fine
    refined_phi[even_points] <- phi
    boundary_fine[, even_points] <- boundary
    phi <- refined_phi
    boundary <- boundary_fine
  }
  list(phi = phi, boundary = t(boundary))
}

interval_basis_values <- function(bank, J, Jgrid, index = 0:(2^Jgrid), orders = 0:2) {
  stopifnot(J >= bank$J0, J <= bank$Jmax, J == floor(J), Jgrid >= J,
            Jgrid == floor(Jgrid), length(index) > 0L, all(is.finite(index)),
            all(index == floor(index)), all(index >= 0), all(index <= 2^Jgrid),
            !is.unsorted(index), length(orders) > 0L, all(orders %in% 0:2))
  filters <- bank$filters
  N <- filters$N
  m <- 2^J
  grid <- 2^Jgrid
  stride <- 2^(Jgrid-J)
  transform <- bank$transforms[[as.character(J)]]
  lapply(orders, function(s) {
    phi <- filters$phi[[s+1L]]
    left <- interval_scaling_samples(filters$h, filters$left, phi,
                                    filters$left_endpoints[[s+1L]], Jgrid-J, s)
    right <- interval_scaling_samples(rev(filters$h), filters$right, (-1)^s*rev(phi),
                                     filters$right_endpoints[[s+1L]], Jgrid-J, s)
    v <- matrix(0, length(index), m)
    at <- index < nrow(left$boundary)
    v[at, seq_len(N)] <- left$boundary[index[at]+1L, ]
    at <- grid-index < nrow(right$boundary)
    v[at, m+1L-seq_len(N)] <- (-1)^s * right$boundary[grid-index[at]+1L, ]
    for (k in seq_len(m-2L*N)) {
      shift <- k*stride
      before <- findInterval(shift - 1L, index)
      through <- findInterval(shift + length(left$phi) - 1L, index)
      at <- before + seq_len(through - before)
      v[at, N+k] <- left$phi[index[at]-shift+1L]
    }
    (v %*% transform) * m^(s + .5)
  })
}

interval_quadrature <- function(J, resolution = 5L) {
  # Integrate with extra nodes near the endpoints, where high-order boundary
  # functions vary fastest. Use eighth-order extrapolated trapezoidal weights.
  m <- 2^J
  edge <- 8L
  boost <- 3L
  step <- 2^boost
  fine_res <- resolution + boost
  grid <- m * 2^fine_res
  edge_grid <- edge * 2^fine_res
  trapezoidal <- function(n) {
    factors <- 1
    for (i in 1:3)
      factors <- (c(4^i*factors, 0) - c(0, factors))/(4^i - 1)
    weights <- numeric(n+1L)
    for (i in seq_along(factors)) {
      stride <- 2^(i-1L)
      at <- seq.int(1L, n+1L, by = stride)
      weights[at] <- weights[at] + stride * factors[i]
    }
    weights[c(1L, n+1L)] <- weights[c(1L, n+1L)] / 2
    weights
  }
  weights <- numeric(grid+1L)
  for (at in list(seq_len(edge_grid+1L), seq.int(grid-edge_grid+1L, grid+1L)))
    weights[at] <- trapezoidal(edge_grid)/grid
  at <- seq.int(edge_grid+1L, grid-edge_grid+1L, by = step)
  weights[at] <- weights[at] + trapezoidal(length(at)-1L)*step/grid
  include <- which(weights != 0)
  list(Jgrid = J+fine_res, index = include-1L, t = (include-1L)/grid,
       weights = weights[include])
}

interval_boundary_fourier <- function(omega, h, filter) {
  N <- nrow(filter)
  B <- filter[, seq_len(N)]
  A <- filter[, N + seq_len(length(h)-1L)]
  shifts <- seq_len(ncol(A))
  value <- drop(solve(sqrt(2)*diag(N) - B, rowSums(A)))
  for (level in 40:1) {
    arg <- omega/2^level
    forcing <- exp(1i * arg * shifts) * scaling_fourier(-arg, h)
    value <- drop(B %*% value + A %*% forcing) / sqrt(2)
  }
  value
}

interval_fourier_coefficients <- function(bank, J, frequencies, coefficients) {
  stopifnot(J >= bank$J0, J <= bank$Jmax, J == floor(J),
            is.numeric(frequencies), length(frequencies) > 0L,
            length(frequencies) == length(coefficients), all(is.finite(frequencies)),
            all(is.finite(coefficients)))
  filter <- bank$filters
  h <- filter$h
  m <- 2^J
  interior <- seq_len(m - 2L*filter$N)
  transform <- bank$transforms[[as.character(J)]]
  fine <- numeric(m)
  for (k in seq_along(frequencies)) {
    omega <- frequencies[k]/m
    left <- interval_boundary_fourier(omega, h, filter$left)
    middle <- exp(1i * omega * interior) * scaling_fourier(-omega, h)
    right <- exp(1i * frequencies[k]) *
      interval_boundary_fourier(-omega, rev(h), filter$right)
    fine <- fine + 2*Re(coefficients[k]*c(left, middle, rev(right)))/sqrt(m)
  }
  drop(crossprod(transform, fine))
}

# Retain the constant and linear modes and order the remaining orthogonal
# coarse directions by L2 curvature. This fixed basis is shared by the truths.
smooth_coarse_bank <- function(bank) {
  J <- bank$J0
  grid <- interval_quadrature(J, resolution = 6L)
  basis <- interval_basis_values(bank, J, grid$Jgrid, grid$index, orders = c(0L, 2L))
  polynomials <- cbind(1, 2 * grid$t - 1)
  factor <- qr(crossprod(basis[[1L]], polynomials * grid$weights))
  rotation <- qr.Q(factor, complete = TRUE)
  rotation[, 1:2] <- sweep(rotation[, 1:2], 2L, sign(diag(qr.R(factor))), "*")
  remaining <- 3:ncol(rotation)
  curvature <- basis[[2L]] %*% rotation[, remaining]
  order <- svd(curvature * sqrt(grid$weights), nu = 0L)$v
  rotation[, remaining] <- rotation[, remaining] %*% order[, rev(seq_along(remaining))]
  stopifnot(max(abs(crossprod(rotation) - diag(nrow(rotation)))) < 1e-10)
  bank$transforms <- lapply(bank$transforms, function(transform) {
    at <- seq_len(nrow(rotation))
    transform[, at] <- transform[, at] %*% rotation
    transform
  })
  bank
}

# Within each level, place the boundary directions after the interior
# directions, in increasing order of their maximum absolute curvature.
order_interval_details <- function(bank) {
  N <- bank$filters$N
  first <- bank$J0
  m <- 2^first
  grid <- interval_quadrature(first + 1L, resolution = 6L)
  B <- interval_basis_values(bank, first + 1L, grid$Jgrid, grid$index, orders = 2L)[[1L]]
  boundary <- c(seq_len(N), m - N + seq_len(N))
  roughness <- apply(abs(B[, m + boundary, drop = FALSE]), 2L, max)
  boundary_order <- order(signif(roughness, 12L))
  for (j in first:(bank$Jmax - 1L)) {
    m <- 2^j
    interior <- N + seq_len(m - 2L * N)
    boundary <- c(seq_len(N), m - N + seq_len(N))
    permutation <- c(interior, boundary[boundary_order])
    for (level in (j + 1L):bank$Jmax) {
      key <- as.character(level)
      bank$transforms[[key]][, m + seq_len(m)] <- bank$transforms[[key]][, m + permutation]
    }
  }
  bank
}
