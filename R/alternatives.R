# Simple alternative generators on the uniform scale.

#' Beta alternative sampler
beta_sampler <- function(a, b) {
  function(n_rep, n) matrix(stats::rbeta(n_rep * n, shape1 = a, shape2 = b), nrow = n_rep, ncol = n)
}

#' Two-component beta mixture sampler
beta_mixture_sampler <- function(weight, a1, b1, a2, b2) {
  function(n_rep, n) {
    mask <- stats::runif(n_rep * n) < weight
    out <- numeric(n_rep * n)
    out[mask] <- stats::rbeta(sum(mask), shape1 = a1, shape2 = b1)
    out[!mask] <- stats::rbeta(sum(!mask), shape1 = a2, shape2 = b2)
    matrix(out, nrow = n_rep, ncol = n)
  }
}

piecewise_linear_cdf_sampler <- function(knots, cdf_values) {
  knots <- as.numeric(knots)
  cdf_values <- as.numeric(cdf_values)
  if (any(diff(knots) <= 0) || any(diff(cdf_values) < -1e-12)) {
    stop("invalid knots or cdf values", call. = FALSE)
  }
  function(n_rep, n) {
    matrix(stats::approx(cdf_values, knots, xout = stats::runif(n_rep * n), rule = 2)$y,
           nrow = n_rep, ncol = n)
  }
}

#' Asymmetric finite-sample alternative under which p = 2 can beat endpoints
asymmetric_p2_sampler <- function(strength = 0.189154) {
  u <- c(0, 0.65, 0.90, 1)
  h <- c(0, 1, -0.02, 0)
  cdf <- u + strength * h
  piecewise_linear_cdf_sampler(u, cdf)
}
