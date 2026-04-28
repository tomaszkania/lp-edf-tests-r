# Asymptotic limiting distribution and p-values.

clamp01 <- function(x) {
  max(0, min(1, as.numeric(x)))
}

#' Kolmogorov limiting cdf
ks_cdf <- function(x, tol = 1e-14, max_terms = 100000L) {
  if (x <= 0) return(0)
  clamp01(1 - ks_sf(x, tol = tol, max_terms = max_terms))
}

#' Kolmogorov limiting survival function
ks_sf <- function(x, tol = 1e-14, max_terms = 100000L) {
  if (x <= 0) return(1)
  s <- 0
  for (k in seq_len(max_terms)) {
    term <- 2 * (-1)^(k - 1L) * exp(-2 * k^2 * x^2)
    s <- s + term
    if (abs(term) < tol) break
  }
  clamp01(s)
}

#' Kuiper limiting cdf
kuiper_cdf <- function(x, tol = 1e-14, max_terms = 100000L) {
  if (x <= 0) return(0)
  s <- 1
  for (k in seq_len(max_terms)) {
    term <- 2 * (1 - 4 * k^2 * x^2) * exp(-2 * k^2 * x^2)
    s <- s + term
    if (abs(term) < tol) break
  }
  clamp01(s)
}

#' Kuiper limiting survival function
kuiper_sf <- function(x, tol = 1e-14, max_terms = 100000L) {
  if (x <= 0) return(1)
  # This upper-tail representation is stable in the ordinary critical-value range.
  s <- 0
  for (k in seq_len(max_terms)) {
    term <- 2 * (4 * k^2 * x^2 - 1) * exp(-2 * k^2 * x^2)
    s <- s + term
    if (abs(term) < tol) break
  }
  clamp01(s)
}

q_p <- function(r, p) {
  r <- as.numeric(r)
  out <- numeric(length(r))
  edge <- r <= 0 | r >= 1
  out[edge] <- 1
  if (any(!edge)) {
    rr <- r[!edge]
    lr <- log(rr)
    ls <- log1p(-rr)
    m <- pmax(lr, ls)
    out[!edge] <- exp(m + log(exp(p * (lr - m)) + exp(p * (ls - m))) / p)
  }
  out
}

lp_integrand <- function(r, m, p, x) {
  q <- q_p(r, p)
  expo <- exp(-m^2 * pi^2 * q^2 / (2 * x^2))
  bracket <- ((m^2 * pi^2 * q^2 / x^2) - 1) * sin(m * pi * r)^2 -
    m * pi * r * sin(2 * m * pi * r)
  r^(p - 1) * q^(1 - p) * expo * bracket
}

auto_mmax <- function(x, p, tol = 1e-12, max_terms = 10000L) {
  if (x <= 0) return(0L)
  qmin <- 2^(1 / p - 1)
  cstar <- pi^2 * qmin^2 / (2 * x^2)
  for (m in seq_len(max_terms)) {
    if (m > 5L && m^2 * exp(-cstar * m^2) < tol) return(m)
  }
  max_terms
}

#' Limiting cdf of sqrt(n) T_{n,p}
#'
#' @param x Positive argument.
#' @param p Norm index.
#' @param tol Numerical tolerance.
#' @param max_terms Maximum spectral terms.
#' @return Limiting cdf value.
lp_cdf <- function(x, p = Inf, tol = 1e-10, max_terms = NULL) {
  check_p(p)
  if (x <= 0) return(0)
  if (is.infinite(p)) return(ks_cdf(x, tol = tol))
  if (p == 1) return(kuiper_cdf(x, tol = tol))
  if (is.null(max_terms)) max_terms <- auto_mmax(x, p, tol = tol)
  total <- 0
  pref <- 2 * sqrt(2 * pi) / x
  for (m in seq_len(max_terms)) {
    val <- stats::integrate(
      function(r) lp_integrand(r, m = m, p = p, x = x),
      lower = 0, upper = 1, rel.tol = tol, abs.tol = tol,
      subdivisions = 200L, stop.on.error = FALSE
    )$value
    total <- total + pref * val
  }
  clamp01(total)
}


auto_kmax_reflection <- function(x, tol = 1e-12) {
  if (x <= 0) return(8L)
  max(6L, ceiling(sqrt(max(1, -log(tol)) / (2 * x^2))) + 6L)
}

reflection_tail_integrand <- function(r, p, x, k_max) {
  q <- q_p(r, p)
  k <- seq(-k_max, k_max)
  first <- vapply(seq_along(r), function(j) {
    sum(k^2 * exp(-2 * x^2 * k^2 / q[j]^2))
  }, numeric(1L))
  second <- vapply(seq_along(r), function(j) {
    kk <- k[k != 0]
    sum((kk + 1) * (kk + 1 - r[j]) * exp(-2 * x^2 * (kk + 1 - r[j])^2 / q[j]^2))
  }, numeric(1L))
  4 * x^2 * r^(p - 1) * q^(-p - 2) * (first - second)
}

#' Reflection-principle limiting survival function for generic finite p
lp_sf_reflection <- function(x, p, tol = 1e-12, k_max = NULL) {
  check_p(p)
  if (x <= 0) return(1)
  if (is.infinite(p)) return(ks_sf(x, tol = tol))
  if (p == 1) return(kuiper_sf(x, tol = tol))
  if (is.null(k_max)) k_max <- auto_kmax_reflection(x, tol = tol)
  val <- stats::integrate(
    function(r) reflection_tail_integrand(r, p = p, x = x, k_max = k_max),
    lower = 0, upper = 1, rel.tol = tol, abs.tol = tol,
    subdivisions = 200L, stop.on.error = FALSE
  )$value
  clamp01(exp(-2 * x^2) + val)
}

#' Limiting survival function of sqrt(n) T_{n,p}
lp_sf <- function(x, p = Inf, tol = 1e-10, max_terms = NULL,
                  method = c("auto", "spectral", "reflection"), tail_switch = 1.5) {
  check_p(p)
  method <- match.arg(method)
  if (x <= 0) return(1)
  if (is.infinite(p)) return(ks_sf(x, tol = tol))
  if (p == 1) return(kuiper_sf(x, tol = tol))
  if (method == "auto") {
    method <- if (x >= tail_switch) "reflection" else "spectral"
  }
  if (method == "reflection") {
    return(lp_sf_reflection(x, p = p, tol = tol, k_max = max_terms))
  }
  cdf <- lp_cdf(x, p = p, tol = tol, max_terms = max_terms)
  if (cdf > 0.999999) {
    warning("spectral survival probability computed as 1 - cdf may have lost precision; use method = 'reflection'", call. = FALSE)
  }
  clamp01(1 - cdf)
}

#' Asymptotic p-value for an observed unscaled statistic
lp_pvalue <- function(statistic, n, p = Inf, tol = 1e-10, max_terms = NULL) {
  lp_sf(sqrt(n) * statistic, p = p, tol = tol, max_terms = max_terms)
}

#' Limiting upper-tail critical value
lp_isf <- function(alpha, p = Inf, tol = 1e-8) {
  if (!(alpha > 0 && alpha < 1)) stop("alpha must lie in (0, 1)", call. = FALSE)
  f <- function(x) lp_sf(x, p = p, tol = tol) - alpha
  lo <- .Machine$double.eps
  hi <- 2
  while (f(hi) > 0) hi <- 2 * hi
  stats::uniroot(f, lower = lo, upper = hi, tol = tol)$root
}
