# Monte Carlo calibration and power utilities.

lp_from_uniform_matrix <- function(u, p) {
  x <- t(apply(u, 1L, sort))
  n <- ncol(x)
  i <- seq_len(n)
  d_plus <- apply(sweep(x, 2L, i / n, function(col, grid) grid - col), 1L, max)
  d_minus <- apply(sweep(x, 2L, (i - 1) / n, function(col, grid) col - grid), 1L, max)
  if (is.infinite(p)) return(pmax(d_plus, d_minus))
  (d_plus^p + d_minus^p)^(1 / p)
}

#' Simulate exact finite-sample null statistics
exact_null_sample <- function(n, p = Inf, n_mc = 100000L, seed = NULL, block_size = 10000L) {
  check_p(p)
  if (!is.null(seed)) set.seed(seed)
  out <- numeric(n_mc)
  done <- 0L
  while (done < n_mc) {
    b <- min(block_size, n_mc - done)
    u <- matrix(stats::runif(b * n), nrow = b, ncol = n)
    out[(done + 1L):(done + b)] <- lp_from_uniform_matrix(u, p = p)
    done <- done + b
  }
  out
}

#' Monte Carlo p-value under the exact simple null
monte_carlo_pvalue <- function(statistic, n, p = Inf, n_mc = 100000L, seed = NULL) {
  vals <- exact_null_sample(n, p = p, n_mc = n_mc, seed = seed)
  (1 + sum(vals >= statistic)) / (n_mc + 1)
}

#' Monte Carlo critical value under the exact simple null
monte_carlo_critical_value <- function(n, p = Inf, alpha = 0.05, n_mc = 100000L, seed = NULL) {
  vals <- exact_null_sample(n, p = p, n_mc = n_mc, seed = seed)
  as.numeric(stats::quantile(vals, probs = 1 - alpha, type = 8))
}

#' Simulate finite-sample power against a sampler on the uniform scale
simulate_power <- function(n, p = Inf, alpha = 0.05, sampler, n_null = 50000L,
                           n_alt = 50000L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  crit <- monte_carlo_critical_value(n, p = p, alpha = alpha, n_mc = n_null)
  u <- sampler(n_alt, n)
  vals <- lp_from_uniform_matrix(u, p = p)
  mean(vals > crit)
}

#' Calibrate minimum-p-value selection over a finite p-grid
adaptive_grid_threshold <- function(n, p_values, alpha = 0.05, n_mc = 100000L, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  u <- matrix(stats::runif(n_mc * n), nrow = n_mc, ncol = n)
  stats_list <- lapply(p_values, function(p) lp_from_uniform_matrix(u, p = p))
  names(stats_list) <- as.character(p_values)
  min_p <- rep(1, n_mc)
  for (vals in stats_list) {
    sorted <- sort(vals)
    pvals <- (length(sorted) - findInterval(vals, sorted, left.open = TRUE)) / length(sorted)
    min_p <- pmin(min_p, pvals)
  }
  list(threshold = as.numeric(stats::quantile(min_p, probs = alpha, type = 8)), null_statistics = stats_list)
}

#' Minimum empirical p-values over a calibrated finite p-grid
adaptive_grid_pvalues <- function(u, null_statistics) {
  u <- as.matrix(u)
  out <- rep(1, nrow(u))
  for (name in names(null_statistics)) {
    p <- if (name == "Inf") Inf else as.numeric(name)
    vals <- null_statistics[[name]]
    obs <- lp_from_uniform_matrix(u, p = p)
    sorted <- sort(vals)
    pvals <- (length(sorted) - findInterval(obs, sorted, left.open = TRUE)) / length(sorted)
    out <- pmin(out, pvals)
  }
  out
}
