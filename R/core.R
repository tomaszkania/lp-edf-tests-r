# Core empirical-distribution-function statistics.

check_p <- function(p) {
  if (!(is.numeric(p) && length(p) == 1L && (is.infinite(p) || p >= 1))) {
    stop("p must be a single number with p >= 1, or Inf", call. = FALSE)
  }
  invisible(p)
}

#' EDF deviations on the uniform scale
#'
#' @param u Numeric vector of observations already transformed to the uniform scale.
#' @return A list with entries `d_plus` and `d_minus`.
edf_deviations_uniform <- function(u) {
  u <- sort(as.numeric(u))
  u <- u[is.finite(u)]
  if (length(u) == 0L) {
    stop("sample contains no finite observations", call. = FALSE)
  }
  if (any(u < 0 | u > 1)) {
    stop("uniform-scale observations must lie in [0, 1]", call. = FALSE)
  }
  n <- length(u)
  i <- seq_len(n)
  list(
    d_plus = max(i / n - u),
    d_minus = max(u - (i - 1) / n)
  )
}

#' Transform observations by a null cdf
#'
#' @param x Numeric sample.
#' @param cdf Null cdf function, for example `pnorm`.
#' @param ... Extra arguments passed to `cdf`.
#' @return Numeric vector on the uniform scale.
transform_sample <- function(x, cdf = stats::punif, ...) {
  if (!is.function(cdf)) {
    stop("cdf must be a function such as pnorm or punif", call. = FALSE)
  }
  u <- cdf(x, ...)
  as.numeric(u)
}

#' Lp EDF statistic on the uniform scale
#'
#' @param u Numeric vector on `[0, 1]`.
#' @param p Norm index. Use `Inf` for Kolmogorov-Smirnov and `1` for Kuiper.
#' @return The unscaled statistic `T_{n,p}`.
lp_statistic_uniform <- function(u, p = Inf) {
  check_p(p)
  d <- edf_deviations_uniform(u)
  if (is.infinite(p)) {
    return(max(d$d_plus, d$d_minus))
  }
  (d$d_plus^p + d$d_minus^p)^(1 / p)
}

#' Lp EDF statistic for a sample under a null cdf
#'
#' @param x Numeric sample.
#' @param cdf Null cdf function.
#' @param p Norm index.
#' @param ... Extra arguments passed to `cdf`.
#' @return The unscaled statistic `T_{n,p}`.
lp_statistic <- function(x, cdf = stats::punif, p = Inf, ...) {
  lp_statistic_uniform(transform_sample(x, cdf, ...), p = p)
}

#' One-sample Lp EDF test
#'
#' @param x Numeric sample.
#' @param cdf Null cdf function.
#' @param p Norm index.
#' @param method `"asymptotic"` or `"montecarlo"`.
#' @param n_mc Number of Monte Carlo replicates for finite-sample calibration.
#' @param seed Optional RNG seed for Monte Carlo calibration.
#' @param ... Extra arguments passed to `cdf`.
#' @return A list with the statistic, scaled statistic, p-value, deviations, sample size, p, and method.
lp_test <- function(x, cdf = stats::punif, p = Inf,
                    method = c("asymptotic", "montecarlo"),
                    n_mc = 100000L, seed = NULL, ...) {
  method <- match.arg(method)
  u <- transform_sample(x, cdf, ...)
  u <- u[is.finite(u)]
  n <- length(u)
  if (n == 0L) {
    stop("sample contains no finite observations", call. = FALSE)
  }
  d <- edf_deviations_uniform(u)
  stat <- if (is.infinite(p)) max(d$d_plus, d$d_minus) else (d$d_plus^p + d$d_minus^p)^(1 / p)
  scaled <- sqrt(n) * stat
  pval <- if (method == "asymptotic") {
    lp_pvalue(stat, n = n, p = p)
  } else {
    monte_carlo_pvalue(stat, n = n, p = p, n_mc = n_mc, seed = seed)
  }
  structure(
    list(
      statistic = stat,
      statistic_scaled = scaled,
      pvalue = pval,
      d_plus = d$d_plus,
      d_minus = d$d_minus,
      n = n,
      p = p,
      method = method
    ),
    class = "ellptest_result"
  )
}

print.ellptest_result <- function(x, ...) {
  cat("Lp EDF goodness-of-fit test\n")
  cat("  p: ", x$p, "\n", sep = "")
  cat("  n: ", x$n, "\n", sep = "")
  cat("  statistic: ", signif(x$statistic, 6), "\n", sep = "")
  cat("  sqrt(n) statistic: ", signif(x$statistic_scaled, 6), "\n", sep = "")
  cat("  p-value: ", signif(x$pvalue, 6), "\n", sep = "")
  invisible(x)
}

#' Weighted Lp EDF statistic on the uniform scale
#'
#' @param u Numeric vector on `[0, 1]`.
#' @param p Norm index.
#' @param w_plus Positive weight for `D+`.
#' @param w_minus Positive weight for `D-`.
#' @return The unscaled weighted statistic.
weighted_lp_statistic_uniform <- function(u, p = Inf, w_plus = 1, w_minus = 1) {
  check_p(p)
  if (w_plus <= 0 || w_minus <= 0) stop("weights must be positive", call. = FALSE)
  d <- edf_deviations_uniform(u)
  if (is.infinite(p)) return(max(w_plus * d$d_plus, w_minus * d$d_minus))
  (w_plus * d$d_plus^p + w_minus * d$d_minus^p)^(1 / p)
}

#' Weighted Lp EDF statistic for a sample under a null cdf
weighted_lp_statistic <- function(x, cdf = stats::punif, p = Inf, w_plus = 1, w_minus = 1, ...) {
  weighted_lp_statistic_uniform(transform_sample(x, cdf, ...), p = p, w_plus = w_plus, w_minus = w_minus)
}

#' Parametric-bootstrap fitted-null Lp EDF test
#'
#' @param x Numeric sample.
#' @param fit Function returning fitted parameters from a sample.
#' @param cdf Function `cdf(x, params)` returning fitted cdf values.
#' @param rvs Function `rvs(params, n)` generating a bootstrap sample.
#' @param p Norm index.
#' @param n_boot Number of bootstrap samples.
#' @param seed Optional seed.
#' @return A list with statistic, p-value and fitted parameters.
parametric_bootstrap_lp_test <- function(x, fit, cdf, rvs, p = Inf, n_boot = 999L, seed = NULL) {
  check_p(p)
  if (!is.null(seed)) set.seed(seed)
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) stop("sample contains no finite observations", call. = FALSE)
  params <- fit(x)
  u <- cdf(x, params)
  stat <- lp_statistic_uniform(u, p = p)
  exceed <- 0L
  for (b in seq_len(n_boot)) {
    xb <- rvs(params, length(x))
    params_b <- fit(xb)
    ub <- cdf(xb, params_b)
    stat_b <- lp_statistic_uniform(ub, p = p)
    exceed <- exceed + as.integer(stat_b >= stat)
  }
  pvalue <- (exceed + 1) / (n_boot + 1)
  structure(list(
    statistic = stat,
    statistic_scaled = sqrt(length(x)) * stat,
    pvalue = pvalue,
    p = p,
    n = length(x),
    n_boot = n_boot,
    fitted_params = params
  ), class = "ellptest_result")
}
