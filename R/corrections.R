# Stephens-type finite-sample correction constants.

stephens_table <- data.frame(
  p = c(1, 1, 1, 1.5, 1.5, 1.5, 2, 2, 2, 3, 3, 3, 4, 4, 4, Inf, Inf, Inf),
  alpha = rep(c(0.10, 0.05, 0.01), 6),
  a = c(0.229, 0.220, 0.209, 0.203, 0.185, 0.136, 0.185, 0.169, 0.123,
        0.169, 0.165, 0.093, 0.170, 0.155, 0.089, 0.166, 0.157, 0.085),
  b = c(-0.073, -0.020, 0.003, -0.083, 0.001, 0.225, -0.081, -0.028, 0.195,
        -0.088, -0.083, 0.303, -0.130, -0.059, 0.310, -0.130, -0.083, 0.322)
)

#' Stephens-type correction constants
#'
#' @param p Norm index. Supported values are 1, 1.5, 2, 3, 4, and Inf.
#' @param alpha Supported levels are 0.10, 0.05, and 0.01.
#' @return A list with entries `a` and `b`.
stephens_correction <- function(p, alpha) {
  idx <- which(stephens_table$p == p & abs(stephens_table$alpha - alpha) < 1e-12)
  if (length(idx) != 1L) {
    stop("supported p values are 1, 1.5, 2, 3, 4, Inf and alpha values are 0.10, 0.05, 0.01", call. = FALSE)
  }
  list(a = stephens_table$a[idx], b = stephens_table$b[idx])
}

#' Stephens-type finite-sample critical value
stephens_critical_value <- function(n, p, alpha) {
  if (n <= 0) stop("n must be positive", call. = FALSE)
  c <- stephens_correction(p, alpha)
  lp_isf(alpha, p = p) / (sqrt(n) + c$a + c$b / sqrt(n))
}

#' Test rejection using the Stephens-type correction
stephens_reject <- function(statistic, n, p, alpha) {
  statistic > stephens_critical_value(n, p, alpha)
}
