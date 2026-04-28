test_that("uniform statistics agree with R ks.test for KS endpoint", {
  set.seed(1)
  x <- sort(runif(40))
  ours <- lp_statistic_uniform(x, p = Inf)
  base <- as.numeric(stats::ks.test(x, "punif")$statistic)
  expect_equal(ours, base, tolerance = 1e-12)
})

test_that("Lp statistic is monotone in p", {
  u <- c(0.02, 0.10, 0.28, 0.55, 0.92)
  expect_gte(lp_statistic_uniform(u, p = 1), lp_statistic_uniform(u, p = 2))
  expect_gte(lp_statistic_uniform(u, p = 2), lp_statistic_uniform(u, p = Inf))
})

test_that("asymptotic cdf values lie in the unit interval", {
  expect_true(lp_cdf(1.2, p = 2) >= 0 && lp_cdf(1.2, p = 2) <= 1)
  expect_true(lp_sf(1.2, p = 2) >= 0 && lp_sf(1.2, p = 2) <= 1)
})

test_that("reflection survival agrees with spectral survival in overlap region", {
  sf_ref <- lp_sf_reflection(1.5, p = 2, tol = 1e-7, k_max = 12)
  sf_spec <- lp_sf(1.5, p = 2, tol = 1e-7, max_terms = 80, method = "spectral")
  expect_equal(sf_ref, sf_spec, tolerance = 1e-4)
})

test_that("Stephens corrections are available on the standard grid", {
  c <- stephens_correction(2, 0.05)
  expect_equal(c$a, 0.169, tolerance = 1e-12)
  expect_equal(c$b, -0.028, tolerance = 1e-12)
})
