# lp-edf-tests-r

R companion package for bridge-extrema `L_p` empirical-distribution-function tests.
The package implements

\[
T_{n,p} = \{(D_n^+)^p + (D_n^-)^p\}^{1/p},
\]

with `p = Inf` giving the two-sided Kolmogorov-Smirnov statistic and `p = 1`
giving Kuiper's statistic.

Repository: <http://github.com/tomaszkania/lp-edf-tests-r>

The companion Python implementation is kept separately at
<http://github.com/tomaszkania/lp-edf-tests-py>.

## Install

```r
# from a local checkout
install.packages(".", repos = NULL, type = "source")
```

## Quick use

```r
library(ellptest)

set.seed(1)
x <- rnorm(100)
lp_test(x, cdf = pnorm, p = Inf)  # KS endpoint
lp_test(x, cdf = pnorm, p = 2)    # Euclidean aggregation
lp_test(x, cdf = pnorm, p = 1)    # Kuiper endpoint
```

Finite-sample correction constants from the paper are available on the standard grid:

```r
stephens_critical_value(n = 50, p = 2, alpha = 0.05)
```

## Notes

For generic finite `p`, the limiting CDF is evaluated with the spectral
series-integral representation. The survival probability uses the
reflection-principle tail representation automatically for large scaled
statistics. For production use with fitted null distributions, prefer
parametric bootstrap calibration.

The package includes `parametric_bootstrap_lp_test` for fitted nulls, `adaptive_grid_threshold` for calibrated finite-grid p-selection, and weighted statistics for directionally informed alternatives.
