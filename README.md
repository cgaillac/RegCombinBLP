# RegCombinBLP

Best linear prediction with combined, unlinked data, following D'Haultfoeuille,
Gaillac and Maurel, [Linear Regressions with Combined Data](https://doi.org/10.48550/arXiv.2412.04816).
The outcome and outside regressors are observed in different samples. Common
regressors enter the target projection; auxiliary common variables can tighten
the bounds without entering that projection.

## Installation

```r
# From the public repository (after the release is published):
remotes::install_github("cgaillac/RegCombinBLP")
# From a locally extracted source directory, alternatively:
# install.packages("/path/to/RegCombinBLP", repos = NULL, type = "source")
library(RegCombinBLP)
```

## Example: two separate samples

```r
set.seed(42)
n <- 600
cx <- rnorm(n); cy <- rnorm(n)
wx <- runif(n); wy <- runif(n)
Ldata <- data.frame(Y = 2*cy + 5*wy + rnorm(n), C = cy, W = wy)
Rdata <- data.frame(P = cx + 5*wx + rnorm(n), C = cx, W = wx)
fit <- regCombin_BLP(Ldata, Rdata, out_var = "Y", nc_var = "P",
                    c_var = "C", w_var = "W", discrete = TRUE,
                    exact = 2, pt_est = TRUE)
fit$pt
```

For finite-support common variables, use `direct = TRUE`. The following
small matched-data masking example has exact empirical bounds `[0, 2/9]`:

```r
d <- data.frame(P = c(0,1,3,2,4,5), Y = c(0,1,0,1,0,1),
                W = c(0,0,0,1,1,1), wt = c(1,2,3,2,1,4))
fit <- regCombin_BLP(d[c("Y","W")], d[c("P","W")], "Y", "P",
                    w_var = "W", w_x = d$wt, w_y = d$wt,
                    direct = TRUE, min_cell_size = 1, pt_est = TRUE)
fit$pt
```

`w_x` and `w_y` refer to the regressor and outcome samples, respectively.
`pt` contains the endpoints; `ci` and `influence` are returned when available
and are `NULL` in point-only mode. See `?regCombin_BLP` and the vignette.

## Version 0.2.8

This version corrects the conditional weighted point-estimate calculation in
`direct = TRUE`. It leaves the original Eq. (7) and Eq. (6) estimator paths
and their EMD implementation unchanged. The reserved argument `DP` must be
`FALSE`. See [NEWS.md](NEWS.md).

**Limitations of direct mode:** weighted influence-function inference is not
validated; use `pt_est = TRUE` with nonuniform weights. The original small-cell
cutoff sets the contribution of excluded cells to zero; this is not in general
an exact full-sample bound. Use `min_cell_size = 1` for exact empirical checks,
when both samples have compatible positive-mass support and common cell
probabilities. The existing pooling convention is not an exact empirical
common-target reweighting when those probabilities differ.

License: GPL-3 (as declared in the November 2026 source candidate).
