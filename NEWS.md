# RegCombinBLP 0.2.8

- Corrected the within-cell point-estimate L-statistic in `direct = TRUE`:
  the weighted empirical quantile-product integral now uses merged cumulative
  masses, rather than unweighted interpolated quantiles on a midpoint grid.
- Point-only direct calls skip the unused influence-function calculation.
- The comparison-bound implementation has been removed. `DP = FALSE` is
  retained in its original argument position for backward compatibility;
  requesting another value raises an explicit error.
- The original Eq. (7), Eq. (6), EMD, pooling and minimum-cell-size policies
  are unchanged. Weighted direct-cell inference is not validated and issues
  a warning; `pt_est = TRUE` is recommended for weighted direct calls.
- Added regression tests for the weighted empirical integral and direct-cell
  point estimates. Updated the help to match the existing function signature.

This is a release candidate until the R tests and paper replication are run.
