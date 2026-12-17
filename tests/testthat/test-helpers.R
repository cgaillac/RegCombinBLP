test_that("create_values works beyond the former dimension cap", {
  d <- as.data.frame(matrix(rep(c(0, 1), 12), nrow = 2))
  names(d) <- paste0("x", seq_len(ncol(d)))
  out <- RegCombinBLP:::create_values(ncol(d), names(d), d)
  expect_equal(ncol(out), ncol(d))
  expect_equal(nrow(out), 2^ncol(d))
})

test_that("one-dimensional EMD has zero cost for identical distributions", {
  z <- c(-1, 0, 2)
  w <- c(0.2, 0.3, 0.5)
  out <- RegCombinBLP:::emd_1d_sorted(w, w, z, z)
  expect_equal(out$cost, 0, tolerance = 1e-12)
})

test_that("critical-value interpolation supports intermediate alpha", {
  z <- RegCombinBLP:::interpolate_critical_value(0.075, 0.9)
  expect_true(is.finite(z))
  expect_gt(z, 0)
})
