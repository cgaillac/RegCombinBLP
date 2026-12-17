test_that("point-estimate mode returns without inference objects", {
  set.seed(42)
  Rdata <- data.frame(Xo = rnorm(80))
  Ldata <- data.frame(Y = rnorm(90))
  fit <- regCombin_BLP(Ldata, Rdata, out_var = "Y", nc_var = "Xo",
                       pt_est = TRUE)
  expect_true(is.matrix(fit$pt))
  expect_null(fit$ci)
  expect_null(fit$influence)
})

test_that("input validation catches missing variables and bad weights", {
  Rdata <- data.frame(Xo = rnorm(20))
  Ldata <- data.frame(Y = rnorm(20))
  expect_error(regCombin_BLP(Ldata, Rdata, "missing", "Xo", pt_est = TRUE),
               "missing from Ldata")
  expect_error(regCombin_BLP(Ldata, Rdata, "Y", "Xo", w_x = rep(1, 3), pt_est = TRUE),
               "corresponding sample length")
})
