# An independent (non-merge) oracle: integrate over the union of breakpoints.
rcb_test_oracle <- function(u, wu, v, wv, antitone = FALSE) {
  a <- order(u); b <- order(v, decreasing = antitone)
  u <- u[a]; v <- v[b]; wu <- wu[a]; wv <- wv[b]
  cu <- cumsum(wu/sum(wu)); cv <- cumsum(wv/sum(wv))
  cu[length(cu)] <- 1; cv[length(cv)] <- 1
  cuts <- sort(unique(c(0, cu, cv, 1)))
  mid <- (head(cuts,-1) + tail(cuts,-1))/2
  sum(diff(cuts) * u[vapply(mid, function(t) which(cu >= t)[1L], integer(1))] *
                    v[vapply(mid, function(t) which(cv >= t)[1L], integer(1))])
}

test_that("weighted L-statistic matches an independent step-quantile oracle", {
  f <- RegCombinBLP:::rcb_weighted_L_statistic
  expect_equal(f(c(0,1),c(9,1),c(0,1),c(9,1)), .1)
  expect_equal(f(c(0,1),c(1,1),c(0,1),c(1,1)), .5)
  expect_equal(f(c(0,1),c(9,1),c(0,1),c(9,1),TRUE), 0)
  expect_equal(f(c(3,9),c(1,0),c(2,7),c(1,0)), 6)
  expect_error(f(1,0,2,1), "positive finite mass")
  set.seed(291)
  for (i in seq_len(100)) {
    u <- sample(-4:5, sample(2:20,1), replace=TRUE)
    v <- sample(-5:7, sample(2:24,1), replace=TRUE)
    wu <- runif(length(u)); wv <- runif(length(v))
    for (a in c(FALSE,TRUE)) {
      target <- rcb_test_oracle(u,wu,v,wv,a)
      expect_equal(f(u,wu,v,wv,a),target,tolerance=1e-12)
      expect_equal(f(u,wu*3,v,wv*11,a),target,tolerance=1e-12)
      ix <- rev(seq_along(u)); iy <- rev(seq_along(v))
      expect_equal(f(u[ix],wu[ix],v[iy],wv[iy],a),target,tolerance=1e-12)
    }
  }
})

test_that("weighted direct point estimates match the analytical endpoints", {
  d <- data.frame(P=c(0,1,3,2,4,5),Y=c(0,1,0,1,0,1),
                  W=c(0,0,0,1,1,1),wt=c(1,2,3,2,1,4))
  fit <- function(d,wx,wy) regCombin_BLP(d[c("Y","W")],d[c("P","W")],
    "Y","P",w_var="W",w_x=wx,w_y=wy,direct=TRUE,min_cell_size=1,
    pt_est=TRUE)
  a <- fit(d,d$wt,d$wt)
  expect_equal(as.numeric(a$pt),c(0,2/9),tolerance=1e-12)
  expect_null(a$ci); expect_null(a$influence); expect_null(a$sig)
  expect_equal(fit(d,d$wt*3,d$wt*11)$pt,a$pt,tolerance=1e-12)
  dup <- d[rep(seq_len(nrow(d)),d$wt),]
  expect_equal(fit(dup,NULL,NULL)$pt,a$pt,tolerance=1e-12)
})

test_that("reserved comparison flag cannot activate a removed estimator", {
  d <- data.frame(Y=1:6,P=1:6,W=rep(0:1,each=3))
  expect_error(regCombin_BLP(d,d,"Y","P",DP=TRUE,pt_est=TRUE), "must be FALSE")
  expect_error(regCombin_BLP(d,d,"Y","P",w_var="W",DP=TRUE,
                             direct=TRUE,pt_est=TRUE), "must be FALSE")
})
