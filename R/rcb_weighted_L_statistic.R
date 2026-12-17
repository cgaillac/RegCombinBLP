# Internal exact weighted empirical quantile-product integral.
# Merge the cumulative-mass breakpoints; no interpolation and no EMD subtraction.
# The caller uses the existing signed-residual convention for the lower bound.
rcb_weighted_L_statistic <- function(u, wu, v, wv, antitone = FALSE) {
  u <- as.numeric(u); v <- as.numeric(v)
  wu <- as.numeric(wu); wv <- as.numeric(wv)
  if (length(u) != length(wu) || length(v) != length(wv) ||
      any(!is.finite(c(u, v, wu, wv))) || any(c(wu, wv) < 0))
    stop("Invalid values or weights in conditional L-statistic.")
  keep_u <- wu > 0; keep_v <- wv > 0
  u <- u[keep_u]; wu <- wu[keep_u]
  v <- v[keep_v]; wv <- wv[keep_v]
  su <- sum(wu); sv <- sum(wv)
  if (!is.finite(su) || !is.finite(sv) || su <= 0 || sv <= 0)
    stop("Conditional L-statistic requires positive finite mass in both samples.")
  ou <- order(u, method = "radix")
  ov <- order(v, decreasing = antitone, method = "radix")
  u <- u[ou]; v <- v[ov]
  cu <- pmin(cumsum(wu[ou] / su), 1)
  cv <- pmin(cumsum(wv[ov] / sv), 1)
  n <- length(u); m <- length(v)
  cu[n] <- 1; cv[m] <- 1
  i <- 1L; j <- 1L; left <- 0; total <- 0
  while (i <= n && j <= m) {
    right <- min(cu[i], cv[j])
    total <- total + (right - left) * u[i] * v[j]
    left <- right
    if (cu[i] == right) i <- i + 1L
    if (cv[j] == right) j <- j + 1L
  }
  total
}
