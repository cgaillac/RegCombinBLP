#' Interpolate the critical value used for two-bound inference
#'
#' Uses the tabulated critical values in the implementation.  Exact table
#' values are returned unchanged; intermediate alpha and correlation values
#' are linearly interpolated and values outside the table are held at the
#' nearest boundary.
#'
#' @param alpha One-sided significance level.
#' @param rho Absolute correlation between lower- and upper-bound influence
#'   functions.
#' @return Numeric critical value.
interpolate_critical_value <- function(alpha, rho) {
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("interpolate_critical_value: alpha must lie strictly between 0 and 1.")
  }
  if (length(rho) != 1L || !is.finite(rho)) {
    stop("interpolate_critical_value: rho must be finite.")
  }
  rho <- min(max(abs(rho), 0), 1)

  alphas <- c(0.01, 0.05, 0.10)
  rhos <- c(0.80, 0.85, 0.90, 0.95, 0.98, 0.99, 1.00)
  z_table <- rbind(
    c(2.33, 2.33, 2.33, 2.34, 2.40, 2.43, 2.58),
    c(1.64, 1.65, 1.65, 1.70, 1.76, 1.81, 1.96),
    c(1.28, 1.29, 1.31, 1.36, 1.44, 1.54, 1.64)
  )

  z_at_alpha <- vapply(seq_along(rhos), function(j) {
    stats::approx(alphas, z_table[, j], xout = alpha, rule = 2)$y
  }, numeric(1L))
  stats::approx(rhos, z_at_alpha, xout = rho, rule = 2)$y
}
