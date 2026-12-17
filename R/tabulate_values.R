#' Count observations in a support cell
#'
#' @param k Index of the support point in `values`.
#' @param values Support points. May be a vector for one common variable or a
#'   matrix/data frame for one or more common variables.
#' @param Xc0 Observed common variables.
#' @param dimXc Number of common variables.
#'
#' @return Integer count of observations in cell `k`.
tabulate_values <- function(k, values, Xc0, dimXc) {
  if (length(dimXc) != 1L || is.na(dimXc) || dimXc < 1L) {
    stop("tabulate_values: 'dimXc' must be a positive integer.")
  }
  dimXc <- as.integer(dimXc)
  Xc0 <- if (dimXc == 1L) matrix(Xc0, ncol = 1L) else as.matrix(Xc0)
  if (ncol(Xc0) != dimXc) {
    stop("tabulate_values: ncol(Xc0) must equal dimXc.")
  }
  values_mat <- if (dimXc == 1L) matrix(values, ncol = 1L) else as.matrix(values)
  if (k < 1L || k > nrow(values_mat)) {
    stop("tabulate_values: 'k' is outside the support index range.")
  }
  val <- values_mat[k, , drop = FALSE]
  sel <- rep(TRUE, nrow(Xc0))
  for (ddd in seq_len(dimXc)) {
    sel <- sel & (Xc0[, ddd] == val[1L, ddd])
  }
  sum(sel, na.rm = TRUE)
}
