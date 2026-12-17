validate_regcombin_inputs <- function(Ldata, Rdata, out_var, nc_var,
                                      c_var = NULL, w_var = NULL,
                                      w_x = NULL, w_y = NULL,
                                      nbCores = 1, alpha = 0.05,
                                      n_resamples = 500) {
  if (!is.data.frame(Ldata) && !is.matrix(Ldata)) {
    stop("regCombin_BLP: Ldata must be a data.frame or matrix.")
  }
  if (!is.data.frame(Rdata) && !is.matrix(Rdata)) {
    stop("regCombin_BLP: Rdata must be a data.frame or matrix.")
  }
  if (nrow(Ldata) < 2L || nrow(Rdata) < 2L) {
    stop("regCombin_BLP: both samples must contain at least two observations.")
  }
  if (length(out_var) != 1L || !is.character(out_var)) {
    stop("regCombin_BLP: out_var must be one column name.")
  }
  if (!is.character(nc_var) || length(nc_var) < 1L) {
    stop("regCombin_BLP: nc_var must contain at least one column name.")
  }
  c_var <- if (is.null(c_var)) character(0) else c_var
  w_var <- if (is.null(w_var)) character(0) else w_var
  if (!is.character(c_var) || !is.character(w_var)) {
    stop("regCombin_BLP: c_var and w_var must be character vectors or NULL.")
  }

  miss_L <- setdiff(c(out_var, c_var, w_var), colnames(Ldata))
  miss_R <- setdiff(c(nc_var, c_var, w_var), colnames(Rdata))
  if (length(miss_L)) {
    stop("regCombin_BLP: columns missing from Ldata: ", paste(miss_L, collapse = ", "))
  }
  if (length(miss_R)) {
    stop("regCombin_BLP: columns missing from Rdata: ", paste(miss_R, collapse = ", "))
  }
  if (anyDuplicated(c(nc_var, c_var, w_var))) {
    stop("regCombin_BLP: nc_var, c_var and w_var must refer to distinct variables.")
  }

  check_weights <- function(w, n, nm) {
    if (is.null(w)) return(invisible(NULL))
    if (!is.numeric(w) || length(w) != n || any(!is.finite(w)) || any(w < 0)) {
      stop("regCombin_BLP: ", nm, " must be a finite non-negative numeric vector of the corresponding sample length.")
    }
    if (sum(w) <= 0) stop("regCombin_BLP: ", nm, " must have positive total weight.")
  }
  check_weights(w_x, nrow(Rdata), "w_x")
  check_weights(w_y, nrow(Ldata), "w_y")

  if (length(nbCores) != 1L || !is.finite(nbCores) || nbCores < 1 || nbCores != as.integer(nbCores)) {
    stop("regCombin_BLP: nbCores must be a positive integer.")
  }
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 0.5) {
    stop("regCombin_BLP: alpha must lie strictly between 0 and 0.5.")
  }
  if (length(n_resamples) != 1L || !is.finite(n_resamples) || n_resamples < 0 || n_resamples != as.integer(n_resamples)) {
    stop("regCombin_BLP: n_resamples must be a non-negative integer.")
  }
  invisible(TRUE)
}
