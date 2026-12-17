#' Create support points for common variables
#'
#' Construct the Cartesian product of the observed marginal supports of the
#' variables used to define common-variable cells.  The implementation works
#' for any positive number of common variables; older versions were hard-coded
#' only up to dimension 10.
#'
#' @param dimX Integer number of common variables.
#' @param c_var Character vector naming the common variables in `Rdata`.
#' @param Rdata Data frame or matrix containing the named variables.
#'
#' @return For `dimX = 1`, a sorted vector of observed support values.  For
#'   `dimX > 1`, a data frame with one row per Cartesian-product support point
#'   and one column per common variable.
create_values <- function(dimX, c_var, Rdata) {
  if (length(dimX) != 1L || is.na(dimX) || dimX < 1 || dimX != as.integer(dimX)) {
    stop("create_values: 'dimX' must be a positive integer.")
  }
  dimX <- as.integer(dimX)
  if (length(c_var) != dimX) {
    stop("create_values: length(c_var) must equal dimX.")
  }
  if (is.null(colnames(Rdata))) {
    stop("create_values: Rdata must have column names.")
  }
  missing_vars <- setdiff(c_var, colnames(Rdata))
  if (length(missing_vars) > 0L) {
    stop("create_values: variables not found in Rdata: ", paste(missing_vars, collapse = ", "))
  }

  supports <- lapply(c_var, function(v) sort(unique(Rdata[, v])))
  names(supports) <- c_var

  if (dimX == 1L) {
    return(supports[[1L]])
  }

  out <- do.call(expand.grid, c(supports, KEEP.OUT.ATTRS = FALSE,
                                stringsAsFactors = FALSE))
  colnames(out) <- c_var
  out
}
