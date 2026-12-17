#' Subsampling-size rules used inside compute_BLP() for CI construction.
#'
#' @param n sample size.
#' @return the subsampling size.
#'
sampling_rule_blp_main <- function(n) {
  1.5 * (0.4 * n - 0.2 * max(n - 5, 0) - 0.1 * max(n - 1000, 0) -
           0.1 * (1 - log(4000) / log(n)) * max(n - 4000, 0))
}

sampling_rule_blp_others <- function(n) {
  0.5 * (0.5 * n - 0.3 * max(n - 5, 0) - 0.1 * max(n - 1000, 0) -
           0.1 * (1 - log(4000) / log(n)) * max(n - 4000, 0))
}
