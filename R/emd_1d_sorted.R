#' One-dimensional earth mover distance for sorted supports
#'
#' Internal transport kernel for empirical one-dimensional distributions. The
#' support vectors need not be pre-sorted: callers in this package typically
#' sort them together with their weights before calling this routine.
#'
#' @param u_weights,v_weights Non-negative masses attached to `u` and `v`.
#'   Total mass must agree up to numerical tolerance.
#' @param u,v Numeric support vectors.
#' @param metric One of `"sqeuclidean"`, `"euclidean"`, `"cityblock"`, or
#'   `"minkowski"`.
#' @param p Power for the Minkowski cost.
#' @return A list with transported masses `G`, zero-based source/target indices
#'   `indices`, and total transport `cost`.
emd_1d_sorted <- function(u_weights, v_weights, u, v,
                          metric = "sqeuclidean", p = 2.0) {
  u_weights <- as.numeric(u_weights)
  v_weights <- as.numeric(v_weights)
  u <- as.numeric(u)
  v <- as.numeric(v)

  if (length(u_weights) != length(u) || length(v_weights) != length(v)) {
    stop("emd_1d_sorted: lengths of weights and corresponding points must agree.")
  }
  if (!length(u) || !length(v)) stop("emd_1d_sorted: supports must be non-empty.")
  if (any(!is.finite(u_weights)) || any(!is.finite(v_weights)) ||
      any(u_weights < 0) || any(v_weights < 0)) {
    stop("emd_1d_sorted: weights must be finite and non-negative.")
  }
  if (any(!is.finite(u)) || any(!is.finite(v))) {
    stop("emd_1d_sorted: support points must be finite.")
  }
  total_u <- sum(u_weights)
  total_v <- sum(v_weights)
  tol <- 100 * .Machine$double.eps * max(1, total_u, total_v)
  if (total_u <= 0 || total_v <= 0 || abs(total_u - total_v) > tol) {
    stop("emd_1d_sorted: source and target weights must have the same positive total mass.")
  }
  if (!metric %in% c("sqeuclidean", "cityblock", "euclidean", "minkowski")) {
    stop("emd_1d_sorted: unsupported metric.")
  }
  if (!is.finite(p) || p <= 0) stop("emd_1d_sorted: p must be positive.")

  # Remove zero-mass atoms. This avoids zero-progress iterations while leaving
  # the transport problem unchanged.
  keep_u <- u_weights > 0
  keep_v <- v_weights > 0
  u_weights <- u_weights[keep_u]; u <- u[keep_u]
  v_weights <- v_weights[keep_v]; v <- v[keep_v]

  cost <- 0.0
  n <- length(u_weights)
  m <- length(v_weights)
  i <- 1L
  j <- 1L
  w_i <- u_weights[i]
  w_j <- v_weights[j]
  G <- numeric(n + m - 1L)
  indices <- matrix(0L, nrow = n + m - 1L, ncol = 2L)
  cur_idx <- 1L

  repeat {
    if (metric == "sqeuclidean") {
      m_ij <- (u[i] - v[j])^2
    } else if (metric %in% c("cityblock", "euclidean")) {
      m_ij <- abs(u[i] - v[j])
    } else {
      m_ij <- abs(u[i] - v[j])^p
    }

    mass <- min(w_i, w_j)
    cost <- cost + m_ij * mass
    G[cur_idx] <- mass
    # Preserve the historical zero-based indexing of this helper.
    indices[cur_idx, ] <- c(i - 1L, j - 1L)
    w_i <- w_i - mass
    w_j <- w_j - mass

    if (w_i <= tol) {
      i <- i + 1L
      if (i > n) break
      w_i <- u_weights[i]
    }
    if (w_j <= tol) {
      j <- j + 1L
      if (j > m) break
      w_j <- v_weights[j]
    }
    cur_idx <- cur_idx + 1L
  }

  list(G = G[seq_len(cur_idx)],
       indices = indices[seq_len(cur_idx), , drop = FALSE],
       cost = cost)
}
