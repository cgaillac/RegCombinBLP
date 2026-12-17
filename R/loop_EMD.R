#' Per-cell L-statistic and cell-probability for the DGM outer bound.
#'
#' For each cell \eqn{k} (a unique value of the discretized common variable
#' \eqn{W}), computes the within-cell L-statistic bounds
#' \eqn{[\underline L_k, \overline L_k]} via the earth-mover distance
#' between the empirical residual distributions of the two samples, and
#' returns the per-cell probability \eqn{\hat p_k}. Downstream,
#' \code{\link{bounds_BLP}} aggregates as
#' \eqn{\hat{\overline b}_d^g = \sum_k \hat p_k \hat L_k / \hat E[\eta_d^2]}.
#'
#' @param k index of the cell to process (row of \code{values}).
#' @param dimXc dimension of the common regressor.
#' @param values matrix of unique cell labels (rows are cells).
#' @param eta_d n_x vector of residualized outside regressor
#'   \eqn{X_{o,d} - E[X_{o,d} | 1, X_{o,-d}, X_c]} on S_2.
#' @param Y n_y vector of the outcome on S_1.
#' @param w_x,w_y sample weights.
#' @param Xc_x0,Xc_y0 discretized common-variable matrices for the two
#'   samples.
#' @param Xnc unused positional argument kept for API compatibility.
#' @param nu_d n_x vector of the residual \eqn{X_{o,d} - W \delta_d} used
#'   inside the L-statistic (S_2).
#' @param nu_y n_y vector of the residual \eqn{Y - W \delta_Y} (S_1).
#' @param dataset if 1, force S_1-only \eqn{\hat p_k}. Overrides \code{pool}.
#' @param pool if TRUE (default), pool \eqn{\hat p_k} as
#'   \eqn{\lambda \hat p_{k,1} + (1-\lambda)\hat p_{k,2}} using
#'   \code{lambda}. If FALSE, use \eqn{\hat p_{k,1}}.
#' @param lambda \eqn{\lambda = n_1/(n_1+n_2)}. If NULL and pool = TRUE,
#'   falls back to the simple 50/50 average (backward-compatible default).
#'
#' @return list with \code{[[1]]} = per-cell L-statistic endpoints
#'   \eqn{(\underline L_k, \overline L_k)}; \code{[[2]]} = per-cell
#'   probability \eqn{\hat p_k}.
#'
#' @seealso \code{\link{bounds_BLP}}, \code{\link{emd_1d_sorted}}.
#' @keywords internal
loop_EMD <- function(k, dimXc, values, eta_d, Y,
                     w_x, w_y, Xc_x0, Xc_y0,
                     Xnc, nu_d, nu_y,
                     dataset = 0,
                     pool = TRUE, lambda = NULL) {
  # =========================================================================
  # loop_EMD -- per-cell L-statistic + cell-probability computation
  # For each cell k (defined by a unique value of the discretized common
  # variable W), this function:
  #   1. selects observations from S_2 (aux) and S_1 (main) in cell k;
  #   2. computes the within-cell L-statistic bounds (upper and lower) via
  #      the earth-mover's distance between empirical residual distributions;
  #   3. returns the per-cell probability estimate p_hat_k.
  # The returned p_hat_k is used downstream to aggregate:
  #   b_hat_d^g = sum_k p_hat_k * L_hat_k / E_hat[eta_d^2]
  # so its choice IS part of the point estimate.
  # `pool` and `lambda` control which sample supplies p_hat_k:
  #                             matching Section 4.1.2 of D-G-M.
  #                             falls back to the simple 50/50 average
  #                             `(P_hat_{k,1} + P_hat_{k,2}) / 2` -- backward
  #                             compatible with the older code path.
  #                             This matches the natural non-pooled variant
  #                             where E[WW'] is also estimated on S_1 only.
  # `dataset = 1` is preserved for backward compatibility: it forces the
  # S_1-only p_hat_k, overriding `pool = TRUE`. In future callers, prefer
  # setting `pool = FALSE` directly.
  # =========================================================================

  boundsxc = matrix(NA, 1, 2)

  if (dimXc == 1) {
    val = values[k, ]
    sel_x = (Xc_x0 == val)
    sel_y = (Xc_y0 == val)
  } else {
    val = t(as.matrix(values[k, ]))
    sel_x = matrix(1, dim(Xc_x0)[1], 1)
    sel_y = matrix(1, dim(Xc_y0)[1], 1)
    for (ddd in 1:dimXc) {
      sel_x = sel_x & (Xc_x0[, ddd] == val[ddd])
      sel_y = sel_y & (Xc_y0[, ddd] == val[ddd])
    }
    sel_x = matrix(sel_x, dim(Xc_x0)[1], 1)
    sel_y = matrix(sel_y, dim(Xc_y0)[1], 1)
  }

  nu_d0 = nu_d[sel_x]
  nu_y0 = nu_y[sel_y]

  prob <- NA

  n_x = sum(sel_x)
  n_y = sum(sel_y)

  cell_mass_x <- sum(w_x[sel_x])
  cell_mass_y <- sum(w_y[sel_y])

  if (n_x > 1 & n_y > 1 && cell_mass_x > 0 && cell_mass_y > 0) {

    # ----- L-statistic upper endpoint (comonotone coupling) -----
    Umat = cbind(nu_d0, w_x[sel_x] / cell_mass_x)
    Utilde_p = Umat[order(Umat[, 1], decreasing = FALSE), ]

    y_c_mat = cbind(nu_y0, w_y[sel_y] / cell_mass_y)
    Ytilde = y_c_mat[order(y_c_mat[, 1], decreasing = FALSE), ]

    value = emd_1d_sorted(Utilde_p[, 2], Ytilde[, 2],
                          Utilde_p[, 1], Ytilde[, 1],
                          metric = 'sqeuclidean', p = 2.0)
    boundsxc[1, 2] = 0.5 * (sum(Utilde_p[, 2] * Utilde_p[, 1]^2) +
                            sum(Ytilde[, 2]   * Ytilde[, 1]^2) -
                            value$cost)

    # ----- L-statistic lower endpoint (anti-comonotone coupling) -----
    Umat = cbind(-nu_d0, w_x[sel_x] / cell_mass_x)
    Utilde_m = Umat[order(Umat[, 1], decreasing = FALSE), ]

    value = emd_1d_sorted(Utilde_m[, 2], Ytilde[, 2],
                          Utilde_m[, 1], Ytilde[, 1],
                          metric = 'sqeuclidean', p = 2.0)
    boundsxc[1, 1] = 0.5 * (sum(Utilde_m[, 2] * Utilde_m[, 1]^2) +
                            sum(Ytilde[, 2]   * Ytilde[, 1]^2) -
                            value$cost)

    # ---------------------------------------------------------------------
    # ---------------------------------------------------------------------
    s1_wt <- sum(w_y[sel_y])   # weighted mass in S_1 (main) cell k
    s2_wt <- sum(w_x[sel_x])   # weighted mass in S_2 (aux)  cell k

    if (dataset == 1) {
      # Legacy path: S_1-only, overrides `pool`.
      prob <- s1_wt
    } else if (isTRUE(pool)) {
      # Pooled per Section 4.1.2: lambda * P_1 + (1-lambda) * P_2.
      # If `lambda` was not passed, fall back to the 50/50 average
      # (previous code behavior; equals lambda-pooled when lambda = 0.5).
      if (is.null(lambda)) {
        prob <- (s1_wt + s2_wt) / 2
      } else {
        prob <- lambda * s1_wt + (1 - lambda) * s2_wt
      }
    } else {
      # Non-pooled S_1-only. Consistent with pool = FALSE convention in
      # the calling regCombin_BLP (S_1-only Gram and psi_2_2, psi_8 dropped).
      prob <- s1_wt
    }
  }

  output = vector("list")
  output[[1]] <- boundsxc
  output[[2]] <- prob

  return(output)
}
