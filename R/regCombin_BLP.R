# Diagnostic-only partition rule: fixed linear indices and fixed K-means centres.
# Acts on the original W columns. Does not touch the transport or the IF.
rcb_eq6_fixed_g_assign <- function(Xcurr, spec) {
  W <- as.matrix(Xcurr)
  if (!is.list(spec) || is.null(spec$coef_y) || is.null(spec$coef_d) ||
      is.null(spec$centers)) stop("Invalid fixed-g reference specification")
  Z <- cbind(`(Intercept)`=1, W)
  by <- as.numeric(spec$coef_y)
  bd <- as.numeric(spec$coef_d)
  if (length(by) != ncol(Z) || length(bd) != ncol(Z) ||
      any(!is.finite(c(by, bd)))) stop("Fixed-g reference index dimension mismatch")
  indices <- cbind(as.numeric(Z %*% by), as.numeric(Z %*% bd))
  centers <- as.matrix(spec$centers)
  if (ncol(centers) != 2L || any(!is.finite(centers)) ||
      nrow(centers) < 1L) stop("Invalid reference K-means centres")
  dist2 <- vapply(seq_len(nrow(centers)), function(k)
    rowSums((indices - matrix(centers[k,],nrow(indices),2L,byrow=TRUE))^2),
    numeric(nrow(indices)))
  if (is.null(dim(dist2))) dist2 <- matrix(dist2,ncol=1L)
  max.col(-dist2, ties.method="first")
}

# ============================================================================
# regCombin_BLP.R -- variance/influence function computation
# Influence-function terms follow Appendix B of the paper ("Asymptotic variance
# with common variables"). The 11 psi-terms for the outer bound b_d^g are:
#   psi_1     -- delta_Y' * (W^{(2)} nu_d - E[W^{(2)} T_{-1}'] E[T_{-1}T_{-1}']^{-1} T_{-1} eta_d)
#   psi_2_1   -- delta_d' * (W^{(1)} W^{(1)T} - E[W^{(1)} W^{(1)T}]) * delta_Y     (from S_1)
#   psi_2_2   -- delta_d' * (W^{(2)} W^{(2)T} - E[W^{(2)} W^{(2)T}]) * delta_Y     (from S_2)
#   psi_3     -- delta_d' * W^{(1)} * nu_Y                                          (from S_1)
#   psi_4     -- cross OLS x L-statistic term (S_2)
#   psi_5     -- within-cell L-statistic on nu_d (S_2)
#   psi_6     -- cross OLS x L-statistic term (S_1)
#   psi_7     -- within-cell L-statistic on nu_Y (S_1)
#   psi_8     -- multinomial cell-probability term (S_2), discrete W only
#   psi_9     -- multinomial cell-probability term (S_1), discrete W only
#   psi_10    -- denominator normalization
# The lambda / (1-lambda) factors on psi_{2,1}, psi_{2,2}, psi_8, psi_9 come from the
# fact that these terms are estimated using both samples pooled with weights (lambda, 1-lambda).
# Variance:
#   V_d^g = [ lambda * V(psi_x) + (1-lambda) * V(psi_y) ] / (E[eta_d^2])^2
# ----------------------------------------------------------------------------
# DIRECT-CELL MODE (via `direct = TRUE`)
# ----------------------------------------------------------------------------
# When called with `direct = TRUE`, the function uses the simplified 6-term
# formula from Appendix B p.44:
#       + ((1-lambda) / E[eta_d^2]^2) V(psi_7 + lambda*psi_9)
# Requires: c_var non-NULL and finitely supported (natural W-cells). Uses each
# unique value of c_var as its own cell. Skips OLS decomposition of Y and
# eta_d on W. All OLS-related terms (psi_1, psi_{2,1}, psi_{2,2}, psi_3,
# psi_4, psi_6) drop out.
# In direct mode, the output structure (pt, ci, influence) is the same as in
# the default mode, so downstream code (cluster-robust reweighting, TSTSLS
# test) works unchanged.
# Note: The Gram matrix E[WW']^{-1} is estimated using the pooled sample,
# per Section 4.1.2 of the paper ("E[WW'] and p_k are computed on the two samples").
# ============================================================================

# full: compute the full statistic, not considering the possibility of equal sample sizes

# =============================================================================
# Helper: regCombin_BLP_direct_impl
# Direct-cell estimator (simplified 6-term formula from Appendix B p.44).
# Called from regCombin_BLP() when direct = TRUE.
# Uses natural W-cells (each unique value of c_var is a cell) and the
# within-cell L-statistic on Y and eta_d directly, without OLS decomposition
# on W. Output structure matches regCombin_BLP for fields the application
# uses: pt, ci, influence (with lambda, psi_x, psi_y, w_x, w_y, denom, sig).
# =============================================================================
regCombin_BLP_direct_impl <- function(Ldata, Rdata,
                                       out_var, nc_var, c_var,
                                       w_var = NULL,
                                       w_x = NULL, w_y = NULL,
                                       alpha = 0.05,
                                       min_cell_size = NULL,
                                       dataset = 0,
                                       pool = TRUE,
                                       pt_est = FALSE) {
  
  # -------------------------------------------------------------------------
  # Variable roles:
  #   nc_var : outside regressors X_o (used in T_1 / T_{-1})
  #   c_var  : common regressors X_c (used in T_{-1} for the linear projection)
  #   w_var  : auxiliary common variables W_a (used ONLY as cell labels, NOT
  #            in the projection). The natural W-cells are formed from the
  #            concatenation W = (X_c, W_a).
  # min_cell_size : minimum obs per cell in either sample. Default rule:
  # (stricter at small n or large K, relaxes to floor of 5 as n grows).
  # -------------------------------------------------------------------------
  Y   <- as.matrix(Ldata[, out_var, drop = FALSE])
  n_y <- nrow(Y)
  
  Xnc <- as.matrix(Rdata[, nc_var, drop = FALSE])
  n_x <- nrow(Xnc)
  p   <- ncol(Xnc)
  
  # Common regressors X_c: enter T_{-1} AND cells
  Xc_y <- if (!is.null(c_var)) as.matrix(Ldata[, c_var, drop = FALSE]) else NULL
  Xc_x <- if (!is.null(c_var)) as.matrix(Rdata[, c_var, drop = FALSE]) else NULL
  
  # Auxiliary variables W_a: enter cells only, NOT T_{-1}
  Wa_y <- if (!is.null(w_var)) as.matrix(Ldata[, w_var, drop = FALSE]) else NULL
  Wa_x <- if (!is.null(w_var)) as.matrix(Rdata[, w_var, drop = FALSE]) else NULL
  
  # Full W = (X_c, W_a) for cell formation (either can be NULL)
  W_y <- cbind(Xc_y, Wa_y)
  W_x <- cbind(Xc_x, Wa_x)
  
  if (is.null(w_x)) w_x <- rep(1 / n_x, n_x)
  if (is.null(w_y)) w_y <- rep(1 / n_y, n_y)
  w_x <- as.numeric(w_x); w_y <- as.numeric(w_y)
  w_x <- w_x / sum(w_x);  w_y <- w_y / sum(w_y)
  
  lambda <- n_y / (n_x + n_y)
  
  # Natural W-cells: encode multi-column W as a single key
  W_str_x <- do.call(paste, c(as.data.frame(W_x), sep = "|"))
  W_str_y <- do.call(paste, c(as.data.frame(W_y), sep = "|"))
  unique_W <- sort(unique(c(W_str_x, W_str_y)))
  K <- length(unique_W)
  cell_x <- match(W_str_x, unique_W)
  cell_y <- match(W_str_y, unique_W)
  
  # Auto rule for min_cell_size when not user-specified:
  # Stricter at small n or large K (small avg obs per cell), floor of 5.
  if (is.null(min_cell_size)) {
    n_avg <- min(n_x, n_y) / K
    min_cell_size <- as.integer(max(5, ceiling(30 / sqrt(n_avg))))
  }
  min_cell_size <- as.integer(min_cell_size)
  
  # Per-sample and pooled cell probabilities
  p_k_x_full <- numeric(K); p_k_y_full <- numeric(K)
  for (k in 1:K) {
    p_k_x_full[k] <- sum(w_x[cell_x == k])
    p_k_y_full[k] <- sum(w_y[cell_y == k])
  }
  if (isTRUE(pool)) {
    # Pooled cell probability per Section 4.1.2 of the paper.
    p_k <- lambda * p_k_y_full + (1 - lambda) * p_k_x_full
  } else {
    # Non-pooled: use S_1 (main sample) cell probability only.
    # This changes the point estimate: b_d^g = sum_k p_k_y_full * L_k / E[eta_d^2].
    p_k <- p_k_y_full
  }
  
  bounds        <- matrix(NA, p, 2)
  ci            <- matrix(NA, p, 2)
  sig_out       <- matrix(NA, p, 2)
  influence_lst <- vector("list", 2 * p)
  
  for (d in 1:p) {
    
    T_1_x <- Xnc[, d]
    
    # T_{-1} = intercept + other outside regressors + common regressors X_c
    # (does NOT include W_a, per Appendix B setup)
    T_minus_parts <- list(matrix(1, n_x, 1))
    if (p > 1) {
      T_minus_parts[[length(T_minus_parts) + 1]] <- Xnc[, -d, drop = FALSE]
    }
    if (!is.null(Xc_x)) {
      T_minus_parts[[length(T_minus_parts) + 1]] <- Xc_x
    }
    T_minus <- do.call(cbind, T_minus_parts)
    XtWX      <- t(T_minus) %*% (T_minus * w_x)
    XtWy      <- t(T_minus) %*% (T_1_x   * w_x)
    XtWX_inv  <- MASS::ginv(XtWX)
    gamma_hat <- XtWX_inv %*% XtWy
    eta_d     <- as.numeric(T_1_x - T_minus %*% gamma_hat)
    E_eta_d2  <- sum(eta_d^2 * w_x)
    denom     <- E_eta_d2
    
    for (j in 1:2) {
      
      ind      <- ifelse(j == 1, -1, 1)
      eta_d_s  <- ind * eta_d
      
      L_k          <- numeric(K)
      psi_2_x      <- numeric(n_x)
      psi_5_x      <- numeric(n_x)
      psi_7_y      <- numeric(n_y)
      E_hk_T_minus <- matrix(0, K, ncol(T_minus))
      
      for (k in 1:K) {
        idx_x_k <- which(cell_x == k)
        idx_y_k <- which(cell_y == k)
        n_xk    <- length(idx_x_k)
        n_yk    <- length(idx_y_k)
        
        if (n_xk < min_cell_size || n_yk < min_cell_size) {
          L_k[k] <- 0
          next
        }
        
        eta_d_k <- eta_d_s[idx_x_k]
        Y_k     <- as.numeric(Y[idx_y_k])
        
        # Exact weighted within-cell L-statistic. The existing sign convention
        # (eta_d_s = ind * eta_d) handles both endpoints.
        if (p_k[k] == 0) next
        L_k[k] <- rcb_weighted_L_statistic(eta_d_k, w_x[idx_x_k],
                                           Y_k, w_y[idx_y_k])
        if (isTRUE(pt_est)) next
        
        # psi_5,i for i in S_2 cell k
        ord_eta    <- order(eta_d_k)
        sorted_eta <- eta_d_k[ord_eta]
        u_lev_eta  <- seq_len(n_xk) / n_xk
        F_inv_at   <- as.numeric(quantile(Y_k, u_lev_eta, type = 4, names = FALSE))
        if (n_xk >= 2) {
          cum_int <- c(0, cumsum(F_inv_at[-1] * diff(sorted_eta)))
        } else {
          cum_int <- 0
        }
        rank_eta <- match(seq_along(eta_d_k), ord_eta)
        psi_5_raw <- as.numeric(cum_int[rank_eta])

        psi_5_x[idx_x_k] <- psi_5_raw - weighted.mean(psi_5_raw, w_x[idx_x_k])
        
        # psi_7,i for i in S_1 cell k
        ord_Y    <- order(Y_k)
        sorted_Y <- Y_k[ord_Y]
        u_lev_Y  <- seq_len(n_yk) / n_yk
        G_inv_at <- as.numeric(quantile(eta_d_k, u_lev_Y, type = 4, names = FALSE))
        if (n_yk >= 2) {
          cum_int_Y <- c(0, cumsum(G_inv_at[-1] * diff(sorted_Y)))
        } else {
          cum_int_Y <- 0
        }
        rank_Y <- match(seq_along(Y_k), ord_Y)
        psi_7_raw <- as.numeric(cum_int_Y[rank_Y])

        psi_7_y[idx_y_k] <- psi_7_raw - weighted.mean(psi_7_raw, w_y[idx_y_k])
        
        # Accumulator for psi_2: h_k(eta_d) T'_{-1}
        h_k_vals <- as.numeric(
          quantile(Y_k, rank_eta / n_xk, type = 4, names = FALSE)
        )
        E_hk_T_minus[k, ] <- as.numeric(
          crossprod(h_k_vals * w_x[idx_x_k],
                    T_minus[idx_x_k, , drop = FALSE])
        )
      }
      
      # Point-only calls need no influence-function calculation.
      if (isTRUE(pt_est)) {
        bounds[d, j] <- ind * sum(p_k * L_k) / denom
        next
      }

      # Assemble psi_2
      p_sum_hk <- matrix(0, 1, ncol(T_minus))
      for (k in 1:K) {
        if (p_k_x_full[k] > 0) {
          p_sum_hk <- p_sum_hk +
            p_k[k] * E_hk_T_minus[k, , drop = FALSE] / p_k_x_full[k]
        }
      }
      coef_psi_2 <- - p_sum_hk %*% XtWX_inv
      psi_2_x    <- as.numeric(T_minus %*% t(coef_psi_2)) * ind * eta_d
      
      # psi_8, psi_9
      L_bar    <- sum(p_k * L_k)
      psi_8_x  <- L_k[cell_x] - L_bar
      psi_9_y  <- L_k[cell_y] - L_bar
      
      # Point estimate
      bar_b_d <- ind * L_bar / denom
      bounds[d, j] <- bar_b_d
      
      # psi_10
      psi_10_x <- - bar_b_d * ind * (eta_d^2 - E_eta_d2)
      
      # Simplified 6-term aggregation (Appendix B p.44).
      # If pool = TRUE (pooled estimators, default):
      # If pool = FALSE (S_1-only estimators of E[WW'] and p_k):
      # - psi_8 drops out (S_2 doesn't contribute to p_k when p_k = p_k_y_full)
      # - psi_9 has coefficient 1 (S_1 contributes 100% to p_k)
      if (isTRUE(pool)) {
        psi_x_full <- psi_2_x + psi_5_x + (1 - lambda) * psi_8_x + psi_10_x
        psi_y_full <- psi_7_y + lambda * psi_9_y
      } else {
        psi_x_full <- psi_2_x + psi_5_x + psi_10_x
        psi_y_full <- psi_7_y + psi_9_y
      }
      
      # Variance and SE
      var_x <- sum(psi_x_full^2 * w_x) - (sum(psi_x_full * w_x))^2
      var_y <- sum(psi_y_full^2 * w_y) - (sum(psi_y_full * w_y))^2
      V_d   <- (lambda * var_x + (1 - lambda) * var_y) / denom^2
      sig   <- sqrt(V_d / (lambda * n_x))
      sig_out[d, j] <- sig
      
      # One-sided asymptotic CI
      z_alpha  <- qnorm(1 - alpha)
      if (j == 1) {
        ci[d, 1] <- bar_b_d - z_alpha * sig
      } else {
        ci[d, 2] <- bar_b_d + z_alpha * sig
      }
      
      influence_lst[[(d - 1) * 2 + j]] <- list(
        lambda = lambda,
        psi_x  = psi_x_full,
        psi_y  = psi_y_full,
        w_x    = w_x,
        w_y    = w_y,
        psi_n  = NULL,
        denom  = denom,
        sig    = sig
      )
    }
  }
  
  # Finalize CI: extend bounds outward with z_alpha * sig
  ci_final <- matrix(NA, p, 2)
  if (!isTRUE(pt_est)) {
    for (d in 1:p) {
      ci_final[d, 1] <- min(ci[d, 1], bounds[d, 1])
      ci_final[d, 2] <- max(ci[d, 2], bounds[d, 2])
    }
  }
  
  list(
    pt        = bounds,
    ci        = if (isTRUE(pt_est)) NULL else ci_final,
    sig       = if (isTRUE(pt_est)) NULL else sig_out,
    influence = if (isTRUE(pt_est)) NULL else influence_lst,
    K         = K,
    p_k       = p_k,
    lambda    = lambda,
    formula   = "direct-cell (simplified 6-term formula, Appendix B p.44)"
  )
}

#' Best linear prediction bounds under data combination
#'
#' Estimate componentwise lower and upper bounds for best linear prediction
#' coefficients when the outcome and some regressors are observed in separate,
#' unlinked samples. Common regressors (`c_var`) enter the linear projection;
#' auxiliary common variables (`w_var`) are used to tighten the bounds without
#' entering the target projection.
#'
#' @param Ldata Outcome-side data. Must contain `out_var` and any `c_var`/`w_var`.
#' @param Rdata Regressor-side data. Must contain `nc_var` and any `c_var`/`w_var`.
#' @param out_var Character scalar naming the outcome in `Ldata`.
#' @param nc_var Character vector naming regressors observed only in `Rdata`.
#' @param c_var Optional character vector of common regressors entering the BLP.
#' @param w_var Optional character vector of auxiliary common variables.
#' @param w_x,w_y Optional non-negative sampling weights for `Rdata` and `Ldata`.
#' @param nbCores Positive integer number of workers used by resampling inference.
#' @param DP Reserved compatibility argument; must be `FALSE`.
#' @param full Legacy option retained for backward compatibility.
#' @param FW Use the crude/Frechet-Wolff-style outer-bound path.
#' @param discrete Use a discrete-cell approximation for common variables.
#' @param pt_est If `TRUE`, return the point estimate without confidence intervals.
#' @param bootstrap If `TRUE` and `ASN = FALSE`, use bootstrap rather than subsampling.
#' @param dK Tuning constant used in the cell-count rule.
#' @param ASN If `TRUE`, use asymptotic-normal inference; otherwise resampling inference.
#' @param unchanged Legacy support-cell filtering switch.
#' @param factor Treat common variables as factors in the relevant discrete paths.
#' @param K_sel Optional user-selected number of cells; zero uses the package rule.
#' @param dataset Legacy sample-reweighting switch used by the paper's code.
#' @param O_only If `TRUE`, report only coefficients on `nc_var`.
#' @param exact Discretization path: legacy natural-cell/standard variants are retained;
#'   the paper's adaptive path uses `exact = 2`.
#' @param direct If `TRUE`, use the direct natural-cell estimator for finite-support W.
#'   Point estimates use weighted empirical quantile products. Weighted direct-cell
#'   inference is not validated; use `pt_est = TRUE` for nonuniform weights.
#' @param min_cell_size Optional minimum cell size for `direct = TRUE`.
#' @param alpha One-sided significance level used for endpoint inference.
#' @param pool If `TRUE`, pool common-variable moments/cell probabilities across samples.
#' @param expo Exponent in the default number-of-cells rule.
#' @param n_resamples Number of bootstrap/subsampling replications when `ASN = FALSE`;
#'   defaults to 500 for backward compatibility. Set to zero to skip inference.
#' @param keep_fixed_g Legacy fixed-partition diagnostic option.
#' @param bound_method Original Eq. (7) or Eq. (6) path.
#' @param cluster_method Optional partition index rule.
#' @param fixed_g_spec,fixed_g_capture Optional Eq. (6) fixed-partition diagnostics.
#' @return A list with `pt` (bound endpoints), `ci` (confidence interval endpoints,
#'   or `NULL` when inference is skipped), and `influence` when available. Direct-cell
#'   mode additionally returns cell and standard-error diagnostics.
#' @export
regCombin_BLP <- function(Ldata,Rdata, 
                          out_var,nc_var,c_var = NULL,w_var =NULL, 
                          w_x = NULL ,w_y= NULL,
                          nbCores=1,
                          DP=FALSE,full=FALSE,FW=FALSE,discrete=FALSE,
                          pt_est=FALSE,bootstrap=FALSE,dK=2.5,
                          ASN=TRUE,unchanged = FALSE,
                          factor=FALSE,K_sel= 0,
                          dataset=0,
                          O_only = FALSE,
                          exact=2,
                          direct = FALSE,
                          min_cell_size = NULL,
                          alpha = 0.05,
                          pool = TRUE,
                          expo = as.numeric(Sys.getenv("REGCOMBIN_K_EXPONENT", "0.15")),
                          n_resamples = 500,
                          keep_fixed_g = FALSE,
                          bound_method = "eq7_original",
                          cluster_method = NULL,
                          fixed_g_spec = NULL, fixed_g_capture = NULL){
  
  if (!identical(DP, FALSE))
    stop("DP is a reserved compatibility argument and must be FALSE.")
  if (!bound_method %in% c("eq7_original", "eq6_g"))
    stop("bound_method must be eq7_original or eq6_g")
  eq6_g <- identical(bound_method, "eq6_g")
  if ((!is.null(fixed_g_spec) || !is.null(fixed_g_capture)) && !eq6_g)
    stop("Fixed-g diagnostic is only available for bound_method='eq6_g'")
  if (!is.null(fixed_g_spec) && !is.null(fixed_g_capture))
    stop("Choose either fixed_g_spec or fixed_g_capture, not both")
  if (!is.null(fixed_g_capture) && !is.environment(fixed_g_capture))
    stop("fixed_g_capture must be an environment")
  # Keep the ORIGINAL Eq.(7) scale indices unchanged:
  #   OLS of |nu_Y| and |nu_d| on W, then K-means of fitted indices.
  # Eq.(6) defaults to the requested MEAN indices W'delta_Y and W'delta_d.
  # The index rule changes g, not the transported variables or fixed-g IF.
  if (is.null(cluster_method))
    cluster_method <- if (eq6_g) "eq6_delta" else "eq7"
  if (!is.character(cluster_method) || length(cluster_method) != 1L ||
      is.na(cluster_method) || !cluster_method %in% c("eq7", "eq6_delta"))
    stop("cluster_method must be 'eq7' (original) or 'eq6_delta' (level indices); legacy 'eq6' is disabled")
  if (identical(cluster_method,"eq6_delta") &&
      !(identical(as.integer(exact), 2L) && !isTRUE(direct) && !isTRUE(factor)))
    stop("cluster_method='eq6_delta' requires exact=2, direct=FALSE, factor=FALSE")
  # Eq. (6) itself selects the existing exact=2 discrete K-means branch;
  # callers of the previous experimental API did not need discrete=TRUE.
  if (eq6_g) discrete <- TRUE
  if (eq6_g && (exact != 2L || isTRUE(direct) || isTRUE(factor)))
    stop("eq6_g requires exact=2, direct=FALSE, factor=FALSE")
  if (eq6_g && !isTRUE(ASN))
    stop("eq6_g currently supports ASN=TRUE only")
  # Avoid resetting the caller's Monte Carlo RNG when the original K-means
  # branch invokes set.seed(2). The eq7_original code is unaffected.
  if (eq6_g) {
    had_rng <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
    old_rng <- if (had_rng) get(".Random.seed", envir=.GlobalEnv) else NULL
    on.exit({
      if (had_rng) assign(".Random.seed", old_rng, envir=.GlobalEnv)
      else if (exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE))
        rm(".Random.seed", envir=.GlobalEnv)
    }, add=TRUE)
  }
  validate_regcombin_inputs(
    Ldata, Rdata, out_var, nc_var, c_var, w_var, w_x, w_y,
    nbCores = nbCores, alpha = alpha, n_resamples = n_resamples
  )
  if (!is.null(w_x)) w_x <- as.numeric(w_x) / sum(w_x)
  if (!is.null(w_y)) w_y <- as.numeric(w_y) / sum(w_y)

  # =========================================================================
  # DISPATCH: if `direct = TRUE`, use the direct-cell estimator (simplified
  # 6-term formula from Appendix B p.44 of the paper). Requires:
  #   - c_var non-NULL and finitely supported (natural W-cells)
  #   - `discrete = TRUE` (informational; enforced here)
  # In this mode, we skip the OLS decomposition of Y and eta_d on W and work
  # with within-cell L-statistics directly. Only 6 psi-terms remain:
  #   psi_2, psi_5, psi_7, psi_8, psi_9, psi_10.
  # `pool` controls whether E[WW'] and p_k are pooled across the two samples
  # (TRUE, default; matches Section 4.1.2 of the paper) or estimated on the
  # main sample S_1 only (FALSE, an alternative variant).
  # =========================================================================
  if (isTRUE(direct)) {
    if (is.null(c_var) && is.null(w_var)) {
      stop("regCombin_BLP: direct = TRUE requires non-NULL c_var or w_var (natural W-cells).")
    }
    # The existing influence-function formula has not been validated for
    # nonuniform sampling weights after the point-estimate correction.
    if (!isTRUE(pt_est) &&
        ((!is.null(w_x) && any(w_x != w_x[1L])) ||
         (!is.null(w_y) && any(w_y != w_y[1L]))))
      warning("Weighted direct-cell inference is not validated; use pt_est = TRUE for point estimates.",
              call. = FALSE)
    return(regCombin_BLP_direct_impl(
      Ldata = Ldata, Rdata = Rdata,
      out_var = out_var, nc_var = nc_var,
      c_var = c_var, w_var = w_var,
      w_x = w_x, w_y = w_y,
      alpha = alpha, min_cell_size = min_cell_size,
      dataset = dataset, pool = pool, pt_est = pt_est
    ))
  }
  
  # The default exponent is read from REGCOMBIN_K_EXPONENT (0.15).
  values=NULL
  n_x = dim(Rdata)[1]
  n_y = dim(Ldata)[1]
  
  if(n_x==n_y){
    same_size=TRUE
  }
  
  if(is.null(w_var)){
    dimW =0
  }else{
    dimW = length(w_var)
  }
  dimXc = length(c_var)
  dimXnc = length(nc_var)
  dimW_all=dimW+dimXc
  
  q95 <-  function(x){quantile(x,1-alpha,na.rm=T)}
  q05 <-  function(x){quantile(x,alpha,na.rm=T)}
  
  ## grid is the number of points on the grid of the selection rule of epsilon.
  if(dimXc!=0 & dimW!=0){
    
    ### dataset 1
    Wc_x = as.matrix(Rdata[,w_var],dim(Rdata)[1],dimW)
    Xc_x = as.matrix(Rdata[,c_var],dim(Rdata)[1],dimXc)
    Xnc = as.matrix(Rdata[,nc_var],dim(Rdata)[1],dimXnc)
    
    ### dataset 2
    Wc_y = as.matrix(Ldata[,w_var],dim(Ldata)[1],dimW)
    Xc_y = as.matrix(Ldata[,c_var],dim(Ldata)[1],dimXc)
    Y = as.matrix(Ldata[,out_var],dim(Ldata)[1],1)
    
  }else if(dimXc!=0 & dimW==0){
    
    ### dataset 1
    Wc_x = NULL
    Xc_x = as.matrix(Rdata[,c_var],dim(Rdata)[1],dimXc)
    Xnc = as.matrix(Rdata[,nc_var],dim(Rdata)[1],dimXnc)
    
    ### dataset 2
    Wc_y = NULL
    Xc_y = as.matrix(Ldata[,c_var],dim(Ldata)[1],dimXc)
    Y = as.matrix(Ldata[,out_var],dim(Ldata)[1],1)
    
  }else if(dimXc==0 & dimW!=0){
    
    ### dataset 1
    Wc_x = as.matrix(Rdata[,w_var],dim(Rdata)[1],dimW)
    Xc_x = NULL
    Xnc = as.matrix(Rdata[,nc_var],dim(Rdata)[1],dimXnc)
    
    ### dataset 2
    Wc_y = as.matrix(Ldata[,w_var],dim(Ldata)[1],dimW)
    Xc_y = NULL
    Y = as.matrix(Ldata[,out_var],dim(Ldata)[1],1)
    
  }else{
    
    ### dataset 1
    Wc_x = NULL
    Xc_x = NULL
    Xnc = as.matrix(Rdata[,nc_var],dim(Rdata)[1],dimXnc)
    ### dataset 2
    Wc_y = NULL
    Xc_y = NULL
    Y = as.matrix(Ldata[,out_var],dim(Ldata)[1],1)
    
  }
  
  output  <- vector("list")
  hull_point=NULL
  hull_sharp=NULL
  sample1 =NULL
  dataX =NULL
  dataP =NULL
  
  start= Sys.time()
  hull_point <- compute_BLP(sample1 =sample1,Xc_x,Xnc,Xc_y,Wc_x,Wc_y,Y,
                            w_x,w_y,
                            dimXc,dimW,dimXnc,
                            values,DP,full,FW,
                            discrete,bootstrap,dK,unchanged,rule=1,factor,K_sel,
                            dataset,  O_only,exact,
                            pool = pool, expo = expo, eq6_g = eq6_g,
                            cluster_method = cluster_method,
                            fixed_g_spec = fixed_g_spec, fixed_g_capture = fixed_g_capture )
  # hull_point
  if (isTRUE(pt_est)) {
    return(list(pt = hull_point, ci = NULL, influence = NULL))
  }
  Bsamp <- as.integer(n_resamples)
  if (Bsamp == 0L) {
    return(list(pt = hull_point, ci = NULL, influence = NULL))
  }
  output_influence <- NULL

  mat_varb_out_unc = matrix(0,dim(hull_point)[1],2)
  mat_varb_out_unc_asn = matrix(0,dim(hull_point)[1],2)
  
  #### replications numerical bootstrap or subsampling ############################################################################################
  if(Bsamp >0 & pt_est==FALSE){
    
    #### bootstrap 
    if(ASN==FALSE){ 
      
      set.seed(21)
      if(nbCores>1){
        
        sfInit(parallel = TRUE, cpus = nbCores, type = "SOCK")
        sfExport("Xc_x","Xnc","Xc_y","Wc_x","Wc_y","Y","w_x","w_y",
                 "dimXc","dimW","dimXnc","values","DP","full","FW",
                 "discrete","bootstrap","dK","unchanged",
                 "factor","compute_BLP","K_sel", "dataset",
                 "bounds_BLP","loop_EMD","emd_1d_sorted","create_values",
                 "tabulate_values","sampling_rule_blp_others","dataX","dataP")
        
        sfLibrary(dplyr)
        sfLibrary(MASS)
        
        res0 <- sfLapply(1:Bsamp,compute_BLP,Xc_x,Xnc,Xc_y,Wc_x,Wc_y,Y,w_x,w_y,
                         dimXc,dimW,dimXnc,values,DP,full,FW,discrete,bootstrap,dK, unchanged,rule = 1 , factor,K_sel,
                         dataset, O_only = O_only, exact = exact, pool = pool, expo = expo)
        
        sfStop()
        
      }else{
        
        res0 <- lapply(1:Bsamp,compute_BLP,Xc_x,Xnc,Xc_y,
                       Wc_x,Wc_y,Y,
                       w_x,w_y,dimXc,dimW,dimXnc,
                       values,DP,full,FW,
                       discrete,bootstrap,dK, unchanged,rule = 1 , factor,K_sel,
                       dataset, O_only = O_only, exact = exact, pool = pool, expo = expo)
        
      }
      set.seed(NULL)
      
      mat_varb = vector("list")
      for(p in 1:(dimXnc + dimXc)){
        mat_varb_unc = matrix(NA,Bsamp,2)
        for(b in 1:Bsamp){
          if(dim( res0[[b]])[1]==(dimXnc + dimXc)){
            mat_varb_unc[b,] = res0[[b]][p,]   
          }
        }
        mat_varb[[p]] <-  mat_varb_unc
      }
      n_x = dim(Xnc)[1]
      n_y = dim(Y)[1]
      
      T_xy = (n_y/(n_x+n_y))*n_x
      n_xy = min(n_x,n_y)
      if(!FW & !DP & !discrete){
        bs = floor(sampling_rule_blp_main(T_xy))
      }else{
        bs = floor(sampling_rule_blp_others(T_xy))
      }
      
      bs0 = sqrt(bs/T_xy)
      
      for(p in 1:(dim(hull_point)[1])){
        #### upper bound without constraints
        if(bootstrap==TRUE){
          mat_varb_out_unc[p,2]  =   hull_point[p,2] - q05((mat_varb[[p]][,2] -   matrix(1,dim(mat_varb_unc)[1],1)*  hull_point[p,2]))
          mat_varb_out_unc[p,1]  =  - ( - hull_point[p,1] - q05((-mat_varb[[p]][,1] +   matrix(1,dim(mat_varb_unc)[1],1)*  hull_point[p,1])))
        }else{
          mat_varb_out_unc[p,2]  =   hull_point[p,2] - q05((mat_varb[[p]][,2] -   matrix(1,dim(mat_varb_unc)[1],1)*  hull_point[p,2]))*bs0
          mat_varb_out_unc[p,1]  =  - ( - hull_point[p,1] - q05((-mat_varb[[p]][,1] +   matrix(1,dim(mat_varb_unc)[1],1)*  hull_point[p,1]))*bs0)
        }
        
      }
      
    }
    
    if(ASN==TRUE){
      
      index_infl = 1
      output_influence <- vector("list")
      
      #### based on ASN ####
      ## compute standard error
      sig =  matrix(0,dim(hull_point)[1],2)
      dimW_all = dimXc+dimW
      
      lambda = n_y/(n_x+n_y)
      
      if( dimW_all==0 ){
        
        if(is.null(w_x)){
          w_x = matrix(1,n_x,1)/n_x
        }
        if(is.null(w_y)){
          w_y = matrix(1,n_y,1)/n_y
        }
        
        for(p in 1:(dim(hull_point)[1])){
          
          for(j in 1:2){
            if(j == 1){
              ind = -1
            }else{
              ind = 1
            }
            
            reg = cbind(1,Xnc[,-c(p)])
            gamma_hat <- solve(t(reg) %*% reg) %*% t(reg) %*% (ind*Xnc[,p])
            eta_hat <- (ind*Xnc[,p]) - reg %*% gamma_hat
            
            sU = sort(eta_hat,decreasing = FALSE)
            sY = sort(Y,decreasing = FALSE)
            
            eval_Y <- function(j){return( ceiling(as.double(j)*length(Y)/length(eta_hat)))}
            eval_eta <- function(j){return( ceiling(as.double(j)*length(eta_hat)/length(Y)))}
            
            psi_4 =  c(0,cumsum(sU[eval_eta(2:length(sY))]*diff(sY)))
            d_j3  =  c(0,cumsum(sY[eval_Y(2:length(sU))]*diff(sU)))
            
            ### Sep. 4. ##########################################
            
            # Inverse sorting permutation (the exact empirical rank).
            # The previous approxfun(original_index, rank) evaluated at
            # integer observation indices. Its mathematical target is exactly
            # this inverse permutation; no interpolation is needed.
            rank_eta <- integer(n_x)
            rank_eta[order(as.numeric(eta_hat), decreasing = FALSE)] <- seq_len(n_x)

            A = colSums(reg*(sort(Y)[rank_eta]))/n_x
            B = MASS::ginv(t(reg)%*%reg/n_x)
            AB = A%*%B
            
            if((dim(AB)[1])>1){
              infl2 = AB%*%t(reg*(eta_hat%*%matrix(1,1,dim(reg)[2]-1)))
              psi_2 = - t(infl2)
            }else{
              infl2 = as.numeric(AB)*eta_hat
              psi_2 = - infl2 
            }
            
            psi_3 <-   d_j3[rank_eta]
            
            # Each IF is an observation-level value; use weights only to center and in Var_w.
            psi_1 <- -  (eta_hat^2-sum(eta_hat^2*w_x))*ind*hull_point[p,j] 
            psi_x <- psi_1 + psi_2 + psi_3
            
            # sig[p,j] = sqrt(ves)/sqrt(lambda*n_x)
            
            #            lambda*sum((psi_4*w_y -sum(psi_4*w_y))^2))/c(sum(eta_hat^2*w_x))^2
            
            ves0 <-  (lambda*(sum(psi_x^2*w_x) - sum(psi_x*w_x)^2)+ 
                        (1-lambda)*(sum(psi_4^2*w_y) - sum(psi_4*w_y)^2))
            
            ves <- ves0/c(sum(eta_hat^2*w_x))^2
            
            sig[p,j] = sqrt(ves)/sqrt(lambda*n_x)
            
            output_infl <- vector("list")
            output_infl[["lambda"]] <- lambda
            output_infl[["psi_x"]] <-psi_x
            output_infl[["psi_y"]] <- psi_4
            output_infl[["w_x"]] <- w_x
            output_infl[["w_y"]] <- w_y
            output_infl[["psi_n"]] <- NULL
            output_infl[["denom"]] <- c(sum(eta_hat^2*w_x))
            output_infl[["sig"]] <-  sig[p,j]
            
            output_influence[[index_infl]] <-output_infl
            index_infl = index_infl+1
            
          }
          
        }
        
      }else{  ##### conditional on W.
        # ======================================================================
        # COMMON-VARIABLES BRANCH (dimW_all > 0)
        # This branch computes the outer bound b_d^g and its influence functions
        # per Theorem 2 and Appendix B of the paper. Three sub-cases:
        #                                See below (line ~660).
        # All three paths use the same variable names and aggregation:
        # See the numbering-map header at the top of this file.
        # ======================================================================
        
        direct= FALSE
        if(n_x==n_y & is.null(w_x) & is.null(w_y) ){
          direct= TRUE 
        }
        
        if(is.null(w_x)){
          w_x = matrix(1,n_x,1)/n_x
        }
        if(is.null(w_y)){
          w_y = matrix(1,n_y,1)/n_y
        }
        
        Xnc_c= Xnc
        Y_c = Y
        
        n_x = dim(Xnc )[1]
        n_y= dim(Y)[1]
        
        W_all_y =cbind(Xc_y,Wc_y)
        W_all_x =cbind(Xc_x,Wc_x)
        
        c_var0 = paste0("X",1:dimW_all)
        
        colnames(W_all_y) <-  c_var0
        colnames(W_all_x) <-  c_var0
        
        W_all_x1=cbind(rep(1,n_x),W_all_x)
        W_all_y1=cbind(rep(1,n_y),W_all_y)
        W_all_all = rbind(W_all_x1, W_all_y1)
        
        #####  split each coordinantes support for g(w) ####### => get discrete for each.
        ##### discretize if needed #########################################
        Xcurr = rbind(W_all_y,W_all_x)
        colnames(Xcurr) <- c_var0
        
        if(is.null(w_x)){
          w_x = matrix(1,n_x,1)/n_x
        }
        if(is.null(w_y)){
          w_y = matrix(1,n_y,1)/n_y
        }
        
        w_xy = c(w_x *  n_x, w_y *  n_y) / ( n_x +  n_y)
        
        ###################################### FW ##################################################
        if(FW==TRUE){
          # ------------------------------------------------------------------
          # Sub-case (a): continuous common-W path.
          # Uses the outer bound b_d^g with g(W) = 1 (single cell).
          # psi_8 and psi_9 (multinomial cell probabilities) vanish because the
          # indicator equals its expectation.
          # See Section 4.1.2 of the paper.
          # ------------------------------------------------------------------
          
          if(O_only == TRUE){
            bounds_dim =  dim(Xnc)[2] 
          }else{
            bounds_dim =  dim(Xnc)[2] + dimXc
          }
          
          bounds= matrix(0,bounds_dim,2)
          
          #### !! here Xc_x and not the discrete one
          if(dimXc!=0){
            Xnc_c= cbind(matrix(1,n_x,1), Xnc,Xc_x )  ### to build the A matrix. 
          }else{
            Xnc_c= cbind(matrix(1,n_x,1), Xnc )  ### to build the A matrix. 
            
          }
          
          #### when using the discretized version as W
          if(factor==TRUE){
            
            values =  W_all_y[!duplicated( W_all_y[,c_var0]),c_var0]
            Xc_y0 = matrix(0, dim(W_all_y)[1], 1)
            ind = 1
            for (j in seq_len(nrow(values))) {
              if (dimW_all == 1) {
                val = values[j,]
                sel_y = (W_all_y[, c_var0] == val)
              } else {
                val = t(as.matrix(values[j,]))
                sel_y = matrix(1, dim(W_all_y)[1], 1)
                for (ddd in 1:dimW_all) {
                  sel_y = sel_y & (W_all_y[,  c_var0[ddd]] == val[ddd])
                }
                sel_y = matrix(sel_y, dim(W_all_y)[1], 1)
              }
              # Xc_x0[sel_x] = ind
              Xc_y0[sel_y] = ind
              ind = ind + 1
            }
            
            dataY = as.data.frame(cbind(Y,  Xc_y0, w_y))
            colnames(dataY) <- c("Y", "W", "w_y")
            dataY$W <- as.factor(dataY$W)
            
            dataY <- dataY %>% group_by(W) %>% mutate( nu_y = Y - sum(w_y*Y)/sum(w_y),
                                                       projy = sum(w_y*Y)/sum(w_y))
            nu_y = dataY$nu_y
            
            if(dataset==1){
              dataP <- as.data.frame(cbind(c(rep(0,n_x), rep(1,n_y)),  c(w_x,w_y), rbind(W_all_x,W_all_y)))
              colnames(dataP) <- c("D","w","W")
              # data
              ##poids ?
              fit_w <- glm(stats::as.formula("D ~ W", env = environment()), data=dataP, family="binomial",weights = w)
              p_w1 <- predict(fit_w,data= rbind(W_all_x,W_all_y), type="response")
              p_w1 <-   p_w1[1:n_x]/(1-  p_w1[1:n_x])
              p_w1 <-   p_w1*w_x/sum(  p_w1*w_x)
            }else{
              p_w1 = w_x
            }
            
          }else{
            
            dataY = as.data.frame(cbind(Y, W_all_y,w_y))
            colnames(dataY) <- c("Y",c_var0,"w_y")
            
            fit_y = lm(stats::as.formula(paste0("Y ~ ", paste0(c_var0,collapse = "+")), env = environment())  ,
                       data =    dataY , weights=as.numeric(w_y ))
            
            nu_y  = fit_y$residuals
            delta_y=fit_y$coefficients
            
            if(dataset==1){
              dataP <- as.data.frame(cbind(c(rep(0,n_x), rep(1,n_y)),  c(w_x,w_y) , W_all_all))
              colnames(dataP) <- c("D","w","1",c_var0)
              # data
              ##poids ?
              fit_w <- glm( stats::as.formula(paste0("D ~ ", paste0(c_var0,collapse = "+")), env = environment()) , data=dataP,
                            family="binomial",weights = w )
              p_w1 <- predict(fit_w,data=W_all_all, type="response")
              p_w1 <-   p_w1[1:n_x]/(1-  p_w1[1:n_x])
              p_w1 <-   p_w1*w_x/sum(  p_w1*w_x)
            }else{
              p_w1 = w_x
            }
            
          }
          
          d=2
          
          for (d in 1:(dim(hull_point)[1])){  ### XXXX add a for loop
            
            #### regression with weights P(W), last case of 2.3.2
            fit_d0 = lm(Xnc_c[, (d + 1)] ~ Xnc_c[, -c(d + 1)] - 1  , weights =  as.numeric(p_w1))
            
            eta_d  = fit_d0$residuals
            
            if(factor==TRUE){
              
              values =  W_all_x[!duplicated( W_all_x[,c_var0]),c_var0]
              Xc_x0 = matrix(0, dim(W_all_x)[1], 1)
              ind = 1
              for (j in seq_len(nrow(values))) {
                if (dimW_all == 1) {
                  val = values[j,]
                  sel_y = (W_all_x[, c_var0] == val)
                } else {
                  val = t(as.matrix(values[j,]))
                  sel_x = matrix(1, dim(W_all_x)[1], 1)
                  for (ddd in 1:dimW_all) {
                    sel_x = sel_x & (W_all_x[,  c_var0[ddd]] == val[ddd])
                  }
                  sel_x = matrix(sel_x, dim(W_all_x)[1], 1)
                }
                Xc_x0[sel_x] = ind
                # Xc_y0[sel_y] = ind
                ind = ind + 1
              }
              
              dataX = as.data.frame(cbind(eta_d , Xc_x0, w_x,     p_w1))
              colnames(dataX) <- c("eta_d", "W", "w_x", "p_w")
              dataX$W <- as.factor(dataX$W)
              
              if(dataset==1){ 
                dataX <- dataX %>% group_by(W) %>% mutate( nu_d = eta_d - sum(p_w*eta_d)/sum(p_w))
                nu_d = dataX$nu_d
                dataXs <- dataX[,c("eta_d","W","w_x","nu_d","p_w")] %>% group_by(W) %>% summarise( projd =  sum(p_w*eta_d)/sum(p_w),
                                                                                                   projd2 =  sum(p_w*eta_d^2)/sum(p_w))
              }else{
                dataX <- dataX %>% group_by(W) %>% mutate( nu_d = eta_d - sum(w_x*eta_d)/sum(w_x))  
                nu_d = dataX$nu_d
                dataXs <- dataX[,c("eta_d","W","w_x","nu_d")] %>% group_by(W) %>% summarise( projd =  sum(w_x*eta_d)/sum(w_x),
                                                                                             projd2 =  sum(w_x*eta_d^2)/sum(w_x))
              }
              
              dataYs <- dataY[,c("Y","W","w_y","nu_y")] %>% group_by(W) %>% summarise( projy =  sum(w_y*Y)/sum(w_y))
              dataXss = inner_join(dataXs,  dataYs, by="W")
              
              dataWsy = inner_join(dataY[,c("W","w_y")],  dataXss, by="W")
              dataWsx = inner_join(dataX[,c("W","w_x","p_w")],  dataXss, by="W")
              
              if(dataset==1){ 
                
                off = sum(dataWsy$projy* dataWsy$projd *t(dataWsy$w_y),na.rm=T)
                denom = sum(dataWsy$projd2 *t(dataWsy$w_y),na.rm=T)
              }else{
                off = sum(dataWsx$projy* dataWsx$projd * w_xy[1:dim(dataX)[1]],na.rm=T) +
                  sum(dataWsy$projy* dataWsy$projd * w_xy[(dim(dataX)[1]+1):(dim(dataX)[1] + dim(dataY)[1])],na.rm=T)
                
                denom = sum(dataWsx$projd2 * w_xy[1:dim(dataX)[1]],na.rm=T)+
                  sum(dataWsy$projd2*  w_xy[(dim(dataX)[1]+1):(dim(dataX)[1] + dim(dataY)[1])],na.rm=T)
              }
              
            }else{
              
              dataX = as.data.frame(cbind(eta_d, W_all_x,p_w1))
              colnames(dataX) <- c("eta_d",c_var0,"w_x")
              fit_d = lm(stats::as.formula(paste0("eta_d ~ ", paste0(c_var0,collapse = "+")), env = environment())  , data =    dataX,
                         weights=w_x)
              
              nu_d  = fit_d$residuals
              delta_d=fit_d$coefficients
              
              if(dataset==1){ 
                V = t(W_all_y1)%*%(W_all_y1*(w_y%*%matrix(1,1,1+dim(W_all_y)[2])))
              }else{
                V = t(W_all_all)%*%(W_all_all* w_xy%*%matrix(1,1,dim(W_all_all)[2]))
              }
              
              off = c((t(delta_d)%*%V)%*%delta_y)
              
              if(dataset==1){ 
                denom = sum(eta_d^2*p_w1 ,na.rm=T)
              }else{
                denom = sum(eta_d^2*w_x ,na.rm=T)
              }
              
            }
            
            j=1
            for(j in 1:2){
              
              if(j == 1){
                ind = -1
                
              }else{
                ind = 1
                
              }
              
              eta_hat = eta_d *ind
              nu_hat = nu_d *ind
              
              predy <- predict(  fit_y,newdata= as.data.frame(W_all_x))
              predy = fit_y$coefficients%*%t(W_all_x1)
              psi1_1 =   t(nu_hat* predy)
             
              mat1= t(W_all_x1)%*%(Xnc_c[,-c(d+1)]*(p_w1%*%matrix(1,1,dim(Xnc_c)[2]-1)))
              B = MASS::ginv(t(Xnc_c[,-c(d+1)])%*%(Xnc_c[,-c(d+1)]*(p_w1%*%matrix(1,1,dim(Xnc_c)[2]-1))))
              AB = mat1%*%B
              
              if((dim(AB)[1])>1){
                infl1_2 = AB%*%t(Xnc_c[,-c(d+1)]*(eta_hat%*%matrix(1,1,dim(Xnc_c)[2]-1)))
                infl1_2 = fit_y$coefficients%*%infl1_2
                psi1_2 = - t(infl1_2)
              }else{
                infl1_2 = as.numeric(AB)*eta_hat
                psi1_2 = -infl1_2 
              }
              
              psi_1 = psi1_1 + psi1_2  #+ psi1_3
              # Gram-matrix influence functions: center unweighted observation-level
              # products using the empirical measure. Weights enter again ONLY in Var_w.
              gram_x <- as.numeric(t(ind * delta_d %*% t(W_all_x1)) *
                                   t(delta_y %*% t(W_all_x1)))
              gram_y <- as.numeric(t(ind * delta_d %*% t(W_all_y1)) *
                                   t(delta_y %*% t(W_all_y1)))
              gram_wx <- if (dataset == 1) p_w1 else w_x
              psi_2_2 <- gram_x - sum(gram_wx * gram_x)
              psi_2_1 <- gram_y - sum(w_y * gram_y)
              ###### computation of psi 2
              predd <- predict(  fit_d,newdata= as.data.frame(W_all_y))
              
              psi_3 =  ind* predd *nu_y
             
              psi_5 <- matrix(NA,n_x,1)
              psi_7 <- matrix(NA,n_y,1)
              
              psi_4 <- matrix(NA,n_x,1)
              psi_6 <- matrix(NA,n_y,1)
              
              ### Sep. 4. ##########################################
              # ### function which to the initial order of give its rank  (x,y)
              
              if (isTRUE(pool)) {
                # Pooled Gram estimator per Section 4.1.2 of the paper: E[WW'] estimated using both samples.
                Bw = MASS::ginv( lambda * t(W_all_y1) %*% as.matrix(W_all_y1) / n_y + 
                           (1 - lambda) * t(W_all_x1) %*% as.matrix(W_all_x1) / n_x )
              } else {
                # Non-pooled: S_1-only Gram (main sample). Influence function
                # aggregation below correspondingly drops psi_2_2 and psi_8, and
                # gives psi_2_1 and psi_9 full weight.
                Bw = MASS::ginv( t(W_all_y1) %*% as.matrix(W_all_y1) / n_y )
              }
              
              fd=ecdf( nu_hat)
              fy=ecdf( nu_y)
              
              projh <- matrix(NA,1,dimW_all+1)
              projh_5 <- matrix(NA,1,dimW_all+1)
             
              k=1
              p3=quantile(nu_y,fd(nu_hat))
              if(length(c_var0)>1){
                projh[k,] <- colMeans(p3*W_all_x1)
                
              }else{
                projh[k,] <- mean(p3*W_all_x1)
                
              }
              
              p5 = quantile(nu_hat,fy(nu_y))
              if(length(c_var0)>1){
                projh_5[k,] <- colMeans((p5%*%matrix(1,1,dim(W_all_y1)[2]))*W_all_y1)
              }else{
                projh_5[k,] <- mean(p5*W_all_y1)
                
              }
              
              sU = sort( nu_hat,decreasing = FALSE)
              sY = sort(nu_y,decreasing = FALSE)
              eval_Y <- function(j){return( j/length(nu_y))}
              eval_eta <- function(j){return( j/length(nu_d))}
              d_i6k = c(0,cumsum(quantile(nu_hat,eval_Y(2:n_y))*diff(sY)))
              d_j4k = c(0,cumsum(quantile(nu_y,eval_eta(2:n_x))*diff(sU)))
              
              ranks_d = cbind(seq(1, n_x),nu_hat)
              ranks_d = cbind(seq(1, n_x),ranks_d[order(nu_hat,decreasing = FALSE),])
              ffk <- approxfun(ranks_d[,2],ranks_d[,1])
              
              ranks_y = cbind(seq(1, n_y),nu_y)
              ranks_y = cbind(seq(1, n_y),ranks_y[order(nu_y,decreasing = FALSE),])
              ffk_y <- approxfun(ranks_y[,2],ranks_y[,1])
              
              psi_7<-  d_i6k[ffk_y(seq(1,n_y))]
              
              psi_5 <-  d_j4k[ffk(seq(1,n_x))]
  
              ABw = projh[k,]%*%Bw
              psi_4  =  ABw%*%t(W_all_x1*nu_hat)
       
              ma= ABw%*%AB
              if(length(ma)>1){
                infl3_2 =ma%*%t(Xnc_c[,-c(d+1)]*(eta_hat%*%matrix(1,1,dim(Xnc_c)[2]-1)))
                psi_4 = psi_4  - infl3_2
              }else{
                infl3_2 =as.numeric(ma)*(eta_hat)
                psi_4 = psi_4  - infl3_2
              }
              psi_4 = - t(psi_4)
              
              ABw5= projh_5[k,]%*%Bw
              psi_6 =  - t(ABw5%*%t(W_all_y1*nu_y))
              
              if(dataset==1){
                psi_10 <-  - (eta_hat^2-denom)*ind*hull_point[d,j]
                # Pooled Gram estimator induces (1-lambda) weight on psi_2_2 and lambda weight on psi_2_1
                # in the aggregated influence functions (see corrected V_d^g formula, Appendix B).
                if (isTRUE(pool)) {
                  psi_x <- psi_1 + (1-lambda) * psi_2_2 + psi_4 + psi_5 + psi_10
                  psi_y <- lambda * psi_2_1 + psi_3 + psi_6 + psi_7
                } else {
                  # Non-pooled S_1-only: psi_2_2 drops out; psi_2_1 has coefficient 1.
                  psi_x <- psi_1 + psi_4 + psi_5 + psi_10
                  psi_y <- psi_2_1 + psi_3 + psi_6 + psi_7
                }
                ves <-lambda * sum(psi_x^2*p_w1) + (1 - lambda) *sum(psi_y ^ 2*w_y) 
                ves <- ves -   (lambda * sum(psi_x*p_w1)^ 2  +  (1 - lambda) * sum(psi_y*w_y)^2)
              }else{
                psi_10 <-  - (eta_hat^2-denom)*ind*hull_point[d,j] 
                # Pooled Gram estimator induces (1-lambda) weight on psi_2_2 and lambda weight on psi_2_1.
                if (isTRUE(pool)) {
                  psi_x <- psi_1 + (1-lambda) * psi_2_2 + psi_4 + psi_5 + psi_10
                  psi_y <- lambda * psi_2_1 + psi_3 + psi_6 + psi_7
                } else {
                  # Non-pooled S_1-only: psi_2_2 drops out; psi_2_1 has coefficient 1.
                  psi_x <- psi_1 + psi_4 + psi_5 + psi_10
                  psi_y <- psi_2_1 + psi_3 + psi_6 + psi_7
                }
                ves <-lambda * sum(psi_x^2*w_x) + (1 - lambda) * sum(psi_y^2*w_y) # + 
                # lambda*(1-lambda)*sum(psi_n^2* w_xy)
                ves <- ves -   (lambda * sum(psi_x*w_x)^ 2  +  
                                  (1 - lambda) * sum(psi_y*w_y)^2) #+ lambda*(1-lambda)*sum(psi_n* w_xy)^2) 
              }
              
              ves0 <-    ves / c(denom) ^ 2
              
              sig[d,j] = sqrt(ves0)/sqrt(lambda*n_x)
              
              output_infl <- vector("list")
              output_infl[["lambda"]] <- lambda
              output_infl[["psi_x"]] <- psi_x
              output_infl[["psi_y"]] <- psi_y
              output_infl[["w_x"]] <- w_x
              output_infl[["w_y"]] <- w_y
              output_infl[["denom"]] <- denom
              output_infl[["sig"]] <-  sig[d,j]
              
              output_influence[[index_infl]] <-output_infl
              index_infl = index_infl+1
              
            }
            
          }
          
        }else if(discrete == TRUE && exact<2) {
          # ------------------------------------------------------------------
          # Sub-case (b): discrete-W path with K-means discretization on W.
          # Uses the outer bound b_d^g with g(W) taking K values, where K is
          # either passed via K_sel or defaulted to floor(min(n,m)^expo).
          # All 11 psi-terms in Appendix B of the paper are non-trivial here.
          # See Section 4.1.2 and Theorem 5 of the paper.
          # ------------------------------------------------------------------
          
          if(K_sel>0){
            K = K_sel
          }else{
            # Rule: K = min(max(2, floor(N^expo)), |support(W)|).
            # Capping by the number of distinct W-combinations in the pooled sample
            # avoids the `kmeans()` "more centres than distinct points" crash when W
            # is finitely supported with few unique values.
            K <- max(2, floor(min(n_y,n_x)^expo))
            n_distinct_W <- nrow(unique(rbind(W_all_y, W_all_x)))
            K <- min(K, n_distinct_W)
          }
          
          W_all_y_disc = W_all_y
          W_all_x_disc = W_all_x
          if(exact==1){
            
            set.seed(2)
            (cl <- kmeans(Xcurr, K))
            
            for (j in 1:dim(W_all_y)[2]) {
              W_all_y_disc[, j] = as.numeric(cl$cluster[1:n_y])
              W_all_x_disc[, j] = as.numeric(cl$cluster[(1 + n_y):(n_y + n_x)])
            }
          }
          
          c_var0 = paste0("X",1:dimW_all)
          
          Ldatad<- as.data.frame(cbind(Y, W_all_y_disc))
          colnames(  Ldatad) <- c("Y", c_var0 )
          Rdatad <- as.data.frame(cbind(Xnc, W_all_x_disc))
          nc_var0 = paste0("Xnc",1:dim(Xnc)[2])
          colnames(Rdatad) <- c( nc_var0, c_var0 )
          Xc_x0 = matrix(0, dim(Rdatad)[1], 1)
          
          ########################### get only the ones with sufficiently enougth data #######
          
          if ( dimW_all != 1) {
            values = Rdatad[!duplicated(Rdatad[,c_var0]),c_var0]
            refs0 = NULL
            for (j in 1:dim(values)[1]) {
              if (sum(values[j, ] == 0) == (dim(values)[2] -1)) {
                refs0 = c(refs0, j)
              }
            }
          } else {
            values = Rdatad[!duplicated(Rdatad[,c_var0]),c_var0]
            values = as.matrix( values, length(values),1)
            refs0 = (1:length(values))[values > 0]
          }
          
          if (unchanged == FALSE) {
            if(var(w_x)!=0){
              nb_s = 10^6
              sample_R = sample(1:dim(Rdatad)[1],nb_s,replace =TRUE, prob= w_x)
              Rdatad_sel <- Rdatad[sample_R,]
            }else{
              Rdatad_sel= Rdatad
            }
            
            if(var(w_y)!=0){
              nb_s = 10^6
              sample_L = sample(1:dim(Ldatad)[1],nb_s,replace =TRUE, prob= w_y)
              Ldatad_sel <- Ldatad[sample_L,]
            }else{
              Ldatad_sel= Ldatad
            }
            
            if ( dimW_all == 1) {
              Xc_pool <- c(Rdatad_sel[, c_var0], Ldatad_sel[, c_var0])
            } else {
              Xc_pool <- rbind(Rdatad_sel[, c_var0], Ldatad_sel[, c_var0])
            }
            
          }else{
            
            if ( dimW_all == 1) {
              Xc_pool <- c(Rdatad[, c_var0], Ldatad[, c_var0])
            } else {
              Xc_pool <- rbind(Rdatad[, c_var0], Ldatad[, c_var0])
            }
            
            Rdatad_sel= Rdatad
            Ldatad_sel= Ldatad
          }
          
          select_values = NULL
          unselect_values = NULL
          if (unchanged == TRUE) {
            select_values = 1:dim(values)[1]
            unselect_values = NULL
          } else {
            values_tab = matrix(0, dim(values)[1], 3)
            for (k in 1:dim(values)[1]) {
              values_tab[k, 1] <- tabulate_values(k, values, Rdatad_sel [, c_var0], dimW_all)
              values_tab[k, 2] <- tabulate_values(k, values, Ldatad_sel [, c_var0],  dimW_all)
              values_tab[k, 3] <- tabulate_values(k, values, Xc_pool, dimW_all)
            }
            
            nb_min = 5 #########################
            for (j in 1:dim(values)[1]) {
              if (values_tab[j, 1]  >= nb_min & values_tab[j, 2] >= nb_min ){
                # values_tab[j, 3] >= (0.0001/100 * (dim(Rdatad_sel)[1] +  dim(Ldatad_sel)[1]))) {
                select_values = c(select_values, j)
              } else {
                unselect_values = c(unselect_values, j)
              }
            }
          }
          values_sel = vector("list")
          values_sel[["selected"]] <- values[select_values,]
          values_sel[["old"]] <- values
          
          Xc_x0 = matrix(0, dim(Rdatad)[1], 1)
          Xc_y0 = matrix(0, dim(Ldatad)[1], 1)
          ind = 1
          for (j in select_values[-c(1)]) {
            if (dimW_all== 1) {
              val = values[j, ]
              sel_x = (Rdatad[, c_var0] == val)
              sel_y = (Ldatad[, c_var0] == val)
            }else {
              val = t(as.matrix(values[j, ]))
              sel_x = matrix(1, dim(Rdatad)[1], 1)
              sel_y = matrix(1, dim(Ldatad)[1], 1)
              for (ddd in 1:dimW_all) {
                sel_x = sel_x & (Rdatad[,  c_var0[ddd]] == val[ddd])
                sel_y = sel_y & (Ldatad[,  c_var0[ddd]] == val[ddd])
              }
              sel_x = matrix(sel_x, dim(Rdatad)[1], 1)
              sel_y = matrix(sel_y, dim(Ldatad)[1], 1)
            }
            Xc_x0[sel_x] = ind
            Xc_y0[sel_y] = ind
            ind = ind + 1
          }
          colnames(Xc_y0) <- "Xc"
          colnames(Xc_x0) <- "Xc"
          Rdata0 <- Rdatad
          Ldata0 <- Ldatad
          # # length(Rdatad[,"Xnc"])
          # # dim(Xc_x0)
          Rdatad <- as.data.frame(cbind(Rdatad[, 1:dim(Xnc)[2]], Xc_x0))
          colnames(Rdatad) <- c( nc_var0, "Xc")
          Ldatad <- as.data.frame(cbind(Ldatad[,1], Xc_y0))
          colnames(Ldatad) <- c("Y", "Xc")
          dimXc_old = dimXc
          dimWc_old = dimW
          c_var_old = c_var0
          values_old = values
          dimXc = 1
          c_var_g = "Xc"
          groups = 1
          values = matrix(create_values(dimXc, c_var_g, Rdatad))
          refs0 = (1:length(values))[values > 0]
          
          if(dim(values)[1]>=2L){
            
            if(O_only == TRUE){
              bounds_dim =  dim(Xnc)[2] 
            }else{
              bounds_dim =  dim(Xnc)[2] + dimXc_old
            }
            
            #### !! here Xc_x and not the discrete one
            bounds= matrix(0,bounds_dim,2)
            prob = matrix(0,1,dim(values)[1])
            boundsxc = matrix(NA,dim(values)[1],2)
            
            #### !! here Xc_x and not the discrete one
            if(dimXc_old!=0){
              Xnc_c= cbind(matrix(1,n_x,1),  Xnc, Xc_x )  ### to build the A matrix. 
            }else{
              Xnc_c= cbind(matrix(1,n_x,1), Xnc )  ### to build the A matrix. 
              
            }
            
            #### when using the discretized version as W
            if(factor==TRUE){
              dataY = as.data.frame(cbind(Y, Xc_y0,w_y))
              colnames(dataY) <- c("Y","W","w_y")
              dataY$W <- as.factor(  dataY$W )
              
              dataY <- dataY %>% group_by(W) %>% mutate( nu_y = Y - sum(w_y*Y)/sum(w_y),
                                                         projy = sum(w_y*Y)/sum(w_y))
              nu_y = dataY$nu_y
              
              ##### computation of the weights P(W)/(1-P(W))
              
              if(dataset==1){
                dataP <- as.data.frame(cbind(c(rep(0,n_x), rep(1,n_y)),  c(w_x,w_y) , rbind(Xc_x0,Xc_y0)))
                colnames(dataP) <- c("D","w","W")
                # data
                ##poids ?
                fit_w <- glm(stats::as.formula("D ~ W", env = environment()), data=dataP, family="binomial",weights = w )
                p_w1 <- predict(fit_w,data=W_all_all, type="response")
                p_w1 <-   p_w1[1:n_x]/(1-  p_w1[1:n_x])
                p_w1 <-   p_w1*w_x/sum(  p_w1*w_x)
              }else{
                p_w1 = w_x
              }
              
            }else{
              dataY = as.data.frame(cbind(Y, W_all_y,w_y))
              colnames(dataY) <- c("Y",c_var0,"w_y")
              
              fit_y = lm(stats::as.formula(paste0("Y ~ ", paste0(c_var0,collapse = "+")), env = environment())  , weights=w_y, data =    dataY)
              
              nu_y  = fit_y$residuals
              delta_y=fit_y$coefficients
              
              #   ##poids ? 
              #   # fit P(W)
              #   # weights P(W)/(1 -P(W))
              #   # var( p_w1 )
              
              if(dataset==1){
                dataP <- as.data.frame(cbind(c(rep(0,n_x), rep(1,n_y)),  c(w_x,w_y) , W_all_all))
                colnames(dataP) <- c("D","w","1",c_var0)
                # data
                ##poids ?
                fit_w <- glm( stats::as.formula(paste0("D ~ ", paste0(c_var0,collapse = "+")), env = environment()) , data=dataP, 
                              family="binomial",weights = w )
                p_w1 <- predict(fit_w,data=W_all_all, type="response")
                p_w1 <-   p_w1[1:n_x]/(1-  p_w1[1:n_x])
                p_w1 <-   p_w1*w_x/sum(  p_w1*w_x)
              }else{
                p_w1 = w_x
              }
              
            }
            
            d=1
            
            for (d in 1:(dim(hull_point)[1])){  ### XXXX add a for loop
              
              #### regression with weights P(W), last case of 2.3.2
              fit_d0 = lm(Xnc_c[, (d + 1)] ~ Xnc_c[, -c(d + 1)] - 1  , weights =  p_w1)
              
              #### regression with weights P(W), last case of 2.3.2
              eta_d  = fit_d0$residuals
              
              if(factor==TRUE){
                dataX = as.data.frame(cbind(eta_d ,Xc_x0,w_x,     p_w1))
                colnames(dataX) <- c("eta_d","W1","w_x","p_w")
                dataX$W1 <- as.factor(  dataX$W1 )
                
                if(dataset==1){ 
                  dataX <- dataX %>% group_by(W1) %>% mutate( nu_d = eta_d - sum(p_w*eta_d)/sum(p_w))
                  nu_d = dataX$nu_d
                  dataXs <- dataX[,c("eta_d","W1","w_x","nu_d","p_w")] %>% group_by(W1) %>% summarise( projd =  sum(p_w*eta_d)/sum(p_w),
                                                                                                       projd2 =  sum(p_w*eta_d^2)/sum(p_w))
                }else{
                  dataX <- dataX %>% group_by(W1) %>% mutate( nu_d = eta_d - sum(w_x*eta_d)/sum(w_x))  
                  nu_d = dataX$nu_d
                  dataXs <- dataX[,c("eta_d","W1","w_x","nu_d")] %>% group_by(W1) %>% summarise( projd =  sum(w_x*eta_d)/sum(w_x),
                                                                                                 projd2 =  sum(w_x*eta_d^2)/sum(w_x))
                }
                
                colnames(dataY)[2] <- "W1"
                dataYs <- dataY[,c("Y","W1","w_y","nu_y")] %>% group_by(W1) %>% summarise( projy =  sum(w_y*Y)/sum(w_y))
                dataXss = inner_join(dataXs,  dataYs, by="W1")
                
                dataWsy = inner_join(dataY[,c("W1","w_y")],  dataXss, by="W1")
                dataWsx = inner_join(dataX[,c("W1","w_x","p_w")],  dataXss, by="W1")
                
                if(dataset==1){ 
                  
                  off = sum(dataWsy$projy* dataWsy$projd *t(dataWsy$w_y),na.rm=T)
                  denom = sum(dataWsy$projd2 *t(dataWsy$w_y),na.rm=T)
                }else{
                  off = sum(dataWsx$projy* dataWsx$projd * w_xy[1:dim(dataX)[1]],na.rm=T) +
                    sum(dataWsy$projy* dataWsy$projd * w_xy[(dim(dataX)[1]+1):(dim(dataX)[1] + dim(dataY)[1])],na.rm=T)
                  
                  denom = sum(dataWsx$projd2 * w_xy[1:dim(dataX)[1]],na.rm=T)+
                    sum(dataWsy$projd2*  w_xy[(dim(dataX)[1]+1):(dim(dataX)[1] + dim(dataY)[1])],na.rm=T)
                }
                
              }else{
                
                dataX = as.data.frame(cbind(eta_d, W_all_x,p_w1))
                colnames(dataX) <- c("eta_d",c_var0,"w_x")
                fit_d = lm(stats::as.formula(paste0("eta_d ~ ", paste0(c_var0,collapse = "+")), env = environment()) ,
                           data =    dataX, weights= w_x)
                
                nu_d  = fit_d$residuals
                delta_d=fit_d$coefficients
                
                if(dataset==1){ 
                  V = t(W_all_y1)%*%(W_all_y1*(w_y%*%matrix(1,1,1+dim(W_all_y)[2])))
                }else{
                  V = t(W_all_all)%*%(W_all_all*(w_xy%*%matrix(1,1,dim(W_all_all)[2])))
                }
                
                off = c((t(delta_d)%*%V)%*%delta_y)
                
                if(dataset==1){ 
                  denom = sum(eta_d^2*p_w1 ,na.rm=T)
                }else{
                  denom = sum(eta_d^2*w_x ,na.rm=T)
                }
                
              }
              
              res0 <- lapply(1:length(values),loop_EMD,dimXc,
                             values,eta_d,Y,w_x,w_y,
                             Xc_x0,Xc_y0,Xnc,nu_d,nu_y,dataset,
                             pool, lambda)
              
              # Xc_x0,Xc_y0,Xnc,nu_d,nu_y)
              
              # end.time  - start.time 
              
              for(k in 1:length(values)){ 
                prob[k] <- as.numeric(res0[[k]][[2]])
                boundsxc[k,] <- c(res0[[k]][[1]])
              }
              prob <- unlist(prob)
              prob <- prob/sum(prob, na.rm=T)
              
              #### psi 8, psi 9
              pt_details <- as.data.frame(cbind(boundsxc,t(prob),values))
              colnames(pt_details) <- c("LB","UB","prob","W")
              pt_details$W <- as.factor(pt_details$W)
              
              dataX_1 = cbind( dataX,Xc_x0)
              colnames( dataX_1)[dim( dataX_1)[2]] <- "W"
              dataX_1$W <- as.factor(dataX_1$W)
              dataX_1 <- left_join(  dataX_1, pt_details, by = "W") 
              
              dataY_1 = cbind( dataY,Xc_y0)
              colnames( dataY_1)[dim( dataY_1)[2]] <- "W"
              dataY_1$W <- as.factor(dataY_1$W)
              dataY_1 <- left_join(  dataY_1, pt_details, by = "W") 
              
              j=1
              for(j in 1:2){
                
                if(j == 1){
                  ind = -1
                  
                  psi_8 <- matrix(0,dim(dataX_1)[1],1)
                  psi_9 <- matrix(0,dim(dataY_1)[1],1)
                  for(k in 1:length(values)){ 
                    psi_8 <- psi_8 +  pt_details$LB[k]*(1*(dataX_1$W==values[k]) -pt_details$prob[k])
                    psi_9 <- psi_9 +  pt_details$LB[k]*(1*(dataY_1$W==values[k]) -pt_details$prob[k])
                  }
                  
                }else{
                  ind = 1
                  
                  psi_8 <- matrix(0,dim(dataX_1)[1],1)
                  psi_9 <- matrix(0,dim(dataY_1)[1],1)
                  for(k in 1:length(values)){ 
                    psi_8 <- psi_8 +  pt_details$UB[k]*(1*(dataX_1$W==values[k]) -pt_details$prob[k])
                    psi_9 <- psi_9 +  pt_details$UB[k]*(1*(dataY_1$W==values[k]) -pt_details$prob[k])
                  }
                  
                }
                
                eta_hat = eta_d *ind
                nu_hat = nu_d *ind
                
                # ### function which to the order initial one associate its rank
                
                # ###### computation of psi 1
                predy <- predict(  fit_y,newdata= as.data.frame(W_all_x))
                mat1= t(W_all_x1)%*%(Xnc_c[,-c(d+1)]*(p_w1%*%matrix(1,1,dim(Xnc_c)[2]-1)))
                psi1_1 =   nu_hat* predy
                # Gram-matrix influence functions: center unweighted observation-level
                # products using the empirical measure. Weights enter again ONLY in Var_w.
                gram_x <- as.numeric(t(ind * delta_d %*% t(W_all_x1)) *
                                     t(delta_y %*% t(W_all_x1)))
                gram_y <- as.numeric(t(ind * delta_d %*% t(W_all_y1)) *
                                     t(delta_y %*% t(W_all_y1)))
                gram_wx <- if (dataset == 1) p_w1 else w_x
                psi_2_2 <- gram_x - sum(gram_wx * gram_x)
                psi_2_1 <- gram_y - sum(w_y * gram_y)
                
                B = MASS::ginv(t(Xnc_c[,-c(d+1)])%*%(Xnc_c[,-c(d+1)]*(p_w1%*%matrix(1,1,dim(Xnc_c)[2]-1))))
                AB = mat1%*%B
                
                if((dim(AB)[1])>1){
                  infl1_2 = AB%*%t(Xnc_c[,-c(d+1)]*(eta_hat%*%matrix(1,1,dim(Xnc_c)[2]-1)))
                  infl1_2 = delta_y%*%infl1_2
                  psi1_2 = - t(infl1_2)
                }else{
                  infl1_2 = as.numeric(AB)*eta_hat
                  psi1_2 = -infl1_2 
                }
                
                psi_1 = psi1_1 + psi1_2 # +  psi1_3
                
                # ###### computation of psi 2
                predd <- predict(  fit_d,newdata= as.data.frame(W_all_y))
                psi_3 =  ind* predd *nu_y
                
                #                values,mat_U0,eta_d, mat_Y0,Y,w_x,w_y,
                #                Xc_x0,Xc_y0,Xnc,nu_d,nu_y)
                k=2
                projh <- matrix(NA,length(values),dimW_all+1)
                projh_5 <- matrix(NA,length(values),dimW_all+1)
                
                psi_7 <- matrix(NA,n_y,1)
                psi_5 <- matrix(NA,n_x,1)
                
                psi_4 <- matrix(NA,n_x,1)
                psi_6 <- matrix(NA,n_y,1)
                
                if (isTRUE(pool)) {
                  # Pooled Gram estimator per Section 4.1.2 of the paper.
                  Bw = MASS::ginv( lambda * t(W_all_y1) %*% (as.matrix(W_all_y1) * (w_y %*% matrix(1,1,dim(W_all_y1)[2]))) + 
                             (1 - lambda) * t(W_all_x1) %*% (as.matrix(W_all_x1) * (p_w1 %*% matrix(1,1,dim(W_all_x1)[2]))) )
                } else {
                  # Non-pooled: S_1-only Gram.
                  Bw = MASS::ginv( t(W_all_y1) %*% (as.matrix(W_all_y1) * (w_y %*% matrix(1,1,dim(W_all_y1)[2]))) )
                }
                
                k=2
                
                for(k in 1:length(values)){
                  
                  if(dimXc==1){
                    val =values[k,]
                    sel_x = (Xc_x0==val)
                    sel_y = (Xc_y0==val)
                  }else{
                    val = t(as.matrix(values[k,]))
                    sel_x = matrix(1,dim(Xc_x0)[1],1)
                    sel_y = matrix(1,dim(Xc_y0)[1],1)
                    for(ddd in 1:dimXc){
                      sel_x =  sel_x & (Xc_x0[,ddd]==val[ddd])
                      sel_y =  sel_y & (Xc_y0[,ddd]==val[ddd])
                    }
                    sel_x = matrix( sel_x,dim(Xc_x0)[1],1)
                    sel_y = matrix( sel_y,dim(Xc_y0)[1],1)
                  }
                  
                  nu_dk = nu_hat[sel_x]
                  nu_yk = nu_y[sel_y]
                  n_xk=sum(sel_x)
                  n_yk=sum(sel_y)
                  
                  fdk=ecdf( nu_dk)
                  fyk=ecdf( nu_yk)
                  
                  if(length(c_var0)>1){
                    projh[k,] <- colMeans(quantile(nu_yk,fdk(nu_dk))*W_all_x1[sel_x,])
                    
                  }else{
                    projh[k,] <- mean(quantile(nu_yk,fdk(nu_dk))*W_all_x1[sel_x,])
                    
                  }
                  
                  if(length(c_var0)>1){
                    projh_5[k,] <- colMeans(quantile(nu_dk,fyk(nu_yk))*W_all_y1[sel_y,])
                  }else{
                    projh_5[k,] <- mean(quantile(nu_dk,fyk(nu_yk))*W_all_y1[sel_y,])
                    
                  }
                  
                }
                
                projh <- pt_details$prob%*%projh
                projh_5 <-  pt_details$prob%*%projh_5
                
                ABw = projh%*%Bw
                ma = ABw%*%AB
                
                ABw5= projh_5%*%Bw
              
                for(k in 1:length(values)){
                  
                  if(dimXc==1){
                    val =values[k,]
                    sel_x = (Xc_x0==val)
                    sel_y = (Xc_y0==val)
                  }else{
                    val = t(as.matrix(values[k,]))
                    sel_x = matrix(1,dim(Xc_x0)[1],1)
                    sel_y = matrix(1,dim(Xc_y0)[1],1)
                    for(ddd in 1:dimXc){
                      sel_x =  sel_x & (Xc_x0[,ddd]==val[ddd])
                      sel_y =  sel_y & (Xc_y0[,ddd]==val[ddd])
                    }
                    sel_x = matrix( sel_x,dim(Xc_x0)[1],1)
                    sel_y = matrix( sel_y,dim(Xc_y0)[1],1)
                  }
                  
                  nu_dk = nu_hat[sel_x]
                  nu_yk = nu_y[sel_y]
                  n_xk=sum(sel_x)
                  n_yk=sum(sel_y)
                  
                  sU = sort( nu_dk,decreasing = FALSE)
                  sY = sort(nu_yk,decreasing = FALSE)
                  eval_Y <- function(j){return( j/length(nu_yk))}
                  eval_eta <- function(j){return( j/length(nu_dk))}
                  d_j6k = c(0,cumsum(quantile(nu_dk,eval_Y(2:n_yk))*diff(sY)))
                  d_i4k = c(0,cumsum(quantile(nu_yk,eval_eta(2:n_xk))*diff(sU)))
                  
                  ranks_d = cbind(seq(1, n_xk),nu_dk)
                  ranks_d = cbind(seq(1, n_xk),ranks_d[order(nu_dk,decreasing = FALSE),])
                  ffk <- approxfun(ranks_d[,2],ranks_d[,1])
                  
                  ranks_y = cbind(seq(1, n_yk),nu_yk)
                  ranks_y = cbind(seq(1, n_yk),ranks_y[order(nu_yk,decreasing = FALSE),])
                  ffk_y <- approxfun(ranks_y[,2],ranks_y[,1])
                  
                  psi_7k <-  d_j6k[ffk_y(seq(1,n_yk))]
                  # Appendix B: E[psi_7 | g(W)=k] = 0. Center within the Y-cell.
                  psi_7k <- as.numeric(psi_7k) - weighted.mean(as.numeric(psi_7k), as.numeric(w_y[sel_y]))
                  psi_7[sel_y] <- psi_7k
                  
                  psi_5k <- d_i4k[ffk(seq(1,n_xk))]
                  # Appendix B: E[psi_5 | g(W)=k] = 0. Center within the X-cell.
                  psi_5k <- as.numeric(psi_5k) - weighted.mean(as.numeric(psi_5k), as.numeric((if (dataset == 1) p_w1 else w_x)[sel_x]))
                  psi_5[sel_x] <- psi_5k
                  
                  psi_4 [sel_x] =  ABw%*%t(W_all_x1[sel_x,]*nu_dk)

                  if(length(ma)>1){
                    infl3_2 = ma%*%t(Xnc_c[sel_x,-c(d+1)]*(eta_hat[sel_x]%*%matrix(1,1,dim(Xnc_c)[2]-1)))
                    psi_4[sel_x] = psi_4[sel_x]  - t(infl3_2)
                  }else{
                    infl3_2 =as.numeric(ma)*(eta_hat[sel_x])
                    psi_4[sel_x] = psi_4[sel_x]  - t(infl3_2)
                  }
                  psi_4[sel_x] = - psi_4[sel_x]
               
                  psi_6 [sel_y] =  - (ABw5%*%t(W_all_y1[sel_y,]*nu_yk))
                }
                
                # # c_var0 = paste0("X",1:dimW_all)
                # ############# psi5
                
                # #
                # # sig[d,j] = sqrt(ves)/sqrt(lambda*n_x)
                # #
                # #
                
                if(dataset==1){
                  psi_10 <-  - (eta_hat^2-denom)*ind*hull_point[d,j]
                  # Pooled Gram estimator and pooled cell probabilities induce
                  # (1-lambda) weight on psi_2_2 and psi_8, and lambda weight on psi_2_1 and psi_9
                  # in the aggregated influence functions (see corrected V_d^g formula, Appendix B).
                  if (isTRUE(pool)) {
                    psi_x <- psi_1 + (1-lambda) * psi_2_2 + psi_4 + psi_5 + (1-lambda) * psi_8 + psi_10
                    psi_y <- lambda * psi_2_1 + psi_3 + psi_6 + psi_7 + lambda * psi_9
                  } else {
                    # Non-pooled S_1-only: psi_2_2 & psi_8 drop out; psi_2_1 & psi_9 have coefficient 1.
                    psi_x <- psi_1 + psi_4 + psi_5 + psi_10
                    psi_y <- psi_2_1 + psi_3 + psi_6 + psi_7 + psi_9
                  }
                  
                  ves <-lambda * sum(psi_x ^ 2*p_w1) + (1 - lambda) * sum(psi_y^ 2*w_y)
                  ves <- ves -   (lambda * sum(psi_x*p_w1) ^ 2  +  (1 - lambda) * sum(psi_y*w_y)^2)
                }else{
                  
                  psi_10 <-  - (eta_hat^2-denom)*ind*hull_point[d,j]
                  # Pooled Gram estimator and pooled cell probabilities induce weights on psi_2_*, psi_8, psi_9.
                  if (isTRUE(pool)) {
                    psi_x <- psi_1 + (1-lambda) * psi_2_2 + psi_4 + psi_5 + (1-lambda) * psi_8 + psi_10
                    psi_y <- lambda * psi_2_1 + psi_3 + psi_6 + psi_7 + lambda * psi_9
                  } else {
                    # Non-pooled S_1-only: psi_2_2 & psi_8 drop out; psi_2_1 & psi_9 have coefficient 1.
                    psi_x <- psi_1 + psi_4 + psi_5 + psi_10
                    psi_y <- psi_2_1 + psi_3 + psi_6 + psi_7 + psi_9
                  }
                  ves <-lambda * sum(psi_x ^ 2*w_x)  + (1 - lambda) * sum(psi_y ^ 2*w_y) # +
                  # lambda*(1-lambda)*sum(psi_n^2* w_xy)
                  ves <- ves -   (lambda * sum(psi_x*w_x)  ^ 2  +  (1 - lambda) *sum(psi_y*w_y) ^2) #+
                  # lambda*(1-lambda)*sum(psi_n* w_xy)^2)
                  
                }
                
                ves0 <-    ves / c(denom) ^ 2
                sig[d,j] = sqrt(ves0)/sqrt(lambda*n_x)
                
                output_infl <- vector("list")
                output_infl[["lambda"]] <- lambda
                output_infl[["psi_x"]] <- psi_x
                output_infl[["psi_y"]] <- psi_y 
                output_infl[["w_x"]] <- w_x
                output_infl[["w_y"]] <- w_y
                output_infl[["denom"]] <- denom
                output_infl[["sig"]] <-  sig[d,j]
                
                output_influence[[index_infl]] <-output_infl
                index_infl = index_infl+1
                
              }
              
            }
          }
          
        }else if(discrete == TRUE && exact==2) {
          # ------------------------------------------------------------------
          # Sub-case (c): discrete-W path with K-means discretization based on
          # of the paper (heteroskedasticity-adaptive index). Consistency of
          # this data-driven partition is established in Theorem 5.
          # ------------------------------------------------------------------
          ## no Xc projection for this one, already done.
          
          Xnc_c = Xnc
          Y_c = Y
          Xc_y_c = cbind(rep(1, dim(Xc_y)[1], 1), Xc_y, Wc_y)
          Xc_x_c = cbind(rep(1, dim(Xc_x)[1], 1), Xc_x, Wc_x)
          
          n_x = dim(Xnc)[1]
          n_y = dim(Y)[1]
          
          W_all_y = cbind(Xc_y, Wc_y)
          W_all_x = cbind(Xc_x, Wc_x)
          
          c_var0 = paste0("X", 1:dimW_all)
          
          colnames(W_all_y) <-  c_var0
          colnames(W_all_x) <-  c_var0
          
          W_all_x1 = cbind(rep(1, n_x), W_all_x)
          W_all_y1 = cbind(rep(1, n_y), W_all_y)
          W_all_all = rbind(W_all_x1, W_all_y1)
          
          #####  split each coordinantes support for g(w) ####### => get discrete for each.
          ##### discretize if needed #########################################
          Xcurr = rbind(W_all_y, W_all_x)
          dim(Xcurr)
          colnames(Xcurr) <- c_var0
          
          if (K_sel > 0) {
            K = K_sel
          } else{
            # Rule: K = min(max(2, floor(N^expo)), |support(W)|).
            # Capping by the number of distinct W-combinations in the pooled sample
            # avoids the `kmeans()` "more centres than distinct points" crash when W
            # is finitely supported with few unique values.
            K <- max(2, floor(min(n_y,n_x)^expo))
            n_distinct_W <- nrow(unique(rbind(W_all_y, W_all_x)))
            K <- min(K, n_distinct_W)
          }
          
          if(O_only == TRUE){
            bounds_dim =  dim(Xnc)[2] 
          }else{
            bounds_dim =  dim(Xnc)[2] + dimXc
          }
          
          bounds = matrix(0,   bounds_dim, 2)
          
          #### !! here Xc_x and not the discrete one
          if (dimXc != 0) {
            Xnc_c = cbind(matrix(1, n_x, 1), Xnc , Xc_x)  ### to build the A matrix.
          } else{
            Xnc_c = cbind(matrix(1, n_x, 1), Xnc)  ### to build the A matrix.
          }
          
          #### when using the discretized version as W
          if (factor == TRUE) {
            dataY = as.data.frame(cbind(Y, Xc_y0, w_y))
            colnames(dataY) <- c("Y", "W", "w_y")
            dataY$W <- as.factor(dataY$W)
            
            dataY <-dataY %>% group_by(W) %>% mutate(
              nu_y = Y - sum(w_y * Y) / sum(w_y),
              projy = sum(w_y * Y) / sum(w_y)
            )
            nu_y = dataY$nu_y
            
            if (dataset == 1) {
              dataP <-as.data.frame(cbind(c(rep( 0, n_x ), rep(1, n_y)),  c(w_x,w_y) , rbind(Xc_x0, Xc_y0)))
              colnames(dataP) <- c("D", "w", "W")
              # data
              ##poids ?
              fit_w <-
                glm(stats::as.formula("D ~ W", env = environment()),
                  data = dataP,
                  family = "binomial",
                  weights = w
                )
              p_w1 <- predict(fit_w, data = W_all_all, type = "response")
              p_w1 <-   p_w1[1:n_x] / (1 -  p_w1[1:n_x])
              p_w1 <-   p_w1 * w_x / sum(p_w1 * w_x)
            } else{
              p_w1 = w_x
              
            }
            
          } else{
            
            dataY = as.data.frame(cbind(Y, W_all_y, w_y))
            colnames(dataY) <- c("Y", c_var0, "w_y")
            
            fit_y = lm(stats::as.formula(paste0("Y ~ ", paste0(c_var0, collapse = "+")), env = environment())  ,
                       weights = as.numeric(w_y),
                       data =    dataY)
            
            nu_y  = fit_y$residuals
            delta_y = fit_y$coefficients
            
            if (dataset == 1) {
              dataP <-
                as.data.frame(cbind(c(rep(0, n_x ), rep( 1, n_y)),   c(w_x,w_y) , W_all_all))
              colnames(dataP) <- c("D", "w", "1", c_var0)
              # data
              ##poids ?
              fit_w <-
                glm(
                  stats::as.formula(paste0("D ~ ", paste0(c_var0, collapse = "+")), env = environment()) ,
                  data = dataP,
                  family = "binomial",
                  weights = w
                )
              p_w1 <- predict(fit_w, data = W_all_all, type = "response")
              p_w1 <-   p_w1[1:n_x] / (1 -  p_w1[1:n_x])
              p_w1 <-   p_w1 * w_x / sum(p_w1 * w_x)
            } else{
              p_w1 = w_x
              
            }
            
          }
          
          ######### adapted clustering
          
          abs_nu_y = abs(nu_y)
          
          ##### Step 1
          if (factor == TRUE) {
            data_abs = as.data.frame(cbind(abs_nu_y, Xc_y0, w_y))
            colnames(data_abs) <- c("anu_y", "W", "w_y")
            data_abs$W <- as.factor(data_abs$W)
            
            data_abs <-data_abs %>% group_by(W) %>% mutate(
              nu_abs_nu_y = abs_nu_y - sum(w_y * abs_nu_y) / sum(w_y),
              proj_abs_nu_y = sum(w_y * abs_nu_y) / sum(w_y)
            )
            
          } else{
            
            data_abs = as.data.frame(cbind(abs_nu_y, W_all_y, w_y))
            colnames(data_abs) <- c("anu_y", c_var0, "w_y")
            
            fit_abs = lm(stats::as.formula(paste0("anu_y ~ ", paste0(c_var0, collapse = "+")), env = environment())  ,
                         weights = as.numeric(w_y),
                         data =    data_abs)
            
          }
          
          d = 1
          for (d in 1:bounds_dim) {
            ### XXXX add a for loop
            
            W_all_y_disc = as.matrix(W_all_y[,1])
            W_all_x_disc =  as.matrix(W_all_x[,1])
            
            #### regression with weights P(W), last case of 2.3.2
            fit_d0 = lm(Xnc_c[, (d + 1)] ~ Xnc_c[, -c(d + 1)] - 1  , weights =  as.numeric(p_w1))
            
            eta_d  = fit_d0$residuals
            
            if (factor == TRUE) {
              dataX = as.data.frame(cbind(eta_d , Xc_x0, w_x,     p_w1))
              colnames(dataX) <- c("eta_d", "W", "w_x", "p_w")
              dataX$W <- as.factor(dataX$W)
              
              if (dataset == 1) {
                dataX <- dataX %>% group_by(W) %>% mutate(nu_d = eta_d - sum(p_w * eta_d)/sum(p_w))
                nu_d = dataX$nu_d
                dataXs <- dataX[, c("eta_d", "W", "w_x", "nu_d", "p_w")] %>% group_by(W) %>% summarise(
                  projd =  sum(p_w * eta_d) / sum(p_w),
                  projd2 =  sum(p_w *eta_d ^ 2) / sum(p_w)
                )
                
              } else{
                dataX <-
                  dataX %>% group_by(W) %>% mutate(nu_d = eta_d - sum(w_x * eta_d) / sum(w_x))
                nu_d = dataX$nu_d
                dataXs <-
                  dataX[, c("eta_d", "W", "w_x", "nu_d")] %>% group_by(W) %>% summarise(
                    projd =  sum(w_x * eta_d) / sum(w_x),
                    projd2 =  sum(w_x *
                                    eta_d ^ 2) / sum(w_x)
                  )
              }
              
              dataYs <- dataY[, c("Y", "W", "w_y", "nu_y")] %>% group_by(W) %>% summarise(projy =  sum(w_y *
                                                                                                         Y) / sum(w_y))
              dataXss = inner_join(dataXs,  dataYs, by = "W")
              
              dataWsy = inner_join(dataY[, c("W", "w_y")],  dataXss, by =
                                     "W")
              dataWsx = inner_join(dataX[, c("W", "w_x", "p_w")],  dataXss, by =
                                     "W")
              
              if (dataset == 1) {
                
                off = sum(dataWsy$projy * dataWsy$projd * t(dataWsy$w_y),
                          na.rm = T)
                denom = sum(dataWsy$projd2 * t(dataWsy$w_y), na.rm = T)
              } else{
                off = sum(dataWsx$projy * dataWsx$projd * w_xy[1:dim(dataX)[1]], na.rm =T) +
                  sum(dataWsy$projy * dataWsy$projd * w_xy[(dim(dataX)[1] + 1):(dim(dataX)[1] + dim(dataY)[1])], na.rm = T)
                
                denom = sum(dataWsx$projd2 * w_xy[1:dim(dataX)[1]], na.rm= T) +
                  sum(dataWsy$projd2 *  w_xy[(dim(dataX)[1] + 1):(dim(dataX)[1] + dim(dataY)[1])], na.rm = T)
              }
              
            } else{
              
              dataX = as.data.frame(cbind(eta_d, W_all_x, p_w1))
              colnames(dataX) <- c("eta_d", c_var0, "w_x")
              
              fit_d = lm(
                stats::as.formula(paste0("eta_d ~ ", paste0(c_var0, collapse = "+")), env = environment())  ,
                data =    dataX,
                weights = w_x
              )
              
              nu_d  = fit_d$residuals
              delta_d = fit_d$coefficients
              
              if (dataset == 1) {
                V = t(W_all_y1) %*% (W_all_y1 * (w_y %*% matrix(1, 1, 1 +dim(W_all_y)[2])))
              } else{
                V = t(W_all_all) %*% (W_all_all *    w_xy %*% matrix(1, 1, dim(W_all_all)[2]) )
              }
              
              off = c((t(delta_d) %*% V) %*% delta_y)
              
              if (dataset == 1) {
                denom = sum(eta_d ^ 2 * p_w1 , na.rm = T)
              } else{
                denom = sum(eta_d ^ 2 * w_x , na.rm = T)
              }
              
            }
            
            ###################################################################3
            ######### adapted clustering
            
            abs_nu_d = abs(nu_d)
            
            ##### Step 1
            if (factor == TRUE) {
              data_abs_d = as.data.frame(cbind(abs_nu_d, W_all_x, w_x))
              colnames(data_abs_d) <- c("anu_d", "W", "w_x")
              data_abs_d$W <- as.factor(data_abs_d$W)
              
              data_abs_d <-data_abs_d %>% group_by(W) %>% mutate(
                nu_abs_nu_d_x = abs_nu_d - sum(w_x * abs_nu_d) / sum(w_x),
                proj_abs_nu_d_x = sum(w_x * abs_nu_d) / sum(w_x)
              )
              
            } else{
              
              data_abs_d = as.data.frame(cbind(abs_nu_d, W_all_x, w_x))
              colnames(data_abs_d) <- c("anu_d", c_var0, "w_x")
              
              fit_abs_d = lm(stats::as.formula(paste0("anu_d ~ ", paste0(c_var0, collapse = "+")), env = environment())  ,
                             weights = as.numeric(w_x),
                             data =    data_abs_d)
              
            }
            
            if (factor == TRUE) {
              proj_y_by_cell <- tapply(data_abs$proj_abs_nu_y, data_abs$W, function(z) z[1L])
              proj_d_by_cell <- tapply(data_abs_d$proj_abs_nu_d_x, data_abs_d$W, function(z) z[1L])
              cell_codes <- c(as.character(Xc_y0[, 1]), as.character(Xc_x0[, 1]))
              nu_abs_nu_y <- as.numeric(proj_y_by_cell[cell_codes])
              nu_abs_nu_d <- as.numeric(proj_d_by_cell[cell_codes])
              if (anyNA(nu_abs_nu_y) || anyNA(nu_abs_nu_d)) {
                stop("Adapted clustering: a factor cell is absent from one of the samples.")
              }
            } else {
              # Eq.(6) delta indices: fitted conditional MEANS, not abs values.
              # Both fits were already computed by the original Eq.(7) path.
              # For original "eq7", preserve the old scale-index code.
              if (identical(cluster_method, "eq6_delta")) {
                nu_abs_nu_y = predict(fit_y, newdata=as.data.frame(Xcurr))
                nu_abs_nu_d = predict(fit_d, newdata=as.data.frame(Xcurr))
              } else {
                nu_abs_nu_y = predict(fit_abs,newdata=as.data.frame(Xcurr))
                nu_abs_nu_d = predict(fit_abs_d,newdata=as.data.frame(Xcurr))
              }
            }
            
            Xcurr_res = cbind(nu_abs_nu_y, nu_abs_nu_d)

            if (eq6_g && !is.null(fixed_g_spec)) {
              # The SAME reference rule as the point estimator. No refitting.
              fixed_labels <- rcb_eq6_fixed_g_assign(Xcurr, fixed_g_spec)
              K <- nrow(as.matrix(fixed_g_spec$centers))
              W_all_y_disc[,1] <- fixed_labels[seq_len(n_y)]
              W_all_x_disc[,1] <- fixed_labels[n_y + seq_len(n_x)]
              if (any(tabulate(W_all_y_disc[,1],nbins=K) < 2L) ||
                  any(tabulate(W_all_x_disc[,1],nbins=K) < 2L))
                stop("Reference fixed-g partition has a cell with <2 observations")
            } else {
              Xcurr_res = cbind(nu_abs_nu_y, nu_abs_nu_d)
              
              # Additional K cap: Xcurr_res can have far fewer distinct rows
              # than |support(W)| when the OLS predictions of |nu_Y| and |nu_d|
              # on W collapse (e.g., location-scale DGPs, where the residual
              # scale does not vary with W). Cap K by the actual number of
              # distinct rows in Xcurr_res to avoid the "more centres than
              # distinct points" crash.
              n_distinct_Xres <- nrow(unique(round(Xcurr_res, 12)))
              K <- min(K, n_distinct_Xres)
              
              set.seed(2)
              redo =1
              nb_redo = 1
              ##### Step 3
              while (redo==1){
                # Cap K again inside the redo loop, since the ceiling(2) below
                # can push K above n_distinct_Xres in the degenerate case.
                K = max(ceiling(K/1.5^(nb_redo-1)),2)
                K = min(K, n_distinct_Xres)
                if (K < 2) {
                  # Degenerate case: Xcurr_res has fewer than 2 distinct rows,
                  # so K-means is not meaningful. Assign everyone to a single
                  # cluster and exit the redo loop.
                  cl <- list(cluster = rep(1L, n_x + n_y))
                  W_all_y_disc[,1] = 1L
                  W_all_x_disc[,1] = 1L
                  redo = 0
                  next
                }
                (cl <- kmeans(Xcurr_res, K))
                
                W_all_y_disc[,1] = as.numeric(cl$cluster[1:n_y])
                W_all_x_disc[,1] = as.numeric(cl$cluster[(1 + n_y):(n_y + n_x)])
                redo =0
                for( kk in 1:K){
                  if(sum( W_all_y_disc==kk) <2 | sum( W_all_x_disc==kk)<2){
                    redo =1
                    nb_redo =   nb_redo + 1
                  }
                }
                
              }
              
            }

            Ldatad <- as.data.frame(cbind(Y, W_all_y_disc))
            colnames(Ldatad) <- c("Y", "X1")
            Rdatad <- as.data.frame(cbind(Xnc, W_all_x_disc))
            nc_var0 = paste0("Xnc", 1:dim(Xnc)[2])
            colnames(Rdatad) <- c(nc_var0,  "X1")
            
            values = as.matrix(Rdatad[!duplicated(Rdatad[,"X1"]),c_var0[1]])
            refs0 = NULL
            for (j in 1:dim(values)[1]) {
              if (sum(values[j,] == 0) == (dim(values)[2] - 1)) {
                refs0 = c(refs0, j)
              }
            }
            
            prob = matrix(0, 1, dim(values)[1])
            boundsxc = matrix(NA, dim(values)[1], 2)
            
            res0 <- lapply(
              1:length(values),
              loop_EMD,
              dimXc=1,
              values,
              eta_d,
              Y,
              w_x,
              w_y,
              W_all_x_disc,
              W_all_y_disc,
              Xnc,
              if (eq6_g) eta_d else nu_d,
              if (eq6_g) Y else nu_y,
              dataset,
              pool,
              lambda
            )
            # end.time  - start.time
            
            for (k in 1:length(values)) {
              prob[k] <- as.numeric(res0[[k]][[2]])
              boundsxc[k, ] <- c(res0[[k]][[1]])
            }
            prob <- unlist(prob)
            prob <- prob / sum(prob, na.rm = T)
            
            bounds[d, ] = c(if (eq6_g) 0 else -off, if (eq6_g) 0 else off) + colSums(boundsxc * (t(prob) %*%
                                                               matrix(1, 1, 2)), na.rm = T)
            bounds[d, 1] = -bounds[d, 1]
            bounds[d, ] = bounds[d, ] / denom #sum(w_x*eta_d^2)
            # Optional diagnostic: the point path and IF path must reconstruct
            # the SAME Eq.(6) cell transports; the Eq.(7) path is unaffected.
            if (eq6_g && identical(Sys.getenv("EQ6_CHECK_POINT_IF", "0"), "1")) {
              gap <- max(abs(as.numeric(bounds[d, ]) - as.numeric(hull_point[d, ])))
              tol <- 1e-8 * (1 + max(abs(as.numeric(hull_point[d, ]))))
              if (!is.finite(gap) || gap > tol)
                stop(sprintf("Eq.(6) point/IF cell-transport mismatch, d=%d: gap=%.9g, tolerance=%.9g", d, gap, tol))
            }
            
            #### psi 8, psi 9
            pt_details <- as.data.frame(cbind(boundsxc,t(prob),values))
            colnames(pt_details) <- c("LB","UB","prob","W")
            pt_details$W <- as.factor(pt_details$W)
            
            dataX_1 = cbind( dataX,  W_all_x_disc)
            colnames( dataX_1)[dim( dataX_1)[2]] <- "W"
            dataX_1$W <- as.factor(dataX_1$W)
            dataX_1 <- left_join(  dataX_1, pt_details, by = "W")
            
            dataY_1 = cbind( dataY,  W_all_y_disc)
            colnames( dataY_1)[dim( dataY_1)[2]] <- "W"
            dataY_1$W <- as.factor(dataY_1$W)
            dataY_1 <- left_join(  dataY_1, pt_details, by = "W")
            
            j=1
            for(j in 1:2){
              
              if(j == 1){
                ind = -1
                
                psi_8 <- matrix(0,dim(dataX_1)[1],1)
                psi_9 <- matrix(0,dim(dataY_1)[1],1)
                for(k in 1:length(values)){
                  psi_8 <- psi_8 +  pt_details$LB[k]*(1*(dataX_1$W==values[k]) -pt_details$prob[k])
                  psi_9 <- psi_9 +  pt_details$LB[k]*(1*(dataY_1$W==values[k]) -pt_details$prob[k])
                }
                
              }else{
                ind = 1
                
                psi_8 <- matrix(0,dim(dataX_1)[1],1)
                psi_9 <- matrix(0,dim(dataY_1)[1],1)
                for(k in 1:length(values)){
                  psi_8 <- psi_8 +  pt_details$UB[k]*(1*(dataX_1$W==values[k]) -pt_details$prob[k])
                  psi_9 <- psi_9 +  pt_details$UB[k]*(1*(dataY_1$W==values[k]) -pt_details$prob[k])
                }
                
              }
              
              eta_hat = eta_d *ind
              nu_hat = nu_d *ind
              
              predy <- predict(  fit_y,newdata= as.data.frame(W_all_x))
              mat1= t(W_all_x1)%*%(Xnc_c[,-c(d+1)]*(p_w1%*%matrix(1,1,dim(Xnc_c)[2]-1)))
              psi1_1 =   nu_hat* predy
              # Gram-matrix influence functions: center unweighted observation-level
              # products using the empirical measure. Weights enter again ONLY in Var_w.
              gram_x <- as.numeric(t(ind * delta_d %*% t(W_all_x1)) *
                                   t(delta_y %*% t(W_all_x1)))
              gram_y <- as.numeric(t(ind * delta_d %*% t(W_all_y1)) *
                                   t(delta_y %*% t(W_all_y1)))
              gram_wx <- if (dataset == 1) p_w1 else w_x
              psi_2_2 <- gram_x - sum(gram_wx * gram_x)
              psi_2_1 <- gram_y - sum(w_y * gram_y)
              
              B = MASS::ginv(t(Xnc_c[,-c(d+1)])%*%(Xnc_c[,-c(d+1)]*(p_w1%*%matrix(1,1,dim(Xnc_c)[2]-1))))
              AB = mat1%*%B
              if((dim(AB)[1])>1){
                infl1_2 = AB%*%t(Xnc_c[,-c(d+1)]*(eta_hat%*%matrix(1,1,dim(Xnc_c)[2]-1)))
                infl1_2 = delta_y%*%infl1_2
                psi1_2 = - t(infl1_2)
              }else{
                infl1_2 = as.numeric(AB)*eta_hat
                psi1_2 = -infl1_2
              }
              
              psi_1 = psi1_1 + psi1_2 # +  psi1_3
              
              predd <- predict(  fit_d,newdata= as.data.frame(W_all_y))
              psi_3 =  ind* predd *nu_y
              
              psi_7 <- matrix(0,n_y,1)
              psi_5 <- matrix(0,n_x,1)
              
              psi_4 <- matrix(0,n_x,1)
              psi_6 <- matrix(0,n_y,1)
              
              if (isTRUE(pool)) {
                # Pooled Gram estimator per Section 4.1.2 of the paper.
                Bw = MASS::ginv( lambda * t(W_all_y1) %*% (as.matrix(W_all_y1) * (w_y %*% matrix(1,1,dim(W_all_y1)[2]))) + 
                           (1 - lambda) * t(W_all_x1) %*% (as.matrix(W_all_x1) * (p_w1 %*% matrix(1,1,dim(W_all_x1)[2]))) )
              } else {
                # Non-pooled: S_1-only Gram.
                Bw = MASS::ginv( t(W_all_y1) %*% (as.matrix(W_all_y1) * (w_y %*% matrix(1,1,dim(W_all_y1)[2]))) )
              }
              
              k=2
              
              # Eq(6) Appendix B: FWL projection T_{-1}, NOT the W regressors.
          # The original Eq(7) regression projections and transport loop remain
          # below and are executed unmodified when eq6_g is FALSE.
          if (eq6_g) {
            T_minus_eq6 <- Xnc_c[, -c(d+1), drop=FALSE]
            B_eq6 <- MASS::ginv(crossprod(T_minus_eq6, T_minus_eq6 * as.numeric(p_w1)))
            ehk_tm <- matrix(0, length(values), ncol(T_minus_eq6))
          }
          # Original cumulative-quantile IF, with conditional survey weights.
              # No dual-potential coupling is used. Preserve projections by cell.
              projh   <- matrix(NA_real_, length(values), ncol(W_all_x1))
              projh_5 <- matrix(NA_real_, length(values), ncol(W_all_y1))
              psi_7 <- numeric(n_y); psi_5 <- numeric(n_x)
              psi_4 <- numeric(n_x); psi_6 <- numeric(n_y)
              # Audit-only arrays. Preserve the production IF and point estimator.
              rcb_trace_on <- isTRUE(get0("PISA_IF_TRACE_ONEFIT", ifnotfound=FALSE, inherits=TRUE))
              if (rcb_trace_on) {
                rcb_raw_wx <- numeric(n_x); rcb_raw_wy <- numeric(n_y)
                rcb_raw_ux <- numeric(n_x); rcb_raw_uy <- numeric(n_y)
                rcb_cent_ux <- numeric(n_x); rcb_cent_uy <- numeric(n_y)
                rcb_reg_ux <- numeric(n_x); rcb_reg_uy <- numeric(n_y)
              }
              for (k in seq_along(values)) {
                val <- values[k]
                sel_x <- as.vector(W_all_x_disc == val)
                sel_y <- as.vector(W_all_y_disc == val)
                if (sum(sel_x) < 2L || sum(sel_y) < 2L)
                  stop("K-means IF: fewer than two observations in a cell")

                nu_dk <- as.numeric(if (eq6_g) eta_d[sel_x] else nu_d[sel_x]) * ind
                nu_yk <- as.numeric(if (eq6_g) Y[sel_y] else nu_y[sel_y])
                wx_k <- as.numeric(w_x[sel_x])
                wy_k <- as.numeric(w_y[sel_y])
                if (length(nu_dk) != length(wx_k) || length(nu_yk) != length(wy_k) ||
                    any(!is.finite(c(nu_dk, nu_yk, wx_k, wy_k))) ||
                    any(wx_k <= 0) || any(wy_k <= 0))
                  stop("K-means IF: invalid cell values/weights")
                px <- wx_k/sum(wx_k); py <- wy_k/sum(wy_k)

                # Weighted versions of the original ecdf()/quantile() mapping.
                fdk <- rcb_original_weighted_ecdf(nu_dk, px)
                fyk <- rcb_original_weighted_ecdf(nu_yk, py)
                qdk <- function(p) rcb_original_weighted_quantile(nu_dk, px, p)
                qyk <- function(p) rcb_original_weighted_quantile(nu_yk, py, p)
                mapped_y <- qyk(fdk(nu_dk))
                mapped_x <- qdk(fyk(nu_yk))
                if (eq6_g) {
                  # The same original mapped quantile is h_k(eta_d) in psi_2.
                  # p_k is the same pooled cell mass as in loop_EMD().
                  p_xk <- sum(as.numeric(p_w1)[sel_x])
                  ehk_tm[k, ] <- as.numeric(crossprod(
                    T_minus_eq6[sel_x, , drop=FALSE],
                    as.numeric(p_w1)[sel_x] * mapped_y)) / p_xk
                }
                projh[k, ] <- colSums(W_all_x1[sel_x, , drop=FALSE] *
                                      as.numeric(px * mapped_y))
                projh_5[k, ] <- colSums(W_all_y1[sel_y, , drop=FALSE] *
                                        as.numeric(py * mapped_x))

                # Original d_j6k and d_i4k cumulative-sum construction.
                # Ordering indices replace the fragile rank interpolation;
                # equal values receive a common potential automatically.
                od <- order(nu_dk, seq_along(nu_dk))
                oy <- order(nu_yk, seq_along(nu_yk))
                sU <- nu_dk[od]; sY <- nu_yk[oy]
                cdf_d <- cumsum(px[od]); cdf_y <- cumsum(py[oy])
                d_j6k <- c(0, cumsum(qdk(cdf_y[-length(cdf_y)]) * diff(sY)))
                d_i4k <- c(0, cumsum(qyk(cdf_d[-length(cdf_d)]) * diff(sU)))
                psi_7k <- numeric(length(sY)); psi_7k[oy] <- d_j6k
                psi_5k <- numeric(length(sU)); psi_5k[od] <- d_i4k
                # Conditional centering; IF observation-scale convention retained.
                psi_7k <- psi_7k - sum(py * psi_7k)
                psi_5k <- psi_5k - sum(px * psi_5k)
                psi_7[sel_y] <- psi_7k
                psi_5[sel_x] <- psi_5k

                if (rcb_trace_on) {
                  # Original ecdf/quantile/cumsum construction, using equal
                  # within-cell masses and R's default interpolated quantile.
                  # Nuisance estimates, g(W), pooled Gram, and remaining IF
                  # contributions are IDENTICAL in all versions.
                  nx0 <- length(nu_dk); ny0 <- length(nu_yk)
                  old_dy <- c(0, cumsum(as.numeric(stats::quantile(
                    nu_dk, probs=seq.int(2L,ny0)/ny0, names=FALSE)) * diff(sY)))
                  old_dx <- c(0, cumsum(as.numeric(stats::quantile(
                    nu_yk, probs=seq.int(2L,nx0)/nx0, names=FALSE)) * diff(sU)))
                  old_uy <- numeric(ny0); old_uy[oy] <- old_dy
                  old_ux <- numeric(nx0); old_ux[od] <- old_dx
                  rcb_raw_ux[sel_x] <- old_ux
                  rcb_raw_uy[sel_y] <- old_uy
                  rcb_cent_ux[sel_x] <- old_ux - sum(px*old_ux)
                  rcb_cent_uy[sel_y] <- old_uy - sum(py*old_uy)
                  rcb_raw_wx[sel_x] <- psi_5k + sum(px*{tmp <- numeric(nx0); tmp[od] <- d_i4k; tmp})
                  rcb_raw_wy[sel_y] <- psi_7k + sum(py*{tmp <- numeric(ny0); tmp[oy] <- d_j6k; tmp})

                  old_mapped_y <- as.numeric(stats::quantile(nu_yk,
                    probs=stats::ecdf(nu_dk)(nu_dk), names=FALSE))
                  old_mapped_x <- as.numeric(stats::quantile(nu_dk,
                    probs=stats::ecdf(nu_yk)(nu_yk), names=FALSE))
                  proj_old_x <- colMeans(W_all_x1[sel_x,,drop=FALSE] * old_mapped_y)
                  proj_old_y <- colMeans(W_all_y1[sel_y,,drop=FALSE] * old_mapped_x)
                  old_ABw <- matrix(proj_old_x,nrow=1L) %*% Bw
                  old_ma <- old_ABw %*% AB
                  old_ABw5 <- matrix(proj_old_y,nrow=1L) %*% Bw
                  old_rx <- as.numeric(old_ABw %*% t(
                    W_all_x1[sel_x,,drop=FALSE] * nu_dk))
                  if (length(old_ma)>1L) {
                    old_adj <- as.numeric(old_ma %*% t(
                      Xnc_c[sel_x,-c(d+1),drop=FALSE] *
                      (eta_hat[sel_x] %*% matrix(1,1,ncol(Xnc_c)-1L))))
                  } else {
                    old_adj <- as.numeric(old_ma) * as.numeric(eta_hat[sel_x])
                  }
                  rcb_reg_ux[sel_x] <- -(old_rx-old_adj)
                  rcb_reg_uy[sel_y] <- -as.numeric(old_ABw5 %*% t(
                    W_all_y1[sel_y,,drop=FALSE] * nu_yk))
                }

                # Preserve ORIGINAL per-cell regression projection structure.
                ABw <- matrix(projh[k, ], nrow=1L) %*% Bw
                ma <- ABw %*% AB
                ABw5 <- matrix(projh_5[k, ], nrow=1L) %*% Bw
                psi_4[sel_x] <- as.numeric(
                  ABw %*% t(W_all_x1[sel_x, , drop=FALSE] * nu_dk))
                if (length(ma) > 1L) {
                  infl3_2 <- ma %*% t(Xnc_c[sel_x, -c(d+1), drop=FALSE] *
                                      (eta_hat[sel_x] %*%
                                       matrix(1, 1, ncol(Xnc_c)-1L)))
                  psi_4[sel_x] <- psi_4[sel_x] - as.numeric(infl3_2)
                } else {
                  psi_4[sel_x] <- psi_4[sel_x] -
                    as.numeric(ma) * as.numeric(eta_hat[sel_x])
                }
                psi_4[sel_x] <- -psi_4[sel_x]
                psi_6[sel_y] <- -as.numeric(
                  ABw5 %*% t(W_all_y1[sel_y, , drop=FALSE] * nu_yk))
              }

              if(dataset==1){
                # Eq.(7) sign convention: for the lower endpoint, scores
                # describe the transport of -eta_d *before* the final sign flip.
                # This changes no variance: the lower Eq.(6) IF is the negative
                # of the former signed-bound IF (upper IF is unchanged).
                psi_10 <- - (eta_hat^2-denom)*ind*hull_point[d,j]
                if (eq6_g) {
                  # Appendix B: exactly six terms. No Eq.(7) nu projections.
                  c_eq6 <- as.numeric(t(as.numeric(pt_details$prob)) %*% ehk_tm) %*% B_eq6
                  # The Eq.(6) FWL score uses eta_hat = ind*eta_d, as in
                  # Eq.(7). The transport and cell-mass scores already use
                  # the -eta_d orientation for the lower bound.
                  psi_2_eq6 <- -as.numeric(T_minus_eq6 %*% t(c_eq6)) * as.numeric(eta_hat)
                  if (isTRUE(pool)) {
                    psi_x <- psi_2_eq6 + psi_5 + (1-lambda)*psi_8 + psi_10
                    psi_y <- psi_7 + lambda*psi_9
                  } else {
                    psi_x <- psi_2_eq6 + psi_5 + psi_10
                    psi_y <- psi_7 + psi_9
                  }
                } else {
                # Pooled Gram estimator and pooled cell probabilities induce
                # (1-lambda) weight on psi_2_2 and psi_8, and lambda weight on psi_2_1 and psi_9
                # in the aggregated influence functions (see corrected V_d^g formula, Appendix B).
                if (isTRUE(pool)) {
                  psi_x <- psi_1 + (1-lambda) * psi_2_2 + psi_4 + psi_5 + (1-lambda) * psi_8 + psi_10
                  psi_y <- lambda * psi_2_1 + psi_3 + psi_6 + psi_7 + lambda * psi_9
                } else {
                  # Non-pooled S_1-only: psi_2_2 & psi_8 drop out; psi_2_1 & psi_9 have coefficient 1.
                  psi_x <- psi_1 + psi_4 + psi_5 + psi_10
                  psi_y <- psi_2_1 + psi_3 + psi_6 + psi_7 + psi_9
                }
                
                } # end eq7/eq6 IF choice
                ves <-lambda * sum(psi_x ^ 2*p_w1) + (1 - lambda) * sum(psi_y^ 2*w_y)
                ves <- ves -   (lambda * sum(psi_x*p_w1) ^ 2  +  (1 - lambda) * sum(psi_y*w_y)^2)
              }else{
                
                # Eq.(7) sign convention: for the lower endpoint, scores
                # describe the transport of -eta_d *before* the final sign flip.
                # This changes no variance: the lower Eq.(6) IF is the negative
                # of the former signed-bound IF (upper IF is unchanged).
                psi_10 <- - (eta_hat^2-denom)*ind*hull_point[d,j]
                if (eq6_g) {
                  # Appendix B: exactly six terms. No Eq.(7) nu projections.
                  c_eq6 <- as.numeric(t(as.numeric(pt_details$prob)) %*% ehk_tm) %*% B_eq6
                  # The Eq.(6) FWL score uses eta_hat = ind*eta_d, as in
                  # Eq.(7). The transport and cell-mass scores already use
                  # the -eta_d orientation for the lower bound.
                  psi_2_eq6 <- -as.numeric(T_minus_eq6 %*% t(c_eq6)) * as.numeric(eta_hat)
                  if (isTRUE(pool)) {
                    psi_x <- psi_2_eq6 + psi_5 + (1-lambda)*psi_8 + psi_10
                    psi_y <- psi_7 + lambda*psi_9
                  } else {
                    psi_x <- psi_2_eq6 + psi_5 + psi_10
                    psi_y <- psi_7 + psi_9
                  }
                } else {
                # Pooled Gram estimator and pooled cell probabilities induce weights on psi_2_*, psi_8, psi_9.
                if (isTRUE(pool)) {
                  psi_x <- psi_1 + (1-lambda) * psi_2_2 + psi_4 + psi_5 + (1-lambda) * psi_8 + psi_10
                  psi_y <- lambda * psi_2_1 + psi_3 + psi_6 + psi_7 + lambda * psi_9
                } else {
                  # Non-pooled S_1-only: psi_2_2 & psi_8 drop out; psi_2_1 & psi_9 have coefficient 1.
                  psi_x <- psi_1 + psi_4 + psi_5 + psi_10
                  psi_y <- psi_2_1 + psi_3 + psi_6 + psi_7 + psi_9
                }
                } # end eq7/eq6 IF choice
                ves <-lambda * sum(psi_x ^ 2*w_x)  + (1 - lambda) * sum(psi_y ^ 2*w_y) # +
                # lambda*(1-lambda)*sum(psi_n^2* w_xy)
                ves <- ves -   (lambda * sum(psi_x*w_x)  ^ 2  +  (1 - lambda) *sum(psi_y*w_y) ^2) #+
                # lambda*(1-lambda)*sum(psi_n* w_xy)^2)
                ves 
              }
              
              ves0 <-    ves / c(denom)^2
              sig[d,j] = sqrt(ves0)/sqrt(lambda*n_x)
              
              output_infl <- vector("list")
              output_infl[["lambda"]] <- lambda
              output_infl[["psi_x"]] <- psi_x
              output_infl[["psi_y"]] <- psi_y 
              output_infl[["w_x"]] <- w_x
              output_infl[["w_y"]] <- w_y
              output_infl[["denom"]] <- denom
              # Diagnostic ONLY: export the six already-computed Appendix B
              # summands, with exactly the factors used in psi_x and psi_y.
              # Disabled in ordinary estimation; does not alter any IF value.
              if (eq6_g && identical(Sys.getenv("EQ6_BOOT_EXPOSE_IF", "0"), "1")) {
                output_infl[["eq6_components"]] <- list(
                  psi_2  = list(x=as.numeric(psi_2_eq6), y=numeric(n_y)),
                  psi_5  = list(x=as.numeric(psi_5), y=numeric(n_y)),
                  psi_7  = list(x=numeric(n_x), y=as.numeric(psi_7)),
                  psi_8  = list(x=as.numeric(
                              (if (isTRUE(pool)) (1-lambda) else 0) * psi_8),
                                y=numeric(n_y)),
                  psi_9  = list(x=numeric(n_x), y=as.numeric(
                              (if (isTRUE(pool)) lambda else 1) * psi_9)),
                  psi_10 = list(x=as.numeric(psi_10), y=numeric(n_y))
                )
              }
              if (isTRUE(keep_fixed_g)) {
                output_infl[["fixed_g_x"]] <- as.integer(W_all_x_disc[,1])
                output_infl[["fixed_g_y"]] <- as.integer(W_all_y_disc[,1])
              }
              if (rcb_trace_on) {
                # Recombine against the PRODUCTION complete IF, changing only
                # transport and (optionally) the conditional regression projection.
                # This avoids any estimator/K-means/nuisance refitting.
                rcb_variants <- if (isTRUE(get0("PISA_IF_TRACE_BD_ONLY", ifnotfound=FALSE, inherits=TRUE))) {
                  list(
                    original_centered=list(tx=rcb_cent_ux,ty=rcb_cent_uy,
                      rx=rcb_reg_ux,ry=rcb_reg_uy),
                    weighted_centered_original_projection=list(
                      tx=as.numeric(psi_5),ty=as.numeric(psi_7),
                      rx=rcb_reg_ux,ry=rcb_reg_uy)
                  )
                } else list(
                  original_uncentered=list(tx=rcb_raw_ux,ty=rcb_raw_uy,
                    rx=rcb_reg_ux,ry=rcb_reg_uy),
                  original_centered=list(tx=rcb_cent_ux,ty=rcb_cent_uy,
                    rx=rcb_reg_ux,ry=rcb_reg_uy),
                  original_centered_current_projection=list(
                    tx=rcb_cent_ux,ty=rcb_cent_uy,
                    rx=as.numeric(psi_4),ry=as.numeric(psi_6)),
                  weighted_centered_original_projection=list(
                    tx=as.numeric(psi_5),ty=as.numeric(psi_7),
                    rx=rcb_reg_ux,ry=rcb_reg_uy),
                  weighted_uncentered=list(tx=rcb_raw_wx,ty=rcb_raw_wy,
                    rx=as.numeric(psi_4),ry=as.numeric(psi_6)),
                  weighted_centered=list(tx=as.numeric(psi_5),ty=as.numeric(psi_7),
                    rx=as.numeric(psi_4),ry=as.numeric(psi_6)))
                output_infl[["trace_variants"]] <- lapply(rcb_variants,function(v) {
                  list(psi_x=as.numeric(psi_x)-as.numeric(psi_5)-as.numeric(psi_4)+v$tx+v$rx,
                       psi_y=as.numeric(psi_y)-as.numeric(psi_7)-as.numeric(psi_6)+v$ty+v$ry)
                })
              }
              output_infl[["sig"]]   <-  sig[d,j]
              
              output_influence[[index_infl]] <-output_infl
              index_infl = index_infl+1
              
            }
            
          }
          
        }
        
        # #
        
        # # c_var0 = "X_c"
        # #   ########################## get only the ones with sufficiently enougth data #######
        # # unchanged = TRUE
        #   # table(Rdatad$Xc)
        #         values_tab[j, 3] >= (0.0001/100 * (dim(Rdatad)[1] +  dim(Ldatad)[1]))) {
        # # j=2
        #     # sum(sel_x)
        #   Xc_x0[sel_x] = ind
        #   Xc_y0[sel_y] = ind
        # # length(Rdatad[,"Xnc"])
        # # dim(Xc_x0)
        # #   #########################################################################################
        #   #### !! here Xc_x and not the discrete one
        #   # cbind( Xc_x, Xc_x0)
        #   # table(Xc_x)
        #       #####
        #       # 
        #       # 
        #       ######
        #       sig[p,j] = sqrt(ves)/sqrt(lambda*n_x)
        
      }
      
      ind_p = 1
      for(p in 1:(dim(hull_point)[1])){
        
        if( dimW_all ==0){
          mat_varb_out_unc_asn[p,2]  =   hull_point[p,2] + qnorm(1-alpha)*sig[p,2]
          mat_varb_out_unc_asn[p,1]  =   hull_point[p,1] - qnorm(1-alpha)*sig[p,1]
          
        }else{
          ### estimate the correlation. 
          sig_U = sig[p,2]*sqrt(lambda*n_x)
          sig_L = sig[p,1]*sqrt(lambda*n_x)
          
          output_infl_L =  output_influence[[ind_p]] 
          ind_p =  ind_p +1 
          output_infl_U =  output_influence[[ind_p]] 
          ind_p =  ind_p +1 
          
          psi_xU <- output_infl_U[["psi_x"]]/output_infl_U[["denom"]]
          psi_yU <- output_infl_U[["psi_y"]]/output_infl_U[["denom"]]
          psi_xL <- output_infl_L[["psi_x"]]/output_infl_L[["denom"]]
          psi_yL <- output_infl_L[["psi_y"]]/output_infl_L[["denom"]]
          
          ves <-lambda * sum(psi_xU * psi_xL*w_x)  + (1 - lambda) * sum(psi_yU * psi_yL*w_y) # +
          # lambda*(1-lambda)*sum(psi_n^2* w_xy)
          ves <- ves -   (lambda * sum(psi_xU *w_x) *sum( psi_xL*w_x)  +  (1 - lambda) *sum(psi_yU *w_y) *sum( psi_yL*w_y)) #+
          # lambda*(1-lambda)*sum(psi_n* w_xy)^2)
          rho = ves/(sig_U *sig_L)
          
          # critical value
          c_hat = interpolate_critical_value(0.05,   abs(rho))
          
          theta_star = (hull_point[p,1]*sig_U +  hull_point[p,2]*sig_L)/(sig_U + sig_L)
          sig_star = sig_U *sig_L*sqrt(2+2*rho)/(sig_U + sig_L)
          
          mat_varb_out_unc_asn[p,2]  =   max( hull_point[p,2] + c_hat*sig[p,2],  theta_star + qnorm(1-alpha)*sig_star/sqrt(lambda*n_x))
          mat_varb_out_unc_asn[p,1]  =   min( hull_point[p,1] - c_hat*sig[p,1],  theta_star - qnorm(1-alpha)*sig_star/sqrt(lambda*n_x))
        }
      }
      
    }
  }
  
  output <- vector("list")
  output[["pt"]] <- hull_point
  if(ASN==TRUE){
    output[["ci"]] <-mat_varb_out_unc_asn
    
    output[["influence"]] <- output_influence
  }else{
    output[["ci"]] <-  mat_varb_out_unc
    
  }
  
  return(output)
}


# Weighted one-dimensional rearrangement and its empirical IF ingredients.
# Supports unequal weights, duplicated outcomes and countermonotone pairing
# (via x <- -x, followed by a global sign change for the lower endpoint).
# Within a fixed cell, dual_x / dual_y are potentials of the MAXIMUM product
# transport. The centered potentials are the influence functions of the
# CONDITIONAL L-statistic with respect to the conditional empirical laws.
# This helper is deliberately independent of the package's point evaluator.

rcb_weighted_quantile_coupling_if <- function(x, wx, y, wy,
                                              tol = 1e-10) {
  x <- as.numeric(x); y <- as.numeric(y)
  wx <- as.numeric(wx); wy <- as.numeric(wy)
  nx <- length(x); ny <- length(y)
  stopifnot(nx > 0L, ny > 0L,
            length(wx) == nx, length(wy) == ny,
            all(is.finite(c(x, y, wx, wy))),
            all(wx > 0), all(wy > 0))
  wx <- wx/sum(wx); wy <- wy/sum(wy)
  ix <- order(x, seq_along(x)); iy <- order(y, seq_along(y))
  xs <- x[ix]; ys <- y[iy]; px <- wx[ix]; py <- wy[iy]
  cx <- cumsum(px); cy <- cumsum(py)
  # Dual X potentials: integrate Q_Y(F_X(z)) between adjacent distinct
  # X support points. At an exact mass boundary, choose the midpoint of
  # adjacent Y support points, a valid optimal dual selection.
  if (nx > 1L) {
    mass_boundary <- cx[-nx]
    jj <- findInterval(mass_boundary, cy) + 1L
    jj <- pmin(pmax(jj, 1L), ny)
    y_boundary <- ys[jj]
    before <- jj > 1L
    tied <- before & abs(mass_boundary - cy[pmax(1L, jj - 1L)]) <= tol
    if (any(tied)) {
      jprev <- jj[tied] - 1L
      y_boundary[tied] <- (ys[jprev] + ys[jj[tied]])/2
    }
    us <- c(0, cumsum(diff(xs) * y_boundary))
  } else us <- 0
  # For each Y support observation, identify a complementary X atom.
  midy <- cy - py/2
  jjx <- findInterval(midy, cx) + 1L
  jjx <- pmin(pmax(jjx, 1L), nx)
  vs <- xs[jjx]*ys - us[jjx]
  # Match sorted weighted quantiles: obtain conditional barycentric matches
  # required by psi_4 and psi_6; O(nx+ny) after sorting.
  mx <- numeric(nx); my <- numeric(ny)
  i <- 1L; j <- 1L; rx <- px[1L]; ry <- py[1L]
  value <- 0; max_complementary_slack <- 0
  while (i <= nx && j <= ny) {
    h <- min(rx, ry)
    if (h > 0) {
      value <- value + h*xs[i]*ys[j]
      mx[i] <- mx[i] + h*ys[j]
      my[j] <- my[j] + h*xs[i]
      max_complementary_slack <- max(max_complementary_slack,
                                    abs(us[i]+vs[j]-xs[i]*ys[j]))
    }
    rx <- rx - h; ry <- ry - h
    if (rx <= tol) {
      i <- i+1L
      if (i <= nx) rx <- px[i]
    }
    if (ry <= tol) {
      j <- j+1L
      if (j <= ny) ry <- py[j]
    }
  }
  # Average barycentric matches over exact ties: otherwise an arbitrary
  # within-tie ordering would create fake projection-score differences.
  bary_y <- mx/px; bary_x <- my/py
  if (anyDuplicated(xs)) {
    z <- split(seq_along(xs), match(xs, unique(xs)))
    for (ii in z) if (length(ii)>1L)
      bary_y[ii] <- sum(mx[ii])/sum(px[ii])
  }
  if (anyDuplicated(ys)) {
    z <- split(seq_along(ys), match(ys, unique(ys)))
    for (jj in z) if (length(jj)>1L)
      bary_x[jj] <- sum(my[jj])/sum(py[jj])
  }
  # Dual potentials defined up to opposite additive constants; center
  # under the actual conditional survey weights, never by unweighted mean.
  ux <- numeric(nx); vy <- numeric(ny)
  bx <- numeric(nx); by <- numeric(ny)
  ux[ix] <- us; vy[iy] <- vs
  bx[ix] <- bary_y; by[iy] <- bary_x
  dual_value <- sum(px*us)+sum(py*vs)
  if (abs(value-dual_value) > 2e-7*max(1, abs(value)))
    stop("Transport dual/primal disagreement: inspect masses and ties")
  if (max_complementary_slack > 2e-7*max(1, abs(value)))
    warning("Degenerate transport complementary slack; IF may be nonunique")
  list(value=value,
       dual_x=ux-sum(wx*ux), dual_y=vy-sum(wy*vy),
       bary_y_given_x=bx, bary_x_given_y=by,
       max_complementary_slack=max_complementary_slack,
       n_unique_x=length(unique(xs)), n_unique_y=length(unique(ys)))
}

# Weighted analogues of ecdf() and type-1 empirical quantile.
# Right-continuous step convention, with duplicated support values coalesced.
rcb_original_weighted_ecdf <- function(x, w) {
  o <- order(x); sx <- x[o]; sw <- w[o]/sum(w)
  u <- unique(sx); masses <- as.numeric(rowsum(sw, match(sx,u), reorder=TRUE))
  masses <- masses/sum(masses); cum <- cumsum(masses)
  function(z) {
    j <- findInterval(z, u)
    ifelse(j == 0L, 0, cum[pmax(1L,j)])
  }
}
rcb_original_weighted_quantile <- function(x, w, p) {
  o <- order(x); sx <- x[o]; sw <- w[o]/sum(w)
  u <- unique(sx); masses <- as.numeric(rowsum(sw, match(sx,u), reorder=TRUE))
  cum <- cumsum(masses/sum(masses))
  # Equivalent to the original "first cum >= q - 1e-12" convention,
  # including exact mass boundaries. Vectorized binary search avoids an
  # O(length(p) * length(cum)) scan for large survey-weighted PISA cells.
  target <- pmin(1, pmax(0, p)) - 1e-12
  u[findInterval(target, cum, left.open = TRUE) + 1L]
}
