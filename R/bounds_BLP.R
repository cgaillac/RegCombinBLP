#' Compute BLP (best linear prediction) bounds under data combination.
#'
#' Core routine that computes the DGM sharp / outer bounds on the coefficients
#' of the linear projection of Y on (X_o, X_c), given two independent samples
#' \eqn{\mathcal{S}_1 = (Y, X_c, W_a)} and \eqn{\mathcal{S}_2 = (X_o, X_c, W_a)}
#' sharing the common variables (X_c, W_a). Called from
#' \code{\link{compute_BLP}} (which in turn is called from
#' \code{\link{regCombin_BLP}}) for the point estimate and by the subsampling
#' loop for the CIs.
#'
#' @param Xnc n_x by p matrix of the non-common (outside) regressors X_o
#'   observed in S_2.
#' @param Y n_y by 1 matrix of the outcome variable observed in S_1.
#' @param Xc_x,Xc_y n_x by dimXc, n_y by dimXc matrices of the common
#'   regressors X_c observed in both samples. Default NULL (no common
#'   regressors entering the projection).
#' @param Wc_x,Wc_y n_x by dimW, n_y by dimW matrices of the auxiliary
#'   common variables W_a that condition the L-statistic but do not enter the
#'   projection. Default NULL.
#' @param w_x,w_y sampling weights for the two samples. If NULL, uniform
#'   weights are used.
#' @param dimXc,dimW dimensions of Xc and W_a, respectively (used internally
#'   to avoid recomputation).
#' @param values matrix of unique values of the discretized common variable
#'   used as the cell partition. Set internally by \code{create_values}.
#'   Default NULL.
#' @param full deprecated compatibility flag; kept for API stability. Default
#'   FALSE.
#' @param FW deprecated compatibility flag; kept for API stability. Default
#'   FALSE.
#' @param discrete if TRUE, use the natural W-cells or K-means-on-W partition
#'   for the outer bound. If FALSE, use the continuous machinery (no cells).
#'   Default FALSE.
#' @param dK safety cap on the number of K-means clusters (K \le dK * n^expo).
#'   Default 2.5.
#' @param unchanged if TRUE, treat X_c as already discretized and skip the
#'   internal discretization step. Used in the PISA/GPS application where
#'   X_c = country dummies. Default FALSE.
#' @param factor if TRUE, treat W_a as factor levels (no K-means). Default
#'   FALSE.
#' @param K_sel if > 0, use this fixed number of K-means clusters, overriding
#'   the automatic rule. Default 0 (automatic rule).
#' @param dataset if 1, force S_1-only p_k regardless of pool. Default 0.
#' @param O_only if TRUE, return bounds only on the outside-regressor
#'   coefficients (ignore X_c coefficients). Default FALSE.
#' @param exact clustering strategy for the discrete W path: 0 = natural
#'   cells, 1 = K-means on W, 2 = K-means on the adaptive index (predicted
#'   absolute residuals from OLS of |nu_Y|, |nu_d| on W). Default 1.
#' @param pool if TRUE (default), use the pooled Gram
#'   \eqn{\hat E[WW'] = \lambda \hat E_1[WW'] + (1-\lambda)\hat E_2[WW']}
#'   and the pooled cell probability
#'   \eqn{\hat p_k = \lambda \hat p_{k,1} + (1-\lambda)\hat p_{k,2}}
#'   (Section 4.1.2 of the paper). If FALSE, use S_1-only estimators for
#'   both, and adjust the influence-function aggregation accordingly.
#' @param expo exponent in the K-means default rate
#'   \eqn{K = \min(\max(2, \lfloor N^{expo} \rfloor), |\mathrm{supp}(W)|)}.
#'   Default 0.15, adjustable with `REGCOMBIN_K_EXPONENT`.
#'
#' @return a list with fields \code{pt} (matrix of lower/upper bounds per
#'   coefficient), \code{prob} (vector of \eqn{\hat p_k}), \code{delta_Y},
#'   \code{delta_d} (OLS coefficients of the projections), and additional
#'   internal fields used by the influence-function computation.
#'
#' @seealso \code{\link{regCombin_BLP}} for the user-facing wrapper.
#' @keywords internal
bounds_BLP <-
  function(Xnc,
           Y,
           Xc_x = NULL,
           Xc_y = NULL,
           Wc_x = NULL,
           Wc_y = NULL,
           w_x = NULL,
           w_y = NULL,
           dimXc = 0,
           dimW = 0,
           values = NULL,
           full = FALSE,
           FW = FALSE,
           discrete = FALSE,
           dK = 2.5,
           unchanged = FALSE,
           factor = FALSE,
           K_sel = 0,
           dataset = 0,
           O_only = FALSE,
           exact=1,
           pool = TRUE,
           expo = as.numeric(Sys.getenv("REGCOMBIN_K_EXPONENT", "0.15")),
           eq6_g = FALSE,
           cluster_method = "eq7",
           fixed_g_spec = NULL, fixed_g_capture = NULL) {
    
    # The default exponent is read from REGCOMBIN_K_EXPONENT (0.15).
    n_x = dim(Xnc)[1]
    n_y = dim(Y)[1]
    lambda = n_y / (n_x + n_y)   # for pooled p_k in loop_EMD
    dimXnc = dim(Xnc)[2]
    p = dim(Xnc)[2]
    
    dimW_all = dimXc + dimW
    
    bounds = matrix(NA, p + dimXc, 2)
    
    lim = 3
    
    direct = FALSE
    if (n_x == n_y & is.null(w_x) & is.null(w_y)) {
      direct = TRUE
    }
    
    if (is.null(w_x)) {
      w_x = matrix(1, n_x, 1) / n_x
    }
    if (is.null(w_y)) {
      w_y = matrix(1, n_y, 1) / n_y
    }
    
    w_xy = c(w_x *  n_x, w_y *  n_y) / ( n_x +  n_y)
    
    dataX = NULL
    dataP = NULL
    
    if (n_x >  lim & n_y > lim) {
      if (dimW_all == 0) {
        
        ###### when no common regressors, direct
        Xnc_c = cbind(rep(1, n_x, 1), Xnc)
        Y_c = Y
        
        for (k in 1:p) {
          ### regression of T_1 on the others, to get eta_d
          delta_d = solve((t(Xnc_c[, -c(k + 1)] * c(w_x)) %*% Xnc_c[, -c(k +1)]) ,
                          t(Xnc_c[, -c(k + 1)] * c(w_x)) %*% Xnc_c[, (k + 1)])
          eta_d = Xnc_c[, c(k + 1)] -  Xnc_c[, -c(k + 1)] %*% delta_d
          
          ## sort both
          Umat = cbind(eta_d, w_x)
          Utilde = Umat[order(Umat[, 1], decreasing = FALSE), ]
          
          y_c_mat = cbind(Y_c, w_y)
          Ytilde =  y_c_mat[order(y_c_mat[, 1], decreasing = FALSE), ]
          
          if (direct) {
            bounds[k, 2] = sum(Utilde[, 1] * Ytilde[, 1]) / n_x
            
          } else{
            value = emd_1d_sorted(Utilde[, 2],
                                  Ytilde[, 2],
                                  Utilde[, 1],
                                  Ytilde[, 1],
                                  metric = 'sqeuclidean',
                                  p = 2.0)
            bounds[k, 2] =   0.5 * (sum(Utilde[, 2] * Utilde[, 1] ^ 2) + sum(Ytilde[, 2] *
                                                                               Ytilde[, 1] ^ 2) -   value$cost)
          }
          
          Umat2 = cbind(-eta_d, w_x)
          Utilde = Umat2[order(Umat2[, 1], decreasing = FALSE), ]
          
          if (direct) {
            bounds[k, 1] = -sum(Utilde[, 1] * Ytilde[, 1]) / n_x
            
          } else{
            value = emd_1d_sorted(Utilde[, 2],
                                  Ytilde[, 2],
                                  Utilde[, 1],
                                  Ytilde[, 1],
                                  metric = 'sqeuclidean',
                                  p = 2.0)
            bounds[k, 1] = -0.5 * (sum(Utilde[, 2] * Utilde[, 1] ^ 2) + sum(Ytilde[, 2] *
                                                                              Ytilde[, 1] ^ 2) -   value$cost)
          }
          
          bounds[k, ] <-  bounds[k, ] / sum(c(w_x) * eta_d ^ 2)
        }
        
      } else{
        ###################### with common regressors
        
        if (FW == TRUE) {
          ##### crude bound, take into account W if any, but otherwise bound (4) with g(W) = Cst.
          
          if(O_only == TRUE){
            bounds_dim =  dim(Xnc)[2] 
          }else{
            bounds_dim =  dim(Xnc)[2] + dimXc
          }
          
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
          
          bounds = matrix(0,   bounds_dim , 2)
          
          #### !! here Xc_x and not the discrete one
          if (dimXc != 0) {
            Xnc_c = cbind(matrix(1, n_x, 1),Xnc,Xc_x)  ### to build the A matrix.
          } else{
            Xnc_c = cbind(matrix(1, n_x, 1), Xnc)  ### to build the A matrix.
            
          }
          
          #### when using the discretized version as W
          if (factor == TRUE) {
            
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
            
            dataY <- dataY %>% group_by(W) %>% mutate(nu_y = Y - sum(w_y * Y) / sum(w_y),
                                               projy = sum(w_y * Y) /
                                                 sum(w_y))
            nu_y = dataY$nu_y
            
            if (dataset == 1) {
              dataP <-
                as.data.frame(cbind(
                  c(rep(0, n_x), rep(1, n_y)),
                  c(w_x, w_y) / 2 ,
                  rbind(W_all_x, W_all_y)
                ))
              colnames(dataP) <- c("D", "w", "W")
              # data
              ##poids ?
              fit_w <-
                glm(stats::as.formula("D ~ W", env = environment()),
                  data = dataP,
                  family = "binomial",
                  weights = w
                )
              p_w1 <-
                predict(fit_w,
                        data = rbind(W_all_x, W_all_y),
                        type = "response")
              p_w1 <-   p_w1[1:n_x] / (1 -  p_w1[1:n_x])
              p_w1 <-   p_w1 * w_x / sum(p_w1 * w_x)
            } else{
              p_w1 = w_x
            }
            
          } else{
            dataY = as.data.frame(cbind(Y, W_all_y, w_y))
            colnames(dataY) <- c("Y", c_var0, "w_y")
            
            fit_y = lm(stats::as.formula(paste0("Y ~ ", paste0(c_var0, collapse = "+")), env = environment())  ,
                       data =    dataY,
                       weights = as.numeric(w_y))
            
            nu_y  = fit_y$residuals
            delta_y = fit_y$coefficients
            
            if (dataset == 1) {
              dataP <-
                as.data.frame(cbind(c(rep(0, n_x), rep(1, n_y)),  c(w_x, w_y) / 2 , W_all_all))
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
          
          d = 1
          for (d in 1:bounds_dim){
            ### XXXX add a for loop
            
            #### regression with weights P(W), last case of 2.3.2
            fit_d0 = lm(Xnc_c[, (d + 1)] ~ Xnc_c[, -c(d + 1)] - 1  , weights =  as.numeric(p_w1))
            eta_d  = fit_d0$residuals
            
            if (factor == TRUE) {
              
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
              
              if (dataset == 1) {
                dataX <-
                  dataX %>% group_by(W) %>% mutate(nu_d = eta_d - sum(p_w * eta_d) / sum(p_w))
                nu_d = dataX$nu_d
                dataXs <-
                  dataX[, c("eta_d", "W", "w_x", "nu_d", "p_w")] %>% group_by(W) %>% summarise(
                    projd =  sum(p_w * eta_d) / sum(p_w),
                    projd2 =  sum(p_w * eta_d ^ 2) / sum(p_w)
                  )
              } else{
                dataX <-
                  dataX %>% group_by(W) %>% mutate(nu_d = eta_d - sum(w_x * eta_d) / sum(w_x))
                nu_d = dataX$nu_d
                dataXs <-
                  dataX[, c("eta_d", "W", "w_x", "nu_d")] %>% group_by(W) %>% summarise(
                    projd =  sum(w_x * eta_d) / sum(w_x),
                    projd2 =  sum(w_x * eta_d ^ 2) / sum(w_x)
                  )
              }
              
              dataYs <-
                dataY[, c("Y", "W", "w_y", "nu_y")] %>% group_by(W) %>% summarise(projy =  sum(w_y *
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
                off = sum(dataWsx$projy * dataWsx$projd * w_xy[1:dim(dataX)[1]], na.rm =
                            T) +
                  sum(dataWsy$projy * dataWsy$projd * w_xy[(dim(dataX)[1] +
                                                              1):(dim(dataX)[1] + dim(dataY)[1])], na.rm = T)
                
                denom = sum(dataWsx$projd2 * w_xy[1:dim(dataX)[1]], na.rm =
                              T) +
                  sum(dataWsy$projd2 *  w_xy[(dim(dataX)[1] + 1):(dim(dataX)[1] + dim(dataY)[1])], na.rm =
                        T)
              }
              
            } else{
              dataX = as.data.frame(cbind(eta_d, W_all_x, p_w1))
              colnames(dataX) <- c("eta_d", c_var0, "w_x")
              fit_d = lm(stats::as.formula(paste0("eta_d ~ ", paste0(c_var0, collapse = "+")), env = environment())  ,
                         data = dataX,
                         weights = w_x)
              
              nu_d  = fit_d$residuals
              delta_d = fit_d$coefficients
              
              if (dataset == 1 || !isTRUE(pool)) {
                V = t(W_all_y1) %*% (W_all_y1 * (w_y %*% matrix(1, 1, 1 + dim(W_all_y)[2])))
              } else{
                V = t(W_all_all) %*% (W_all_all * w_xy %*% matrix(1, 1, dim(W_all_all)[2]))
              }
              
              off = c((t(delta_d) %*% V) %*% delta_y)
              
              if (dataset == 1) {
                denom = sum(eta_d ^ 2 * p_w1 , na.rm = T)
              } else{
                denom = sum(eta_d ^ 2 * w_x , na.rm = T)
              }
            }
            
            Umat = cbind(nu_d, w_x)
            Utilde_p = Umat[order(Umat[, 1], decreasing = FALSE), ]
            
            y_c_mat = cbind(nu_y, w_y)
            Ytilde =  y_c_mat[order(y_c_mat[, 1], decreasing = FALSE), ]
            
            value = emd_1d_sorted(Utilde_p[, 2],
                                  Ytilde[, 2],
                                  Utilde_p[, 1],
                                  Ytilde[, 1],
                                  metric = 'sqeuclidean',
                                  p = 2.0)
            bounds[d, 2] <-
              0.5 * (sum(Utilde_p[, 2] * Utilde_p[, 1] ^ 2) + sum(Ytilde[, 2] * Ytilde[, 1] ^
                                                                    2) -   value$cost)
            
            Umat2 = cbind(-nu_d, w_x)
            Utilde_m = Umat2[order(Umat2[, 1], decreasing = FALSE), ]
            
            value = emd_1d_sorted(Utilde_m[, 2],
                                  Ytilde[, 2],
                                  Utilde_m[, 1],
                                  Ytilde[, 1],
                                  metric = 'sqeuclidean',
                                  p = 2.0)
            bounds[d, 1] =  0.5 * (sum(Utilde_m[, 2] * Utilde_m[, 1] ^ 2) + sum(Ytilde[, 2] *
                                                                                  Ytilde[, 1] ^ 2) -   value$cost)
            
            bounds[d, ] = c(-off, off) + bounds[d, ]
            bounds[d, 1] = -bounds[d, 1]
            bounds[d, ] = bounds[d, ] / denom
            
            # #####################
            #                values,mat_U0,eta_d, mat_Y0,Y,w_x,w_y,
            #                Xc_x0,Xc_y0,Xnc,nu_d,nu_y)
            # # end.time  - start.time
            # #
            # bounds[d,1]= - bounds[d,1]
            # bounds[d,] = bounds[d,]/denom #sum(w_x*eta_d^2)
            
          }
          
        } else if (discrete == TRUE && exact<2) {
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
          
          # # sum of squares
          # ## cluster centers "fitted" to each obs.:
          
          # Execute the method
          # Get the results
          # # Plot the results
          if (K_sel > 0) {
            K = K_sel
          } else{
            # Rule: K = min(max(2, floor(N^expo)), |support(W)|).
            # Capping by the number of distinct W-combinations avoids
            # the `kmeans()` "more centres than distinct points" crash.
            K <- max(2, floor(min(n_y,n_x)^expo))
            n_distinct_W <- nrow(unique(rbind(W_all_y, W_all_x)))
            K <- min(K, n_distinct_W)
          }
          
          W_all_y_disc = W_all_y
          W_all_x_disc = W_all_x
          
          ##################### previous clustering based on Kmeans, directly on the covariates. 
          if(exact==1){
          
            set.seed(2)
            (cl <- kmeans(Xcurr, K))
            
            for (j in 1:dim(W_all_y)[2]) {
              W_all_y_disc[, j] = as.numeric(cl$cluster[1:n_y])
              W_all_x_disc[, j] = as.numeric(cl$cluster[(1 + n_y):(n_y + n_x)])
            }
            
          }
          
          #     ### discretize
          #     W_all_y_disc[,j] =  Xcurr_disc[1:length(W_all_y[,j])]
          #     W_all_x_disc[,j] =  Xcurr_disc[(length(W_all_y[,j])+1):length(Xcurr)]
          
          c_var0 = paste0("X", 1:dimW_all)
          
          Ldatad <- as.data.frame(cbind(Y, W_all_y_disc))
          colnames(Ldatad) <- c("Y", c_var0)
          Rdatad <- as.data.frame(cbind(Xnc, W_all_x_disc))
          nc_var0 = paste0("Xnc", 1:dim(Xnc)[2])
          colnames(Rdatad) <- c(nc_var0, c_var0)
          Xc_x0 = matrix(0, dim(Rdatad)[1], 1)
          
          ########################### get only the ones with sufficiently enougth data #######
          
          if (dimW_all != 1) {
            values = Rdatad[!duplicated(Rdatad[,c_var0]),c_var0]
            refs0 = NULL
            for (j in 1:dim(values)[1]) {
              if (sum(values[j,] == 0) == (dim(values)[2] - 1)) {
                refs0 = c(refs0, j)
              }
            }
          } else {
            values = Rdatad[!duplicated(Rdatad[,c_var0]),c_var0]
            values = as.matrix( values, length(values),1)
            refs0 = (1:length(values))[values > 0]
          }
          
          if (unchanged == FALSE) {
            if (var(w_x) != 0) {
              nb_s = 10 ^ 6
              sample_R = sample(1:dim(Rdatad)[1],
                                nb_s,
                                replace = TRUE,
                                prob = w_x)
              Rdatad_sel <- Rdatad[sample_R, ]
            } else{
              Rdatad_sel = Rdatad
            }
            
            if (var(w_y) != 0) {
              nb_s = 10 ^ 6
              sample_L = sample(1:dim(Ldatad)[1],
                                nb_s,
                                replace = TRUE,
                                prob = w_y)
              Ldatad_sel <- Ldatad[sample_L, ]
            } else{
              Ldatad_sel = Ldatad
            }
            
            if (dimW_all == 1) {
              Xc_pool <- c(Rdatad_sel[, c_var0], Ldatad_sel[, c_var0])
            } else {
              Xc_pool <- rbind(Rdatad_sel[, c_var0], Ldatad_sel[, c_var0])
            }
            
          } else{
            if (dimW_all == 1) {
              Xc_pool <- c(Rdatad[, c_var0], Ldatad[, c_var0])
            } else {
              Xc_pool <- rbind(Rdatad[, c_var0], Ldatad[, c_var0])
            }
            
            Rdatad_sel = Rdatad
            Ldatad_sel = Ldatad
          }
          
          if (dimW_all != 1) {
            nv = dim(values)[1]
          }else{
            nv = length(values)
          }
          
          select_values = NULL
          unselect_values = NULL
          if (unchanged == TRUE) {
            select_values = 1:nv
            unselect_values = NULL
          } else {
            values_tab = matrix(0, nv, 3)
            for (k in 1:nv) {
              values_tab[k, 1] <-
                tabulate_values(k, values, Rdatad_sel [, c_var0], dimW_all)
              values_tab[k, 2] <-
                tabulate_values(k, values, Ldatad_sel [, c_var0],  dimW_all)
              values_tab[k, 3] <-
                tabulate_values(k, values, Xc_pool, dimW_all)
            }
            
            nb_min = 5 #########################
            for (j in 1: nv) {
              if (values_tab[j, 1]  >= nb_min & values_tab[j, 2] >= nb_min) {
                # values_tab[j, 3] >= (0.0001/100 * (dim(Rdatad_sel)[1] +  dim(Ldatad_sel)[1]))) {
                select_values = c(select_values, j)
              } else {
                unselect_values = c(unselect_values, j)
              }
            }
          }
          values_sel = vector("list")
          values_sel[["selected"]] <- values[select_values, ]
          values_sel[["old"]] <- values
          
          Xc_x0 = matrix(0, dim(Rdatad)[1], 1)
          Xc_y0 = matrix(0, dim(Ldatad)[1], 1)
          ind = 1
          for (j in select_values[-c(1)]) {
            if (dimW_all == 1) {
              val = values[j,]
              sel_x = (Rdatad[, c_var0] == val)
              sel_y = (Ldatad[, c_var0] == val)
            } else {
              val = t(as.matrix(values[j,]))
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
          Rdatad <-
            as.data.frame(cbind(Rdatad[, 1:dim(Xnc)[2]], Xc_x0))
          colnames(Rdatad) <- c(nc_var0, "Xc")
          Ldatad <- as.data.frame(cbind(Ldatad[, 1], Xc_y0))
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
          
          if (dim(values)[1] >= 2L) {
            
            if(O_only == TRUE){
              bounds_dim =  dim(Xnc)[2] 
            }else{
              bounds_dim =  dim(Xnc)[2] + dimXc_old
            }
            
            bounds = matrix(0,   bounds_dim, 2)
            prob = matrix(0, 1, dim(values)[1])
            boundsxc = matrix(NA, dim(values)[1], 2)
            
            #### !! here Xc_x and not the discrete one
            if (dimXc_old != 0) {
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
              
              ##### computation of the weights P(W)/(1-P(W))
              
              if (dataset == 1) {
                dataP <-as.data.frame(cbind(c(rep( 0, n_x ), rep(1, n_y)),  c(w_x, w_y) / 2 , rbind(Xc_x0, Xc_y0)))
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
                  as.data.frame(cbind(c(rep(0, n_x ), rep( 1, n_y)),  c(w_x, w_y) / 2 , W_all_all))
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
              
              ##poids ?
              
              d = 1
              for (d in 1:bounds_dim) {
                ### XXXX add a for loop
                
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
                    
                    # dataX[ dataX$W==1,]
                    # # sum(dataX$p_w)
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
                  
                  dataYs <-
                    dataY[, c("Y", "W", "w_y", "nu_y")] %>% group_by(W) %>% summarise(projy =  sum(w_y *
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
                    off = sum(dataWsx$projy * dataWsx$projd * w_xy[1:dim(dataX)[1]], na.rm =
                                T) +
                      sum(dataWsy$projy * dataWsy$projd * w_xy[(dim(dataX)[1] +
                                                                  1):(dim(dataX)[1] + dim(dataY)[1])], na.rm = T)
                    
                    denom = sum(dataWsx$projd2 * w_xy[1:dim(dataX)[1]], na.rm =
                                  T) +
                      sum(dataWsy$projd2 *  w_xy[(dim(dataX)[1] + 1):(dim(dataX)[1] + dim(dataY)[1])], na.rm =
                            T)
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
                  
                  if (dataset == 1 || !isTRUE(pool)) {
                    V = t(W_all_y1) %*% (W_all_y1 * (w_y %*% matrix(1, 1, 1 +dim(W_all_y)[2])))
                  } else{
                    V = t(W_all_all) %*% (W_all_all * w_xy%*% matrix(1, 1, dim(W_all_all)[2]))
                  }
                  
                  off = c((t(delta_d) %*% V) %*% delta_y)
                  
                  if (dataset == 1) {
                    denom = sum(eta_d ^ 2 * p_w1 , na.rm = T)
                  } else{
                    denom = sum(eta_d ^ 2 * w_x , na.rm = T)
                  }
                  
                }
                
                res0 <- lapply(
                  1:length(values),
                  loop_EMD,
                  dimXc,
                  values,
                  eta_d,
                  Y,
                  w_x,
                  w_y,
                  Xc_x0,
                  Xc_y0,
                  Xnc,
                  nu_d,
                  nu_y,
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
                
                bounds[d, ] = c(-off, off) + colSums(boundsxc * (t(prob) %*%
                                                                   matrix(1, 1, 2)), na.rm = T)
                bounds[d, 1] = -bounds[d, 1]
                bounds[d, ] = bounds[d, ] / denom #sum(w_x*eta_d^2)
                
              }
              
            }else{
              bounds <- bounds_BLP(Xnc, Y, Xc_x = NULL, Xc_y = NULL, w_x, w_y)
            }
            
        } else if(discrete == TRUE && exact==2) {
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
            colnames(Xcurr) <- c_var0
            
            if (K_sel > 0) {
              K = K_sel
            } else{
              # Rule: K = min(max(2, floor(N^expo)), |support(W)|).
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
                  dataP <-as.data.frame(cbind(c(rep( 0, n_x ), rep(1, n_y)),  c(w_x, w_y) / 2 , rbind(Xc_x0, Xc_y0)))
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
                    as.data.frame(cbind(c(rep(0, n_x ), rep( 1, n_y)),  c(w_x, w_y) / 2 , W_all_all))
                  colnames(dataP) <- c("D", "w", "1", c_var0)
                  # data
                  ##poids ?
                  fit_w <-
                    glm(
                      stats::as.formula(paste0("D ~ ", paste0(c_var0, collapse = "+")), env = environment()) ,
                      data = dataP,
                      family = "binomial",
                      weights = NULL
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
                  
                  if (dataset == 1 || !isTRUE(pool)) {
                    V = t(W_all_y1) %*% (W_all_y1 * (w_y %*% matrix(1, 1, 1 +dim(W_all_y)[2])))
                  } else{
                    V = t(W_all_all) %*% (W_all_all *w_xy %*% matrix(1, 1, dim(W_all_all)[2]) )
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
                  y_codes <- c(as.character(Xc_y0[, 1]), as.character(Xc_x0[, 1]))
                  d_codes <- y_codes
                  nu_abs_nu_y <- as.numeric(proj_y_by_cell[y_codes])
                  nu_abs_nu_d <- as.numeric(proj_d_by_cell[d_codes])
                  if (anyNA(nu_abs_nu_y) || anyNA(nu_abs_nu_d)) {
                    stop("Adapted clustering: a factor cell is absent from one of the samples.")
                  }
                } else {
                  # Eq.(6) delta indices use the fitted conditional MEANS
                  # W'delta_Y and W'delta_d, not absolute-value regressions.
                  # Original Eq.(7) and legacy Eq.(6) scale indices untouched.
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
                  fixed_labels <- rcb_eq6_fixed_g_assign(Xcurr, fixed_g_spec)
                  K <- nrow(as.matrix(fixed_g_spec$centers))
                  W_all_y_disc[,1] <- fixed_labels[seq_len(n_y)]
                  W_all_x_disc[,1] <- fixed_labels[n_y + seq_len(n_x)]
                  if (any(tabulate(W_all_y_disc[,1],nbins=K) < 2L) ||
                      any(tabulate(W_all_x_disc[,1],nbins=K) < 2L))
                    stop("Reference fixed-g partition has a cell with <2 observations")
                } else {
                  Xcurr_res = cbind(nu_abs_nu_y, nu_abs_nu_d)
                  
                  # Additional K cap by realized distinct rows of Xcurr_res
                  # (which can be fewer than |support(W)| when OLS predictions
                  # of |nu_Y|, |nu_d| on W collapse, e.g. location-scale DGP).
                  n_distinct_Xres <- nrow(unique(round(Xcurr_res, 12)))
                  K <- min(K, n_distinct_Xres)
                  
                  set.seed(2)
                  redo =1
                  nb_redo = 1
                  ##### Step 3
                  while (redo==1){
                    K = max(ceiling(K/1.5^(nb_redo-1)),2)
                    K = min(K, n_distinct_Xres)
                    if (K < 2) {
                      # Degenerate: everyone in one cluster.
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
                if (eq6_g && !is.null(fixed_g_capture)) {
                  fixed_g_capture$spec <- list(
                    coef_y = as.numeric(stats::coef(
                      if (identical(cluster_method, "eq6_delta")) fit_y else fit_abs)),
                    coef_d = as.numeric(stats::coef(
                      if (identical(cluster_method, "eq6_delta")) fit_d else fit_abs_d)),
                    centers = as.matrix(cl$centers),
                    cluster_method = cluster_method,
                    W_columns = colnames(Xcurr)
                  )
                  if (anyNA(fixed_g_capture$spec$coef_y) ||
                      anyNA(fixed_g_capture$spec$coef_d))
                    stop("Reference index regression is rank-deficient")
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
                
              }
              
            # #
          
          } else{
            
            Y_c = Y
            Xc_y_c0 = cbind(rep(1, dim(Xc_y)[1], 1), Xc_y, Wc_y)
            Xc_x_c0 = cbind(rep(1, dim(Xc_x)[1], 1), Xc_x, Wc_x)
            
            # # ### lin reg of Y on Xc
            fit_y = lm(Y_c ~ Xc_y_c0 - 1, weights = w_y)
            nu_y = fit_y$residuals
            
            V = var(rbind(Xc_x_c0, Xc_y_c0))
            
            if (dimXc != 0) {
              Xnc_c = cbind(rep(1, n_x, 1), Xc_x, Xnc)  ### to build the A matrix.
            } else{
              Xnc_c = cbind(rep(1, n_x, 1), Xnc)  ### to build the A matrix.
            }
            
            # Xnc_c[,2]^2-  Xnc_c[,3]
            
            ### to remove
            Xc_x_c = Xc_x
            Xc_y_c = Xc_y
            
            dg_poly =  3 # max(2,floor(log(n_x)/(3+dimXc)))
            meth = "br"
            np1 = 20
            all = FALSE
            rules <- legendre.quadrature.rules(np1)
            rules <- as.matrix(rules[[np1]])
            rules0 <-   rules
            
            ### change integral for [0,1]
            rules[, 1] = (rules[, 1] + 1) / 2
            rules[, 2] =   rules[, 2] / 2
            
            #### first step, compute E(XX')X"
            temp = solve((t(Xnc_c * c(w_x)) %*% Xnc_c) , t(Xnc_c))
            
            ##### F^{-1}_Y|Xc() at all points X_ci and for the u of the Legendre quad.
            Xc_all = rbind(as.matrix(Xc_y_c, n_y, dimXc),
                           as.matrix(Xc_x_c, n_x, dimXc))
            Xc_all = cbind(c(rep(1, n_y), rep(1, n_x)),  Xc_all)
            
            mat_rule = matrix(rules[, 2], np1 , 1) %*% matrix(1, 1, dim(Xc_all)[1])
            
            ## initial matrix
            data_y = as.data.frame(cbind(nu_y, Xc_y_c))
            names_xc <- colnames(data_y)[-c(1)]
            
            if (length(names_xc) > 1) {
              mat_x0 = data_y[, 1]
              for (jc in 1:length(names_xc)) {
                mat_x0 = cbind(mat_x0, as.matrix(model.matrix(
                  ~ poly((data_y[, -c(1)])[, jc], degree = dg_poly, raw = TRUE)
                )[, -c(1)]))
              }
              mat_x0 =   as.data.frame(mat_x0)
            } else{
              mat_x0 =  as.data.frame(cbind(data_y[, 1], as.matrix(model.matrix(
                ~ poly(data_y[, -c(1)], degree = dg_poly, raw = TRUE)
              )[, -c(1)])))
            }
            colnames(mat_x0)[-c(1)] <- paste0("Vx", 1:(dim(mat_x0)[2] - 1))
            frml_main = as.formula(paste0(
              colnames(mat_x0)[1],
              " ~  ",
              paste0(colnames(mat_x0)[-c(1)], collapse = "+")
            ))
            
            ###################### for prediction, column Y is not used.
            mat_x =   as.data.frame(cbind(Xc_all[, 1], model.matrix(
              ~ poly(Xc_all[, -c(1)], degree = dg_poly, raw = TRUE)
            )[, -c(1)]))
            colnames(mat_x)[-c(1)] <- paste0("Vx", 1:(dim(mat_x)[2] - 1))
            
            ### compute at some points
            reg <-
              rq(
                frml_main ,
                tau = rules[, 1],
                data = mat_x0,
                method = meth
              )
            
            Int_y_mat = matrix(0, dim(rules)[1], dim(Xc_all)[1])
            for (j in 1:dim(Xc_all)[1]) {
              zp <- predict(reg, newdata = mat_x[j, ])
              Int_y_mat[, j] = rev(c(zp))
            }
            
            ##### F^{-1}_dAX|Xc() at all points X_ci and for the u of the Legendre quad.
            data_x = as.data.frame(cbind(rep(1, dim(Xc_x_c)[1]), Xc_x_c))
            names_xc <- colnames(data_x)[-c(1)]
            if (length(names_xc) > 1) {
              mat_x0 = data_x[, 1]
              for (jc in 1:length(names_xc)) {
                mat_x0 = cbind(mat_x0, as.matrix(model.matrix(
                  ~ poly((data_x[, -c(1)])[, jc], degree = dg_poly, raw = TRUE)
                )[, -c(1)]))
              }
              mat_x0 =   as.data.frame(mat_x0)
            } else{
              mat_x0 =  as.data.frame(cbind(data_x[, 1], as.matrix(model.matrix(
                ~ poly(data_x[, -c(1)], degree = dg_poly, raw = TRUE)
              )[, -c(1)])))
              
            }
            colnames(mat_x0)[-c(1)] <- paste0("Vx", 1:(dim(mat_x0)[2] - 1))
            
            k = 1
            for (k in 1:(dimXc + p)) {
              fit_d0 = lm(Xnc_c[, (k + 1)] ~ Xnc_c[, -c(k + 1)]  - 1, weights = as.numeric(w_x))
              eta_d  = fit_d0$residuals
              
              fit_d = lm(eta_d ~ Xc_x_c0 - 1, weights = as.numeric(w_x))
              nu_d = fit_d$residuals
              off = sum((fit_y$coefficients %*% t(Xc_y_c0)) * (fit_d$coefficients %*%
                                                                 t(Xc_y_c0)) * t(w_y))
              
              data_x[, 1] <- nu_d
              mat_x0[, 1] <- nu_d
              ### compute the process
              
              reg <-
                rq(
                  frml_main,
                  tau = rules[, 1],
                  data = mat_x0,
                  method = meth
                )
              
              Int_x_mat = matrix(0, dim(rules)[1], dim(Xc_all)[1])
              for (j in 1:dim(Xc_all)[1]) {
                zp <- predict(reg, newdata = mat_x[j, ])
                Int_x_mat[, j] =  rev(c(zp))
              }
              
              integrand = Int_y_mat * Int_x_mat * (mat_rule)
              integrand = colSums(integrand)
              Int_yx_mat = mean(integrand)
              
              #### for lower bounds
              mat_x0[, 1] = -mat_x0[, 1]
              reg <-
                rq(
                  frml_main ,
                  tau = rules[, 1],
                  data = mat_x0,
                  method = meth
                )
              
              Int_x_matm = matrix(0, dim(rules)[1], dim(Xc_all)[1])
              for (j in 1:dim(Xc_all)[1]) {
                zp <- predict(reg, newdata = mat_x[j, ])
                Int_x_matm[, j] = rev(c(zp))
              }
              
              integrandm = Int_y_mat * Int_x_matm * (mat_rule)
              integrandm = colSums(integrandm)
              
              # # x11()
              # integrandm[1]
              # # plot(rules[,1], Int_y_mat[,1]*Int_x_matm[,1], type="l")
              Int_yx_matm = mean(integrandm)
              
              bounds[k, 2] =  (off + Int_yx_mat) / sum(w_x * eta_d ^ 2) #  c((t(delta_x)%*%V)%*%delta_y) + Int_yx_mat
              bounds[k, 1] =  -(-off  + Int_yx_matm) / sum(w_x * eta_d ^ 2)  #- (  -c((t(delta_x)%*%V)%*%delta_y) + Int_yx_matm)
            }
            # bounds
            
          }
        }
      }
      return(bounds)
    }
    