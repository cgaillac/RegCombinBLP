#' Bootstrap/subsampling wrapper around \code{\link{bounds_BLP}}.
#'
#' One call with \code{sample1 = NULL} returns the point estimate on the
#' full sample; called inside a subsampling loop it returns the resampled
#' estimate for CI construction.
#'
#' @param sample1 a list with \code{subsample_x}, \code{subsample_y} vectors
#'   of row indices (one subsample per sample). If NULL, the full sample is
#'   used (point estimate mode).
#' @param Xc_x,Xnc,Xc_y,Wc_x,Wc_y,Y data matrices, same conventions as
#'   \code{\link{bounds_BLP}}.
#' @param w_x,w_y sampling weights.
#' @param dimXc,dimW,dimXnc dimensions of the various regressor blocks.
#' @param values as in \code{\link{bounds_BLP}}.
#' @param DP Reserved compatibility argument; must be FALSE.
#' @param full,FW,discrete,bootstrap,dK,unchanged,rule,factor,K_sel,dataset,
#'   O_only,exact,pool,expo passed through to
#'   \code{\link{bounds_BLP}}.
#'
#' @return the output of \code{\link{bounds_BLP}} evaluated on the requested
#'   sample.
#'
#' @seealso \code{\link{regCombin_BLP}}, \code{\link{bounds_BLP}}.
#' @keywords internal
compute_BLP <- function(sample1 = NULL,Xc_x,Xnc,Xc_y,Wc_x,Wc_y,Y,w_x =NULL,w_y=NULL,dimXc,dimW,dimXnc,
                        values=NULL,DP=FALSE,
                        full=FALSE,FW=FALSE,
                        discrete=FALSE,
                        bootstrap=FALSE,dK=2.5 ,unchanged = TRUE, rule=1,
                        factor=FALSE,K_sel=0,
                        dataset=0, 
                        O_only = FALSE,exact=1,
                        pool = TRUE,
                        expo = as.numeric(Sys.getenv("REGCOMBIN_K_EXPONENT", "0.15")), eq6_g = FALSE, cluster_method = "eq7",
                        fixed_g_spec = NULL, fixed_g_capture = NULL){
  
  if (!identical(DP, FALSE))
    stop("DP is a reserved compatibility argument and must be FALSE.")

  weights_x=w_x
  weights_y=w_y
  
  if(!is.null(sample1)){
    
    n_x = dim(Xnc)[1]
    n_y = dim(Y)[1]
    n_xy = min(n_x,n_y)
    T_xy  = (n_y/(n_x+n_y))*n_x
    
    if(bootstrap==FALSE){
      if(!FW  & !DP & !discrete){
        bs = rule*floor(sampling_rule_blp_main(T_xy))
      }else{
        bs = rule*floor(sampling_rule_blp_others(T_xy))
      }
      
      if(!is.null( weights_x)){
        bb = sample(1:n_x,bs, replace=FALSE) # prob=  weights_x)
      }else{
        bb = sample(1:n_x,bs, replace=FALSE)
      }
      
      weights_x= rep(1/dim(Xnc)[1],dim(Xnc)[1])
      
      if(!is.null(Xc_x)){
        Xc_xb = matrix(Xc_x[bb,],bs,dimXc)
      }else{
        Xc_xb =NULL
      }
      
      if(!is.null(Wc_x)){
        Wc_xb = matrix(Wc_x[bb,],bs,dimW)
      }else{
        Wc_xb =NULL
      }
      
      Xncb = as.matrix(Xnc[bb,],bs,dimXnc)
      weights_x =  matrix(weights_x[bb],bs,1)
      weights_x = weights_x/sum(weights_x)
      n_x = dim(Xncb)[1]
      
      if(!is.null( weights_y)){
        bby = sample(1:n_y,bs, replace=FALSE) # prob=  weights_y)
      }else{
        bby = sample(1:n_y,bs, replace=FALSE)
      }
      
      weights_y= rep(1/length(Y),length(Y))
      
      if(!is.null(Xc_y)){
        Xc_yb = matrix(Xc_y[bby,],bs,dimXc)
      }else{
        Xc_yb =NULL
      }
      
      if(!is.null(Wc_y)){
        Wc_yb = matrix(Wc_y[bby,],bs,dimW)
      }else{
        Wc_yb =NULL
      }
      
      Yb = matrix(Y[bby],bs,1)
      weights_y =  matrix(weights_y[bby],bs,1)
      weights_y = weights_y/sum(weights_y)
      n_y = dim(Yb)[1]
    }else{
      
      ######## boot 
      
      bs = floor(n_x/rule)
      
      if(!is.null( weights_x)){
        bb = sample(1:n_x,bs, replace=TRUE, prob=  weights_x)
      }else{
        bb = sample(1:n_x,bs, replace=TRUE)
      }
      
      weights_x= rep(1/dim(Xnc)[1],dim(Xnc)[1])
      
      if(!is.null(Xc_x)){
        Xc_xb = matrix(Xc_x[bb,],bs,dimXc)
      }else{
        Xc_xb =NULL
      }
      
      if(!is.null(Wc_x)){
        Wc_xb = matrix(Wc_x[bb,],bs,dimW)
      }else{
        Wc_xb =NULL
      }
      
      Xncb = matrix(Xnc[bb,],bs,dimXnc)
      weights_x =  matrix(weights_x[bb],bs,1)
      weights_x = weights_x/sum(weights_x)
      n_x = dim(Xncb)[1]
      
      bs =  floor(n_y/rule)
      if(!is.null( weights_y)){
        bby = sample(1:n_y,bs, replace=TRUE, prob=  weights_y)
      }else{
        bby = sample(1:n_y,bs, replace=TRUE)
      }
      
      weights_y= rep(1/length(Y),length(Y))
      
      if(!is.null(Xc_y)){
        Xc_yb = matrix(Xc_y[bby,],bs,dimXc)
      }else{
        Xc_yb =NULL
      }
      
      if(!is.null(Wc_y)){
        Wc_yb = matrix(Wc_y[bby,],bs,dimW)
      }else{
        Wc_yb =NULL
      }
      
      Yb = matrix(Y[bby],bs,1)
      weights_y =  matrix(weights_y[bby],bs,1)
      weights_y = weights_y/sum(weights_y)
      n_y = dim(Yb)[1]
    }
    
  }else{
    
    ## point estimate
    Wc_xb =Wc_x
    Wc_yb =Wc_y
    Xc_xb =Xc_x
    Xncb = Xnc
    Xc_yb = Xc_y
    Yb = Y
    
  }
  
  dataX =NULL
  dataP =NULL

  out <- bounds_BLP(Xncb,Yb,Xc_xb,Xc_yb,Wc_xb,Wc_yb,
                      w_x=weights_x,w_y=weights_y,
                      dimXc, dimW,values,full,FW,discrete,dK, unchanged,factor,K_sel,
                      dataset,  O_only,exact,
                      pool = pool, expo = expo, eq6_g = eq6_g,
                      cluster_method = cluster_method,
                      fixed_g_spec = fixed_g_spec, fixed_g_capture = fixed_g_capture ) 

  return(out)
  
}
