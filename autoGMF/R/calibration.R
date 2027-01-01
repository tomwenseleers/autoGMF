#' Calculate the penalty for including a component
#'
#' Calculate how much the scaled deviance should decrease to justify
#' retaining a rank-one term, all other terms being held fixed. Use
#' \code{prediction} to assess reconstruction and \code{support} to assess
#' the size of a component relative to what could be fitted to noise.
#' The two comparison criteria are available in \code{\link{gmf}}.
#'
#' @details If \eqn{d_i} is the conditional Fisher information for the
#' \eqn{i}th score, the row fraction is
#' \eqn{(\sum_i d_i)^2/(s\sum_i d_i^2)}, where \eqn{s} is the number of
#' rows considered. Define the column fraction analogously for the loadings.
#' Equal information gives a fraction of one. The effective dimensions
#' decrease only when the fitted strength exceeds the nominal noise edge.
#' The adjustment for unequal information is experimental.
#'
#' @param rows,columns Positive search dimensions, after nuisance adjustment.
#' @param strength Squared Fisher length of the fitted term.
#' @param ic Either \code{"prediction"} or \code{"support"}.
#' @param fraction_rows,fraction_columns Information participation fractions
#'   in (0,1]. One represents uniform exposure.
#' @param code Nonnegative natural-log search code length.
#' @param alpha Upper tail probability used by the support criterion.
#' @return Data frame of strengths, effective dimensions and component penalties.
#' @export
#' @example examples/component_price.R
component_price <- function(rows,columns,strength,ic=c("prediction","support"),
                 fraction_rows=1,fraction_columns=1,code=0,alpha=.05) {
  ic <- match.arg(ic)
  args <- list(rows,columns,strength,fraction_rows,fraction_columns,code)
  k <- max(lengths(args))
  stopifnot(all(lengths(args)%in%c(1L,k)), all(is.finite(unlist(args))),
            all(rows>0),all(columns>0),all(strength>=0),all(code>=0),
            all(fraction_rows>0 & fraction_rows<=1),
            all(fraction_columns>0 & fraction_columns<=1),
            length(alpha)==1L,alpha>0,alpha<1)
  edge <- (sqrt(rows)+sqrt(columns))^2
  omega <- pmax(0,1-edge/pmax(strength,.Machine$double.xmin))
  a <- rows*(1-omega*(1-fraction_rows))
  b <- columns*(1-omega*(1-fraction_columns))
  if(ic=="prediction"){
    gap <- pmax(2*sqrt(a*b),strength-a-b)
    spike <- (gap+sqrt(pmax(0,gap^2-4*a*b)))/2
    cost <- 2*(a+b+2*a*b/spike+code)
  }else cost <- (sqrt(a)+sqrt(b)+sqrt(2*(code-log(alpha))))^2
  data.frame(strength=strength,rows=a,columns=b,component=cost,code=code)
}

.adaptive <- function(P,U,V,eta) {
  # Freeze Fisher information at the fitted nuisance-only mean. Otherwise
  # approaching a probability boundary can drive the penalty towards zero.
  W <- P$information
  n <- nrow(U);p <- nrow(V)
  a <- if(P$sparse_u) U!=0 else matrix(TRUE,nrow(U),ncol(U))
  b <- if(P$sparse_v) V!=0 else matrix(TRUE,nrow(V),ncol(V))
  s <- colSums(a);t <- colSums(b)
  if(isTRUE(P$uniform)){
    strength <- W[1]*colSums(U*U)*colSums(V*V)
    ra <- rb <- rep(1,ncol(U))
  }else{
    A <- (W %*% (V*V))*a
    B <- crossprod(W,U*U)*b
    fraction <- function(A,s){
      z <- colSums(A^2)
      ifelse(z>0,pmin(1,pmax(1/s,colSums(A)^2/(s*z))),1)
    }
    strength <- colSums(A*U^2)
    ra <- fraction(A,s); rb <- fraction(B,t)
  }
  code <- (if(P$sparse_u)log(n)+lchoose(n,s) else 0) +
          (if(P$sparse_v)log(p)+lchoose(p,t) else 0)
  nn_u <- if (!is.null(P$nn_u)) isTRUE(P$nn_u) else isTRUE(P$nn)
  nn_v <- if (!is.null(P$nn_v)) isTRUE(P$nn_v) else isTRUE(P$nn)
  dx <- if(P$sparse_u||nn_u||is.null(P$X)) 0L else ncol(P$X)
  dz <- if(P$sparse_v||nn_v||is.null(P$Z)) 0L else ncol(P$Z)
  out <- component_price(pmax(1,s-dx),pmax(1,t-dz),strength/P$inflation,P$ic,ra,rb,code,P$alpha)
  out$component <- out$component*P$inflation
  out
}

# The sign is shared by all columns in the same block for each row.
.block_edges <- function(P,null){
  mu <- P$f$linkinv(c(null$eta))
  R <- (P$y-mu)*sqrt(P$w/(P$phi*P$f$variance(mu)))
  n <- nrow(R)
  top <- function(x){
    if(!any(x!=0))return(0)
    if(min(dim(x))>10L && requireNamespace("RSpectra",quietly=TRUE)){
      d <- tryCatch(RSpectra::svds(x,k=1L,nu=0L,nv=0L)$d,error=function(e)NULL)
      if(length(d)==1L && is.finite(d))return(d^2)
    }
    svd(x,nu=0L,nv=0L)$d[1]^2
  }
  replicate(P$permutations,{
    signs <- matrix(2*sample.int(2,n*max(P$blocks),TRUE)-3,n)
    X <- .remove(P$X,R*signs[,P$blocks,drop=FALSE])
    top(t(.remove(P$Z,t(X))))
  })
}

# Work in orthonormal design coordinates. Store the back transformation
# so coefficients in the submitted basis are directly available.
.basis <- function(X,n) {
  if(is.null(X))X <- matrix(0,n,0)
  X <- as.matrix(X)
  if(!is.numeric(X)||nrow(X)!=n||ncol(X)>=n||!all(is.finite(X)))
    stop("Design must be a finite numeric matrix with fewer columns than rows.")
  storage.mode(X) <- "double"
  if(!ncol(X))return(list(Q=X,map=matrix(0,0,0),original=X))
  z <- qr(X)
  if(z$rank<ncol(X))stop("Design columns must be linearly independent.")
  Q <- qr.Q(z)
  list(Q=Q,map=qr.coef(z,Q),original=X)
}
.project <- function(Q,Y)if(ncol(Q))Q%*%crossprod(Q,Y) else 0
.remove <- function(Q,Y)if(ncol(Q))Y-.project(Q,Y) else Y
.nuisance <- function(P,z) {
  if(!P$design)return(z)
  tmp <- P
  tmp$nn <- FALSE; tmp$nn_u <- FALSE; tmp$nn_v <- FALSE; tmp$nn_mode <- c(FALSE, FALSE)
  tmp$upper_bound <- c(Inf, Inf); tmp$angular <- c(0, 0)
  tmp$L_u <- NULL; tmp$L_v <- NULL; tmp$graph_lambda <- c(0, 0)
  tmp$shape_id <- c(0L, 0L)
  # Each fixed block leaves the other design and all factors in the offset.
  E <- z$eta
  A <- z$A;B <- z$B
  if(ncol(P$X)){
    a <- .sweep(tmp,E,P$X,A,c(0,0),1L,1L)
    E <- a$eta; A <- a$V
  }
  if(ncol(P$Z)){
    b <- .sweep(tmp,E,B,P$Z,c(0,0),1L,2L)
    E <- b$eta; B <- b$U
  }
  res <- .state(P,z$U,z$V,z$a,E,list(A=A,B=B))
  if(is.finite(res$gic)&&res$gic<=z$gic)res else z
}
# Decompose the fitted nuisance matrix as X A' + B Z' with X' B=0.
.coefs <- function(z,dx,dz) {
  z$A <- z$A%*%t(dx$map)
  z$B <- z$B%*%t(dz$map)
  z$X <- dx$original;z$Z <- dz$original
  z
}
