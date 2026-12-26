# Nonnegative time profiles with an additive mean and fixed background.
.ordered <- function(y,phi,offset,cap,radius=40L,sweeps=6L,rounds=1L,cutoff=6,
                     prices=NULL,materialize=FALSE,merge=TRUE,ic="chen_li",scope="local",alpha=.05,P,ncores=1L,
                     shape_id=c(0L,0L)) {
  n <- nrow(y); p <- ncol(y)
  if(length(radius)!=1L || !is.finite(radius) || radius<2 || radius>=n ||
      radius!=as.integer(radius) || cutoff<=0 || rounds<0) stop("Check ordered support radius, rounds and cutoff.")
  auto <- is.null(offset)
  # Only Poisson deviance is homogeneous of degree one in (y,mu).
  unit <- if(P$id==1L)phi else 1
  trials <- if(length(P$w)==1L && (is.null(P$obs) || all(P$obs))) matrix(as.double(P$w),1,1) else as.matrix(P$w)
  storage.mode(trials) <- "double"
  b <- if(auto) matrix(0,n,p) else {
    a <- if(length(offset)==1) matrix(offset,n,p) else as.matrix(offset)
    stopifnot(identical(dim(a),dim(y)),all(is.finite(a)),min(a)>=0)
    if(P$id==1L) pmax(a/unit,1e-10) else a*1.0
  }
  width <- min(n,2*radius+1)
  if(is.null(prices)) prices <- c(log(n)*log(log(n*p)),log(p)*log(log(n*p)),
                                  max(p,width)*log(min(p,width))+2*log(n))
  stopifnot(length(prices)==3L,all(is.finite(prices)),min(prices)>=0)
  kernel <- ordered_fit
  mode <- match(ic,c("prediction","support"),0L)
  r <- kernel(y/unit,b,auto,radius,cap,prices[1],prices[2],prices[3],sweeps,rounds,
              cutoff,merge,mode,scope=="local",alpha,P$id,phi/unit,P$theta,P$hi,
              trials,if(P$id<0L)unclass(P$f) else list(),ncores,
              as.integer(shape_id[1L]),as.integer(shape_id[2L]))
  k <- length(r$centers)
  i <- which(r$local>0,arr.ind=TRUE)
  U <- Matrix::sparseMatrix(i=i[,1]+r$centers[i[,2]]-radius-1L,j=i[,2],
                             x=r$local[i]*unit,dims=c(n,k))
  V <- r$V
  tr <- r$trace
  tr$stage <- c("null","dictionary","sweep","addition","null retained","merge")[tr$stage+1L]
  if (all(shape_id == 0L)) stopifnot(all(diff(tr$Q[-1])<=1e-5*(1+head(tr$Q[-1],-1))))
  Q <- tail(tr$Q,1)
  if(!is.finite(Q))stop("Non-finite ordered objective. Check family, dispersion and background.")
  ans <- list(k=k,U=U,V=V,a=0,offset=b*unit,dispersion=phi,gic=Q,trace=tr,
            penalty=r$penalty,prices=prices,
            centers=r$centers,radius=radius,peak_cutoff=cutoff,estimated_background=auto,solver="ordered",
            cap_reached=any(tr$k>=cap),constrained=TRUE)
  if(mode>0L){
    dg <- t(r$diagnostics)
    colnames(dg) <- c("strength","rows","columns","component","entries")
    ans$calibration <- as.data.frame(dg)
  }
  ans$loss <- ans$gic-ans$penalty
  if(materialize) ans$mu <- ans$eta <- ans$offset+as.matrix(Matrix::tcrossprod(U,V))
  ans
}
