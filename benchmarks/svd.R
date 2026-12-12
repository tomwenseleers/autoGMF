# Wall times compare eight triplets against the adaptive selection path.
# Run this script without concurrent workers.
library(bestrankGMF)
library(Matrix)
speed <- function(reps=5L){
  out <- list()
  for(kind in c("dense","sparse")){
    set.seed(35001)
    k <- 8L
    if(kind=="dense"){
      n <- 1000L;p <- 500L
      U <- qr.Q(qr(matrix(rnorm(n*k),n)))
      V <- qr.Q(qr(matrix(rnorm(p*k),p)))
      y <- tcrossprod(sweep(U,2,seq(140,72,length.out=k),"*"),V)+matrix(rnorm(n*p),n)
    }else{
      n <- 5000L;p <- 2400L
      # Preserve sparsity in the rank-eight signal.
      y <- rsparsematrix(n,p,density=.005)/sqrt(.005)
      for(i in 1:k)y[i,i] <- y[i,i]+400-20*i
    }
    reference <- if(kind=="dense")svd(y,nu=0,nv=0)$d[1:k] else
       RSpectra::svds(y,k,opts=list(tol=1e-12))$d
    methods <- list(RSpectra=function()RSpectra::svds(y,k,opts=list(tol=1e-9))$d,
              irlba=function()irlba::irlba(y,nv=k)$d,
              svdr=function()irlba::svdr(y,k=k)$d,
              RcppML=function()RcppML::svd(y,k=k,resource="cpu")@d,
              automatic=function() {
                z <- bestrankGMF(y,dispersion=1,max_rank=20,materialize=FALSE)
                z$d[seq_len(z$k)]
              })
    if(kind=="dense"){
      methods$rsvd <- function()rsvd::rsvd(y,k=k,q=2)$d
      methods$base <- function()svd(y,nu=k,nv=k)$d[1:k]
    }
    for(j in 0:reps)for(m in sample(names(methods))){
      set.seed(36800+j)
      gc()
      count <- if(j==0L)1L else 6L
      T <- Sys.time()
      for(h in seq_len(count))r <- tryCatch(methods[[m]](),error=function(e)e)
      sec <- as.numeric(difftime(Sys.time(),T,units="secs"))/count
      if(inherits(r,"error")){message(m," ",conditionMessage(r));r <- numeric()}
      if(j==0L)next
      r <- sort(as.numeric(r),decreasing=TRUE)
      out[[length(out)+1L]] <- data.frame(kind,n,p,method=m,repetition=j,seconds=sec,
         returned=length(r),max_relative=if(length(r)>=k)max(abs(r[1:k]/reference-1)) else NA_real_)
    }
  }
  do.call(rbind,out)
}
