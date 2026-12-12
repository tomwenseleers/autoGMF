# Fixed signal and sparse-spiked covariance with a known white-noise scale.
# An aspect ratio changes the threshold, so report normalized strength.
library(bestrankGMF)
run_spikes <- function(reps=40L){
 ans <- list()
 for(type in c("rectangular","covariance"))for(p in c(96L,384L,960L)){
  n <- 96L
  for(seed in seq_len(reps)){
    set.seed(443000L+seed+p+10000L*(type=="covariance"))
    normals <- function(n,p)matrix(rnorm(n*p),n,p)
    G <- normals(n,3)
    if(type=="covariance"){
      V <- matrix(0,p,3)
      ii <- sample.int(p,36)
      V[cbind(ii,rep(1:3,each=12))] <- sample(c(-1,1),36,TRUE)/sqrt(12)
    }else V <- qr.Q(qr(normals(p,3)))
    E <- normals(n,p)
    for(level in c(0,.8,1.3,1.8,2.4,4,8)){
      k <- if(level==0)0L else 3L
      # In the covariance experiment lambda = level * sqrt(p/n).
      U <- if(type=="covariance")G*sqrt(level*sqrt(p/n)) else
        qr.Q(qr(G))*sqrt(level*sqrt(n*p))
      M <- tcrossprod(U,V)
      Y <- M+E
      # One SVD path for all rules. Scores are computed on uncapped singular
      # values and checked against the public interface on the first seed.
      sv <- svd(Y,nu=10,nv=10)
      s <- sv$d^2
      price <- component_price(n,p,s)
      keep <- c(prediction=sum(s>price$component),
          support=sum(s>component_price(n,p,s,"support")$component),
          chen_li=sum(s>max(n,p)*log(min(n,p))),
          edge=sum(s>(sqrt(n)+sqrt(p))^2))
      z <- bestrankGMF(Y,ic="support",dispersion=1,max_rank=10L,null_draws=199L,materialize=FALSE)
      keep <- c(keep,simulated=z$k,known_rank=k)
      if(seed==1)for(m in c("prediction","support","chen_li")){
         f <- bestrankGMF(Y,ic=m,dispersion=1,max_rank=10L,materialize=FALSE)
         stopifnot(f$k==keep[m])
      }
      stopifnot(all(keep<=10L))
      risks <- vapply(keep,function(r){
        j <- seq_len(r)
        H <- if(!r)0 else tcrossprod(sweep(sv$u[,j,drop=FALSE],2,sv$d[j],"*"),sv$v[,j,drop=FALSE])
        sum((M-H)^2)/(n+p)
      },0.)
      overlap <- vapply(keep,function(r){
        if(!k||type!="covariance")return(NA_real_)
        if(!r)return(0.)
        j <- order(rowSums(sv$v[,seq_len(r),drop=FALSE]^2),decreasing=TRUE)[1:36]
        mean(j%in%ii)
      },0.)
      ans[[length(ans)+1L]] <- data.frame(type,p,n,seed,level,truth=k,method=names(keep),
                selected=unname(keep),exact=unname(keep)==k,loss=unname(risks),overlap)
    }
  }
  cat(type,p,"\n")
 }
 do.call(rbind,ans)
}
