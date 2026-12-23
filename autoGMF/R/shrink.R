# Frobenius-risk shrinker on the retained empirical singular directions.
.weights_sv <- function(s,a,b){
  h <- s-a-b
  ab <- as.double(a)*b
  ifelse(h>2*sqrt(ab),sqrt(pmax(0,h^2-4*ab))/pmax(s,1.e-20),0)
}

.shrunken <- function(P,z) {
  # Match row and column information totals with a separable metric.
  W <- P$information
  r <- sqrt(pmax(rowMeans(W),1e-14))
  c <- sqrt(pmax(colMeans(W),1e-14)/max(1e-14,mean(W)))
  L <- svd(z$U*r)
  R <- svd(z$V*c)
  small <- crossprod(L$v,R$v)*outer(L$d,R$d)
  S <- svd(small)
  w <- .weights_sv(S$d^2/P$inflation,nrow(W)-ncol(P$X),ncol(W)-ncol(P$Z))
  U <- sweep(L$u%*%S$u,2,S$d*w,"*")/r
  V <- R$u%*%S$v/c
  step <- 1
  if(is.finite(P$lo)||is.finite(P$hi)||P$id<0L||is.null(P$native)){
    delta <- tcrossprod(U,V)-tcrossprod(z$U,z$V)
    while(step>1e-8 && !is.finite(.loss(P,z$eta+step*delta))) step <- step/2
    if(step<=1e-8)step <- 0
  }
  list(U=U,V=V,weights=w,step=step)
}
