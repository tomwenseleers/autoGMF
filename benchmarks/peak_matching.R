# Shared one-to-one assignment for elution profiles and spectra.
# The historical 'acid' flag labels the broad-peak subset in the Atlas study.
library(bestrankGMF)
library(Matrix)
score_case <- function(id,d,f,sec,algorithm="ordered") {
  H <- d$H
  P <- d$P
  h <- f$U; v <- f$V
  k <- ncol(h); truth <- ncol(H)
  norm <- function(a) sqrt(Matrix::colSums(a^2))
  cu <- as.matrix(Matrix::crossprod(H,h))/outer(norm(H),norm(h))
  cv <- as.matrix(P%*%v)/outer(norm(t(P)),norm(v))
  eligible <- cu>=.70 & cv>=.70
  cost <- matrix(0,max(k,truth),max(k,truth))
  cost[seq_len(truth),seq_len(k)] <- (truth+1+cu*cv)*eligible
  sel <- as.integer(clue::solve_LSAP(cost,maximum=TRUE))[seq_len(truth)]
  matched <- which(cost[cbind(seq_len(truth),sel)]>0)
  ij <- cbind(matched,sel[matched])
  area <- Matrix::colSums(h)*colSums(v)
  err <- area[sel[matched]]/d$A[matched]-1
  pairs <- data.frame(id=rep(id,length(matched)),i=matched,j=sel[matched],time=cu[ij],spectrum=cv[ij],
                  relative_error=err,acid=d$acid[matched])
  m <- length(matched)
  mu <- f$offset+as.matrix(Matrix::tcrossprod(h,v))
  dev <- 2*sum(mu-d$y+ifelse(d$y>0,d$y*log(d$y/mu),0))/d$unit
  stopifnot(abs(f$gic-f$penalty-dev)<1e-6*(1+dev),min(h,v)>=0)
  metrics <- data.frame(id,algorithm,n=nrow(d$y),p=ncol(d$y),unit=d$unit,truth,k,matched=m,
    FP=k-m,FN=truth-m,precision=m/k,recall=m/truth,F1=2*m/(truth+k),med_time=median(pairs$time),
    med_spec=median(pairs$spectrum),med_abs_rel=median(abs(err)),acid_total=sum(d$acid),
    acid_matched=sum(pairs$acid),dev,gic=f$gic,seconds=sec,bound=f$cap_reached)
  list(metrics=metrics,pairs=pairs)
}
