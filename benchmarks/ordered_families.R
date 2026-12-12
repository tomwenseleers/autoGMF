# Same 12 time profiles and spectra within each replicate, different
# measurement models. Noise levels illustrate the API, not equal SNR.
library(bestrankGMF)
run_ordered_families <- function(reps=10L) {
  draws <- list()
  for (j in seq_len(reps)) {
    set.seed(305000L+j)
    n <- 600L; p <- 32L; k <- 12L
    H <- outer(seq_len(n),seq(40,560,length.out=k)+runif(k,-10,10),
               function(i,a)exp(-.5*((i-a)/3)^2))
    V <- replicate(k,{x <- numeric(p);x[sample.int(p,10)] <- runif(10,.5,1);x})
    M <- tcrossprod(H,V)
    for (name in c("Gaussian","Poisson","quasi-Poisson","Gamma","inverse Gaussian",
                   "NB2","binomial","quasi-binomial")) {
      spec <- switch(name,Gaussian=list(gaussian(),.04,0,8),
        Poisson=list(poisson("identity"),1,.3,150),
        "quasi-Poisson"=list(quasipoisson("identity"),3,.9,450),
        Gamma=list(Gamma("identity"),.01,1,6),
        "inverse Gaussian"=list(inverse.gaussian("identity"),.001,1,6),
        NB2=list(gmf_nb(70,"identity"),1,.3,150),
        binomial=list(binomial("identity"),1,.05,.75),
        "quasi-binomial"=list(quasibinomial("identity"),2,.05,.75))
      phi <- spec[[2]]; b <- spec[[3]]; mu <- b+spec[[4]]*M
      w <- if(grepl("binomial",name))200L else 1L
      invgauss <- function(mu,phi) {
        z <- mu*phi*rchisq(length(mu),1)/2
        x <- mu/(1+z+sqrt(z*(2+z)))
        ifelse(runif(length(mu))<=mu/(mu+x),x,mu^2/x)
      }
      y <- matrix(switch(name,
        Gaussian=rnorm(n*p,mu,sqrt(phi)),
        Poisson=rpois(n*p,mu),
        "quasi-Poisson"=phi*rpois(n*p,mu/phi),
        Gamma=rgamma(n*p,1/phi,scale=mu*phi),
        "inverse Gaussian"=invgauss(mu,phi),
        NB2=rnbinom(n*p,mu=mu,size=70),
        binomial=rbinom(n*p,w,mu)/w,
        "quasi-binomial"=rbinom(n*p,w/phi,mu)/(w/phi)),n)
      for (ic in c("prediction","support","chen_li")){
        fit <- bestrankGMF(y,spec[[1]],ordered=TRUE,nonnegative=TRUE,offset=b,
               trials=w,dispersion=phi,radius=18L,max_rank=36L,ic=ic)
        pred <- predict(fit)
        dev <- sum(fit$family$dev.resids(c(y),c(pred),rep(w,n*p)))/phi
        stopifnot(isTRUE(all.equal(fit$loss,dev,tolerance=1e-7)),all(pred>=b-1e-8))
        draws[[length(draws)+1L]] <- data.frame(family=name,rep=j,ic,truth=k,
          k=fit$k,exact=fit$k==k,relative_error=sqrt(sum((pred-mu)^2)/sum((mu-b)^2)),
          bound=fit$cap_reached)
      }
    }
  }
  do.call(rbind,draws)
}
if (sys.nframe()==0L) {
  dir.create("runs/results",recursive=TRUE,showWarnings=FALSE)
  a <- run_ordered_families()
  print(aggregate(exact~family+ic,a,sum))
  write.csv(a,"runs/results/ordered_families.csv",row.names=FALSE)
}
