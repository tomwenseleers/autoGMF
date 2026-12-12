# Aspect ratios in sparse_pca.R. The input coefficient c multiplies sqrt(p/n)
# even after we centre the columns. The Gaussian residual has m independent rows.
library(bestrankGMF)
cutoffs <- function(n=96L, p=960L, centred=TRUE, t=12L, alpha=.05) {
  m <- n-as.integer(centred)
  stopifnot(m>=1L,p>=m,t>=1L,t<=p)
  beta <- m/p
  lambda <- 2*(1+beta)+8*beta/(1+beta+sqrt(1+14*beta+beta^2))
  h <- (lambda-1-beta)/sqrt(beta)
  z <- (h+sqrt(h^2-4))/2
  L <- log(p)+lchoose(p,t)
  threshold <- function(a,b,code) {
    d <- a+b+2*code
    x <- (d+sqrt(d^2+12*a*b))/2
    x+a+b+a*b/x
  }
  S <- threshold(m,t,L)
  Cs <- (sqrt(m)+sqrt(t)+sqrt(2*(L-log(alpha))))^2
  stopifnot(abs(threshold(m,p,0)-p*lambda)<1e-8,
            abs(component_price(m,t,S,code=L)$component-S)<1e-8,
            abs(component_price(m,t,S,"support",code=L,alpha=alpha)$component-Cs)<1e-8)
  data.frame(n,p,m,t,beta,edge=(sqrt(m)+sqrt(p))^2,GD=p*lambda,
             c_separation=sqrt(n/m),c_GD=z*sqrt(n/m),code=L,
             pred_crossing=S,support=Cs,
             c_oracle_mean=(S/m-1)/sqrt(p/n))
}
# The first step with the true unit loading v fixed has S=||Y_cent v||^2.
# Its marginal law is (1+c*sqrt(p/n))*chi^2_m under this Gaussian simulator.
# Evaluate at the search price, not the price of an oracle that knows v.
oracle_tail <- function(c, x=cutoffs()) {
  pchisq(x$pred_crossing/(1+c*sqrt(x$p/x$n)),x$m,lower.tail=FALSE)
}
if (sys.nframe()==0L) {
  a <- rbind(cutoffs(centred=FALSE),cutoffs(),cutoffs(p=7680))
  dir.create("runs/results",recursive=TRUE,showWarnings=FALSE)
  write.csv(a,"runs/results/cutoffs.csv",row.names=FALSE)
  print(a,digits=7)
  print(oracle_tail(c(.5,.8,1,1.3,1.8)))
  print(oracle_tail(c(.5,.8),cutoffs(p=7680)))
}
