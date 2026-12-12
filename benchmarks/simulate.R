# Entirely synthetic matrices. "GWAS" refers to the genotype/ancestry
# adjustment problem. No biological samples or published genotypes are used.
# Twice marginal KL. MASS::negative.binomial()$dev.resids assumes counts
# and uses pmax(1,y), which adds a constant at fractional population means.
twice_kl <- function(d,m){
  a <- d$mu
  if(d$panel=="scRNA"){
    theta <- 8
    return(mean(2*(a*log(a/m)-(a+theta)*log1p((a-m)/(theta+m)))))
  }
  mean(d$family$dev.resids(c(a),c(m),rep(d$trials,length(a))))
}
simulate_panel <- function(panel=c("scRNA","GWAS","GWAS_LD"),seed=1L,
                    k=3L,n=180L,p=240L,amplitude=1) {
  panel <- match.arg(panel)
  set.seed(530000+seed+1000L*(panel!="scRNA"))
  gaussian <- function(a,b)matrix(rnorm(a*b),a,b)
  batch <- rep(c(-1,1),length.out=n)
  X <- cbind(intercept=1,batch=batch)
  Z <- matrix(scale(rnorm(p)),p,1,dimnames=list(NULL,"technical"))
  # Three types and a continuous state in the cell model. Three genotype
  # axes represent two ancestry contrasts and an ancestry gradient.
  cl <- sample(rep(1:3,length.out=n))
  R <- cbind(model.matrix(~factor(cl))[,2:3],rnorm(n),gaussian(n,k))
  Q <- function(X)qr.Q(qr(X))
  U <- Q(qr.resid(qr(X),R[,seq_len(max(1,k)),drop=FALSE]))[,seq_len(k),drop=FALSE]*sqrt(n)
  V <- gaussian(p,k)
  if(panel=="scRNA"){
    V[matrix(runif(p*k),p,k)<.6] <- 0
    base <- pmax(-3,pmin(1.7,rnorm(p,-.45,1.05)))
    A <- cbind(base,rnorm(p,sd=.23))
    B <- qr.resid(qr(X),matrix(rnorm(n,sd=.14),n))
    offset <- matrix(rep(rnorm(n,-.08,.46),p),n)
    scale <- .39*amplitude
    fam <- bestrankGMF::gmf_nb(8)
    trials <- 1
  }else{
    # Minor allele frequencies, population structure and genotyping batch.
    A <- cbind(qlogis(runif(p,.045,.48)),rnorm(p,sd=.17))
    B <- qr.resid(qr(X),matrix(rnorm(n,sd=.10),n))
    offset <- matrix(0,n,p)
    scale <- .39*amplitude
    fam <- binomial()
    trials <- 2
  }
  V <- qr.resid(qr(Z),V)*scale
  eta <- offset+tcrossprod(X,A)+tcrossprod(B,Z)+tcrossprod(U,V)
  mu <- matrix(fam$linkinv(c(eta)),n)
  draw <- function(){
    if(panel=="scRNA")return(matrix(rnbinom(n*p,mu=mu,size=8),n))
    if(panel=="GWAS")return(matrix(rbinom(n*p,2,mu)/2,n))
    # Independent haplotypes, Gaussian copula with decaying within-block LD.
    hap <- function(){
      g <- gaussian(n,p)
      for(j in 2:p)if((j-1L)%%10L)g[,j] <- .65*g[,j-1]+sqrt(1-.65^2)*g[,j]
      1*(pnorm(g)<mu)
    }
    (hap()+hap())/2
  }
  train <- draw()
  test <- draw()
  list(panel=panel,seed=seed,truth=k,train=train,test=test,mu=mu,eta=eta,
       U=U,V=V,X=X,Z=Z,family=fam,trials=trials,offset=offset)
}
