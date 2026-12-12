library(bestrankGMF)
cases <- list(gaussian=c("identity","log","inverse"),
              poisson=c("identity","log","sqrt"),
              binomial=c("logit","probit","cloglog","cauchit","log"),
              Gamma=c("identity","log","inverse"),
              inverse.gaussian=c("identity","log","inverse","1/mu^2"),
              quasipoisson=c("identity","log","sqrt"),
              quasibinomial=c("logit","probit","cloglog","cauchit","log"),
              NB=c("log","identity","sqrt"),Bernoulli="logit",
              normalNN="identity",poissonNN="identity",NBfixed="log",
              binomial="identity",quasibinomial="identity",gaussian="logit")
settings <- data.frame(family=rep(names(cases),lengths(cases)),link=unlist(cases,use.names=FALSE))
# Independent inverse-Gaussian variates with variance phi times mu^3.
rig <- function(mu,phi) {
  h <- mu*phi*rnorm(length(mu))^2
  x <- mu/(1+h/2+sqrt(h+h^2/4))
  ifelse(runif(length(mu))<=mu/(mu+x),x,mu^2/x)
}
generate <- function(s,seed,k=3L,n=132L,p=104L){
  set.seed(140000L+seed+100L*s+10000L*k)
  nm <- settings$family[s]
  link <- settings$link[s]
  nn <- endsWith(nm,"NN")
  linkarg <- if((link=="identity" && nm%in%c("binomial","quasibinomial")) ||
                (link=="logit" && nm=="gaussian"))make.link(link) else link
  f <- switch(nm,NB=gmf_nb(link=link),NBfixed=gmf_nb(8),Bernoulli=binomial(),
       normalNN=gaussian(),poissonNN=poisson("identity"),match.fun(nm)(link=linkarg))
  fac <- function(n)matrix(sample(c(-1,1),n*k,TRUE),n,k)
  x <- tcrossprod(fac(n),fac(p))
  if(nn){
    U <- matrix(runif(n*k),n)
    V <- matrix(runif(p*k),p)
    U[U<.5] <- 0; V[V<.5] <- 0
    x <- tcrossprod(U,V)
  }
  trials <- 1
  phi <- 1
  if(nm %in% c("gaussian","normalNN")){
    phi <- switch(link,identity=1,log=.09,inverse=.01,logit=.01)
    eta <- switch(link,identity=if(nn)6*x else .7*x,log=1+.22*x,inverse=1+.15*x,
                 logit=.55*x)
  }else if(nm %in% c("Gamma","inverse.gaussian")){
    phi <- .02
    eta <- switch(link,identity=1+.2*x,log=.24*x,inverse=1+.18*x,"1/mu^2"=1+.22*x)
  }else if(nm %in% c("poisson","quasipoisson","poissonNN","NB","NBfixed")){
    if(nm=="quasipoisson")phi <- 3
    eta <- switch(link,log=2.3+.38*x,sqrt=5+.9*x,identity=if(nn).5+24*x else 30+7*x)
  }else{
    trials <- if(nm=="Bernoulli")1 else 12
    if(nm=="quasibinomial")phi <- 2.5
    eta <- switch(link,logit=if(trials==1)1.1*x else .65*x,cloglog=-.6+.38*x,
                  probit=.38*x,cauchit=.65*x,log=-1.05+.28*x,identity=.5+.115*x)
  }
  mu <- matrix(f$linkinv(c(eta)),n)
  y <- switch(nm,gaussian=,normalNN=rnorm(n*p,mu,sqrt(phi)),
    poisson=,poissonNN=,quasipoisson=phi*rpois(n*p,mu/phi),
    Gamma=rgamma(n*p,shape=1/phi,scale=mu*phi),inverse.gaussian=rig(mu,phi),
    NB=,NBfixed=rnbinom(n*p,mu=mu,size=8),
    quasibinomial={
      concentration <- (trials-phi)/(phi-1)
      prob <- rbeta(n*p,mu*concentration,(1-mu)*concentration)
      rbinom(n*p,trials,prob)/trials
    },rbinom(n*p,trials,mu)/trials)
  list(y=matrix(y,n),family=f,trials=trials,truth=k,nn=nn,
       offset=if(nm=="poissonNN").5 else NULL,true_mu=mu,phi=phi)
}
fit_draw <- function(s,seed,k=3L,ic="fgd",native=TRUE){
  d <- generate(s,seed,k)
  set.seed(8121+seed)
  tm <- system.time(z <- bestrankGMF(d$y,d$family,d$nn,offset=d$offset,trials=d$trials,
                       max_rank=6L,ic=ic,compiled=native))
  mu <- predict(z)
  Q <- sum(z$family$dev.resids(c(d$y),c(mu),rep(d$trials,length(mu))))/z$dispersion+z$penalty
  stopifnot(all(is.finite(mu)),max(abs(mu-z$mu))<1e-6,
    abs(Q-z$gic)<1e-5*(1+abs(Q)),!d$nn||!z$k||min(z$U,z$V)>=0,
    all(diff(if("accept"%in%names(z$trace))z$trace$Q[z$trace$accept] else
               head(z$trace$Q,z$k+1))<1e-6))
  data.frame(settings[s,],seed,ic,nn=d$nn,truth=k,k=z$k,hit=k==z$k,phi=d$phi,
      estimate=z$dispersion,theta=if(is.null(z$theta))NA else z$theta,
      rmse=sqrt(mean((mu-d$true_mu)^2)),seconds=unname(tm[3]),Q=z$gic)
}
run_families <- function(shard=1L,workers=1L){
  dir.create("runs",showWarnings=FALSE)
  jobs <- expand.grid(s=seq_len(nrow(settings)),seed=71:73,k=c(0L,3L))
  jobs <- subset(jobs,k==3L | seed<=72L)
  for(j in seq.int(shard,nrow(jobs),by=workers)){
    file <- sprintf("runs/grid%03d.csv",j)
    if(file.exists(file))next
    r <- do.call(rbind,lapply(c("prediction","support"),function(ic)
      with(jobs[j,], fit_draw(s,seed,k,ic))))
    write.csv(r,file,row.names=FALSE)
  }
}
