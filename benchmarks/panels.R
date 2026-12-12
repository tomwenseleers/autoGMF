# Run from the repository root with the installed package.
library(bestrankGMF)
source("benchmarks/simulate.R")
panel_run <- function(d,method,cap=7L) {
  set.seed(319386+d$seed)
  Y <- d$train;n <- nrow(Y);p <- ncol(Y)
  w <- matrix(d$trials,n,p)
  status <- "ok"
  fit_time <- system.time({
    if(method%in%c("EVR","OHT","onatski","sgd_oracle")){
      arg <- list(Y=Y,X=d$X,Z=d$Z,offset=d$offset,weights=w,family=d$family)
      if(method=="sgd_oracle")k <- d$truth else{
        r <- do.call(sgdGMF::sgdgmf.rank,c(arg,list(maxcomp=cap,method=tolower(method),type.reg="glm")))
        k <- r$ncomp
      }
      if(k<1L||k>cap){
        mu <- NULL;U <- NULL;status <- "outside fit range"
      }else{
        m <- do.call(sgdGMF::sgdgmf.fit,c(arg,list(ncomp=k,method="airwls",control.alg=list(maxiter=50))))
        mu <- m$mu
        U <- qr.resid(qr(d$X),m$U)
      }
    }else{
      adjusted <- method!="no_design"
      F <- if(method=="estimate_nb")gmf_nb() else d$family
      z <- bestrankGMF(Y,F,X=if(adjusted)d$X,Z=if(adjusted)d$Z,offset=d$offset,
           trials=w,max_rank=cap,ic=if(method%in%c("no_design","estimate_nb"))"prediction" else method)
      mu <- predict(z)
      U <- z$U;k <- z$k
      if(z$cap_reached)status <- "ceiling"
      stopifnot(max(abs(mu-z$mu))<1e-6,
        abs(sum(z$family$dev.resids(c(Y),c(mu),c(w)))-z$loss)<1e-5*(1+z$loss))
      if(adjusted && k>0L)stopifnot(max(abs(crossprod(d$X,z$U)))<1e-6,max(abs(crossprod(d$Z,z$V)))<1e-6)
    }
  })
  risk <- rmse <- testdev <- overlap <- NA_real_
  if(!is.null(mu)){
    # Twice conditional KL, up to numerical roundoff.
      risk <- twice_kl(d,mu)
    rmse <- sqrt(mean((mu-d$mu)^2))
    testdev <- mean(d$family$dev.resids(c(d$test),c(mu),c(w)))
    if(d$truth>0L){
      overlap <- if(k==0L)0 else sum(crossprod(qr.Q(qr(d$U)),qr.Q(qr(U)))^2)/max(k,d$truth)
    }
  }
  data.frame(panel=d$panel,seed=d$seed,method,truth=d$truth,k,exact=k==d$truth,risk,rmse,testdev,overlap,
             seconds=unname(fit_time[3]),status)
}

run_panels <- function(shard=1L,workers=1L,output="runs"){
  dir.create(output,showWarnings=FALSE)
  jobs <- expand.grid(panel=c("scRNA","GWAS","GWAS_LD"),amplitude=c(1,.55,0),
                     seed=11:18,stringsAsFactors=FALSE)
  jobs <- subset(jobs,amplitude!=0 | seed<=14)
  for(i in seq.int(shard,nrow(jobs),by=workers)){
    file <- file.path(output,sprintf("panel%03d.csv",i))
    if(file.exists(file))next
    a <- jobs[i,]
    d <- simulate_panel(a$panel,a$seed,n=240L,p=180L,amplitude=a$amplitude)
    if(a$amplitude==0)d$truth <- 0L
    methods <- c("prediction","support","fgd","chen_li","no_design","onatski","EVR","OHT",
                 if(d$panel=="scRNA")"estimate_nb")
    z <- do.call(rbind,lapply(methods,function(m)panel_run(d,m)))
    z$amplitude <- a$amplitude
    z$zero_fraction <- mean(d$train==0)
    write.csv(z,file,row.names=FALSE)
    print(z[,c("panel","seed","method","truth","k","risk","seconds")])
  }
}
