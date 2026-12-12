library(bestrankGMF)
source("benchmarks/simulate.R")
# Out-of-panel SNPs with no direct effects, plus one with a direct effect.
# This keeps the markers used for ancestry fitting out of the testing panel.
gwas_test <- function(d,adj){
  n <- nrow(d$train)
  set.seed(900000+d$seed)
  p <- 500L
  base <- qlogis(runif(p,.08,.42))
  link <- matrix(base,n,p,byrow=TRUE)+.39*tcrossprod(d$U,matrix(rnorm(3*p),p))
  G <- matrix(rbinom(n*p,2,plogis(link)),n)
  L <- qr(cbind(d$X,adj))
  G0 <- qr.resid(L,G)
  e <- matrix(rnorm(n*20),n)
  trait <- e+drop(d$U%*%c(.7,-.5,.4))
  R <- function(H,Y){
    y <- qr.resid(L,Y)
    r <- crossprod(H,y)/sqrt(outer(colSums(H^2),colSums(y^2)))
    df <- n-L$rank-1L
    2*pt(-abs(r)*sqrt(df/pmax(1-r^2,1e-14)),df)
  }
  pv <- R(G0,trait)
  alt <- R(G0[,1,drop=FALSE],trait+.4*G[,1])
  c(null05=mean(pv<.05),null001=mean(pv<.001),power05=mean(alt<.05))
}
run_blocks <- function(shard=1L,workers=1L,output="runs"){
  dir.create(output,showWarnings=FALSE)
  jobs <- expand.grid(amp=c(1,.55,0),seed=11:18)
  jobs <- subset(jobs,amp>0|seed<=14)
  for(i in seq.int(shard,nrow(jobs),by=workers)){
    path <- file.path(output,sprintf("block%03d.csv",i))
    if(file.exists(path))next
    a <- jobs[i,]
    d <- simulate_panel("GWAS_LD",a$seed,n=240L,p=180L,amplitude=a$amp)
    k <- if(a$amp>0)3L else 0L
    methods <- c("prediction","support","block_prediction","block_support","chen_li","batch_only","oracle","PCA3")
    result <- list()
    for(method in methods){
      set.seed(940000+a$seed)
      risk <- test <- inflation <- NA_real_
      if(method=="batch_only")U <- matrix(0,240,0) else
      if(method=="oracle")U <- d$U[,seq_len(k),drop=FALSE] else
      if(method=="PCA3")U <- svd(qr.resid(qr(d$X),d$train),nu=3,nv=0)$u else {
        fit <- bestrankGMF(d$train,d$family,X=d$X,Z=d$Z,trials=2,offset=d$offset,max_rank=7L,
                 ic=sub("block_","",method),blocks=if(startsWith(method,"block"))rep(1:18,each=10))
        U <- fit$U
        risk <- mean(d$family$dev.resids(c(d$mu),c(fit$mu),rep(2,length(d$mu))))
        test <- mean(d$family$dev.resids(c(d$test),c(fit$mu),rep(2,length(d$mu))))
        inflation <- if(length(fit$inflation))fit$inflation else 1
      }
      checks <- if(a$amp==1)gwas_test(d,U) else c(null05=NA_real_,null001=NA_real_,power05=NA_real_)
      result[[method]] <- data.frame(method,amplitude=a$amp,seed=a$seed,truth=k,selected=ncol(U),
                 hit=k==ncol(U),risk,test,inflation,as.list(checks))
    }
    out <- do.call(rbind,result)
    write.csv(out,path,row.names=FALSE)
    print(out[,1:8])
  }
}
