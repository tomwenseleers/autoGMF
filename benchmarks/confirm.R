library(bestrankGMF)
source("benchmarks/simulate.R")
# Independent confirmation seeds. Each replicate evaluates population KL
# and an independent response draw without re-estimating the nuisance terms.
confirm <- function(shard=1L,workers=1L,output="runs"){
  jobs <- expand.grid(panel=c("scRNA","GWAS","GWAS_LD"),amplitude=c(.55,1,0),
                     seed=41:52,stringsAsFactors=FALSE)
  jobs <- subset(jobs,amplitude!=0|seed<=46L)
  dir.create(output,showWarnings=FALSE)
  for(i in seq.int(shard,nrow(jobs),by=workers)){
    file <- file.path(output,sprintf("confirm%03d.csv",i))
    if(file.exists(file))next
    a <- jobs[i,]
    d <- simulate_panel(a$panel,a$seed,n=240L,p=180L,amplitude=a$amplitude)
    k <- if(a$amplitude==0)0L else 3L
    blocks <- if(a$panel=="GWAS_LD")rep(1:18,each=10) else NULL
    w <- rep(d$trials,length(d$train))
    eval_mean <- function(m,fit,ic){
      risk <- twice_kl(d,m)
      future <- mean(d$family$dev.resids(c(d$test),c(m),w))
      data.frame(panel=a$panel,amplitude=a$amplitude,seed=a$seed,ic,truth=k,k=fit$k,
          hit=fit$k==k,risk,future,rmse=sqrt(mean((m-d$mu)^2)))
    }
    out <- list()
    for(ic in c("prediction","support","fgd","chen_li")){
      set.seed(193000+a$seed)
      f <- bestrankGMF(d$train,d$family,X=d$X,Z=d$Z,offset=d$offset,trials=w[1],
              max_rank=7L,ic=ic,blocks=if(ic%in%c("prediction","support"))blocks)
      out[[ic]] <- eval_mean(predict(f),f,ic)
      if(ic=="prediction")out$shrink <- eval_mean(predict(f,shrink=TRUE),f,"shrink")
    }
    write.csv(do.call(rbind,out),file,row.names=FALSE)
  }
}
