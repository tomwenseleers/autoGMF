# Counterfactual reruns on a fresh panel. Reuse the installed functions in
# a private environment, varying only the two effective dimensions.
library(bestrankGMF)
source("benchmarks/simulate.R")
variant <- function(how){
  if(how=="adaptive")return(bestrankGMF)
  en <- new.env(parent=asNamespace("bestrankGMF"))
  for(nm in c("bestrankGMF",".search",".state",".nuisance",".intercept",
              ".birth",".refit",".prune",".null",".adaptive",".estimate")){
    f <- get(nm,envir=asNamespace("bestrankGMF"))
    environment(f) <- en
    en[[nm]] <- f
  }
  en$component_price <- function(rows,columns,strength,ic,fraction_rows,
                                 fraction_columns,code,alpha){
    if(how=="participation"){
      rows <- rows*fraction_rows
      columns <- columns*fraction_columns
    }
    bestrankGMF::component_price(rows,columns,strength,ic,1,1,code,alpha)
  }
  en$bestrankGMF
}
ablation <- function(shard=1L,workers=1L,output="runs"){
  jobs <- expand.grid(heterogeneity=c("standard","wide"),amp=c(.55,0,1),
                      seed=101:112,stringsAsFactors=FALSE)
  dir.create(output,showWarnings=FALSE)
  for(i in seq.int(shard,nrow(jobs),by=workers)){
    path <- file.path(output,sprintf("ablate%03d.csv",i))
    if(file.exists(path))next
    a <- jobs[i,]
    d <- simulate_panel("scRNA",a$seed,n=240L,p=180L,amplitude=a$amp)
    if(a$heterogeneity=="wide"){
      # Multiply log depth by 2.5 and redraw. Preserve nuisance and signal.
      d$eta <- d$eta+1.5*d$offset
      d$offset <- 2.5*d$offset
      d$mu <- exp(d$eta)
      set.seed(193101+a$seed)
      d$train <- matrix(rnbinom(length(d$mu),mu=d$mu,size=8),nrow(d$mu))
    }
    k <- if(a$amp>0L)3L else 0L
    out <- list()
    for(ic in c("prediction","support"))for(how in c("nominal","participation","adaptive")){
      set.seed(193000+a$seed)
      fit <- variant(how)
      z <- fit(d$train,d$family,X=d$X,Z=d$Z,offset=d$offset,max_rank=7L,ic=ic)
      out[[length(out)+1L]] <- data.frame(a,ic,how,k=z$k,truth=k,exact=z$k==k,
          risk=twice_kl(d,predict(z)),cap=z$cap_reached)
    }
    write.csv(do.call(rbind,out),path,row.names=FALSE)
  }
}
