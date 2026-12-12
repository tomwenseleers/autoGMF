source("benchmarks/parts.R")
lcd <- function(file="cache/lcd-digits.csv",output="runs"){
  dir.create(output,showWarnings=FALSE)
  dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
  if(!file.exists(file))download.file("https://assets.datacamp.com/production/repositories/655/datasets/effd1557b8146ab6e620a18d50c9ed82df990dce/lcd-digits.csv",file,mode="wb")
  stopifnot(unname(tools::md5sum(file))=="0ac563cea30e6fc29b91349e4bb71c41")
  y <- as.matrix(read.csv(file,header=FALSE))
  idx <- which(colSums(y)>0)
  code <- apply(y[,idx],2,paste0,collapse="")
  groups <- split(idx,match(code,unique(code)))
  ref <- vapply(groups,function(h)seq_len(ncol(y))%in%h,logical(ncol(y)))
  stopifnot(qr(y)$rank==7L,ncol(ref)==7L,all(colSums(ref)==4))
  for(seed in 101:112)for(noise in c(.02,.05,.1,.15)){
    path <- file.path(output,sprintf("lcd_%03d_%02d.csv",seed,round(100*noise)))
    if(file.exists(path))next
    set.seed(530000+101*seed+round(100*noise))
    prob <- noise+(1-2*noise)*y
    Y <- matrix(rbinom(length(prob),1,prob),nrow(y))
    ans <- list()
    for(law in c("bernoulli","gaussian"))for(ic in c("prediction","support","chen_li")){
      set.seed(seed+870000)
      f <- if(law=="bernoulli")binomial() else gaussian(make.link("logit"))
      tm <- system.time(z <- bestrankGMF(Y,f,ic=ic,nonnegative=TRUE,sparse=TRUE,
                     max_rank=10L,sweeps=5L,cycles=3L))
      metric <- match_masks(ref,z$V>0)
      ans[[length(ans)+1L]] <- data.frame(law,seed,noise,ic,truth=7L,k=z$k,hit=z$k==7L,as.list(metric),
            rmse=sqrt(mean((prob-predict(z))^2)),seconds=unname(tm[3]))
    }
    write.csv(do.call(rbind,ans),path,row.names=FALSE)
  }
}
