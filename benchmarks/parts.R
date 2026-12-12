library(bestrankGMF)
# Jaccard matching is evaluated with unseen reference supports.
match_masks <- function(T,V){
  k <- ncol(T); h <- ncol(V)
  J <- matrix(0,max(k,h),max(k,h))
  if(h){
    I <- crossprod(1*T,1*V)
    J[seq_len(k),seq_len(h)] <- I/pmax(1,outer(colSums(T),colSums(V),"+")-I)
  }
  j <- as.integer(clue::solve_LSAP(J,maximum=TRUE))[seq_len(k)]
  v <- J[cbind(seq_len(k),j)]
  c(exact_parts=sum(v==1),mean_J=mean(v))
}
swimmer <- function(file){
  if(!file.exists(file))download.file("https://raw.githubusercontent.com/apduncan/cvanmf/main/src/cvanmf/data/swimmer/swimmer.tsv.gz",file,mode="wb")
  stopifnot(unname(tools::md5sum(file))=="7578897d508b717430ee226d493d3c5a")
  y <- 1*(t(as.matrix(read.delim(file,row.names=1,check.names=FALSE)))==39)
  id <- which(colSums(y)>0 & colSums(y)<nrow(y))
  key <- apply(y[,id],2,paste0,collapse="")
  groups <- split(id,match(key,unique(key)))
  V <- vapply(groups,function(ix)seq_len(ncol(y))%in%ix,logical(ncol(y)))
  H <- y[,vapply(groups,function(x)x[1],integer(1))]
  trunk <- which(colSums(y)==nrow(y))
  # Verify the exact Cartesian product structure used in the proof.
  exc <- (crossprod(H)==0)|diag(16)==1
  stopifnot(ncol(H)==16,nrow(unique(H))==256,all(rowSums(H)==4),
      all(colSums(H)==64),all(rowSums(exc)==4),all(exc%*%exc==4*exc),qr(y)$rank==13)
  load <- 1*V
  load[trunk,] <- .25
  stopifnot(all(tcrossprod(H,load)==y))
  list(y=y,truth=V,trunk=trunk)
}
run_parts <- function(file,shard=1L,workers=1L,output="runs"){
  dir.create(output,showWarnings=FALSE)
  a <- swimmer(file)
  for(seed in seq.int(shard,8,by=workers))for(data in c("anchor","swimmer")){
    for(noise in if(data=="swimmer")c(.02,.05,.10,.15) else c(.5,1.5)){
      if(data=="swimmer" && seed>4)next
      out <- file.path(output,sprintf("parts_%s_%02d_%03d.csv",data,seed,round(100*noise)))
      if(file.exists(out))next
      if(data=="swimmer"){
        set.seed(890000+101*(100+seed)+round(100*noise))
        prob <- noise+(1-2*noise)*a$y
        Y <- matrix(rbinom(length(prob),1,prob),nrow(prob))
        ref <- a$truth
        f <- binomial();phi <- 1;cap <- 22L
      }else{
        set.seed(47800+seed)
        # Both factors contain a scaled identity. A noiseless 5x5
        # identity submatrix certifies exact nonnegative rank five.
        fac <- function(n){
          x <- matrix(runif((n-5)*5),n-5)
          x[x<.73] <- 0
          rbind(diag(5),x)
        }
        U <- fac(160);V <- fac(120)
        prob <- 6*tcrossprod(U,V)
        Y <- prob+matrix(rnorm(length(prob),sd=noise),160)
        f <- gaussian();phi <- noise^2;cap <- 9L;ref <- V>0
      }
      ans <- lapply(c("prediction","support","chen_li"),function(ic){
        set.seed(120000+seed)
        t <- system.time(z <- bestrankGMF(Y,f,ic=ic,nonnegative=TRUE,sparse=TRUE,
                 dispersion=phi,max_rank=cap,sweeps=if(data=="swimmer")5L else 12L,cycles=3L))
        V <- z$V>0
        if(data=="swimmer")V[a$trunk,] <- FALSE
        metric <- match_masks(ref,V)
        data.frame(data,seed,noise,ic,truth=ncol(ref),k=z$k,hit=z$k==ncol(ref),as.list(metric),
            rmse=sqrt(mean((prob-predict(z))^2)),seconds=unname(t[3]))
      })
      write.csv(do.call(rbind,ans),out,row.names=FALSE)
    }
  }
}
