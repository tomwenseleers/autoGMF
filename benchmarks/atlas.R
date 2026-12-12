# From the repository root, after installing the package.
# Rscript --vanilla benchmarks/atlas.R [sample numbers, e.g. 1 4 7]
# Set GMF_ATLAS to the path of a verified archive to run offline.
source("benchmarks/peak_matching.R")

atlas_design <- function() {
  path <- Sys.getenv("GMF_ATLAS","")
  a <- if(nzchar(path)) gcms_id_spectra(path,download=FALSE) else gcms_id_spectra()
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  set.seed(171116L)
  present <- t(replicate(1000L,seq_len(16L) %in% sample.int(16L,8L)))
  stopifnot(all(rowSums(present)==8L),sum(present)==8000L)
  set.seed(171117L)
  pool <- sample.int(nrow(a$spectra),1000L)
  ri <- a$metadata$retention_index_value[pool]
  ord <- order(ri,pool)
  P <- as.matrix(a$spectra[pool[ord],])
  # Float the areas across both compounds and injections, in count units.
  area <- 1.94e6*exp(rnorm(1000,0,.5)+matrix(rnorm(16000,0,.65),1000))
  # Ten broad asymmetric peaks per library. These are simulation labels.
  broad <- round(seq(250,800,length.out=10))
  bg <- exp(rnorm(550,log(.55),1.6))
  list(present=present,P=P,area=area,ri=ri[ord],broad=broad,bg=bg,
       index=a$index[pool[ord]],sha256=a$sha256)
}

atlas_sample <- function(design,s,spacing=c("regular","ri")) {
  spacing <- match.arg(spacing)
  stopifnot(length(s)==1L,s %in% 1:16)
  n <- 10000L
  set.seed(171200L+s)
  idx <- which(design$present[,s])
  area <- design$area[idx,s]
  P <- design$P[idx,,drop=FALSE]
  ri <- design$ri
  at <- if(spacing=="regular") seq(40,n-40,length.out=1000) else
    40+(n-80)*(ri-min(ri))/diff(range(ri))
  # The two designs share identities, abundances, drift and bin widths.
  center <- at[idx]+.5*(s-1)*(1+.3*sin(2*pi*at[idx]/n))
  broad <- idx %in% design$broad
  e <- runif(n,.98,1.02)
  e <- e/mean(e)
  time <- cumsum(e)-e/2
  h <- lapply(seq_along(idx),function(j) {
    big <- log1p(area[j]/1.94e6)
    sigma <- 1.8*(1+.5*center[j]/n)*(1+.45*big)
    tau <- .8*(1+center[j]/n)*(1+1.5*big)
    d <- time-center[j]
    i <- which(d > -max(30,8*sigma) & d < 30+30*tau)
    z <- d[i]
    if (broad[j]) {
      width <- 22*(1+.45*big)
      w <- pmin(1,pmax(0,(z+22)/width))*exp(-pmax(0,z+22-width)/tau)
    } else {
      # Gaussian convolved with a one-sided exponential, evaluated in log scale.
      w <- exp(-z/tau+.5*(sigma/tau)^2+pnorm(z/sigma-sigma/tau,log.p=TRUE))/tau
    }
    w <- e[i]*w
    list(i=i,x=area[j]*w/sum(w))
  })
  H <- sparseMatrix(i=unlist(lapply(h,`[[`,"i")),j=rep(seq_along(idx),
      vapply(h,function(z)length(z$i),1L)),x=unlist(lapply(h,`[[`,"x")),dims=c(n,length(idx)))
  stopifnot(max(abs(Matrix::colSums(H)/area-1))<1e-10)
  mu <- as.matrix(H %*% P)+outer(e*(1+.25*sin(2*pi*time/n)),design$bg)
  list(y=matrix(rpois(length(mu),mu),n),H=H,P=P,A=area,unit=1,acid=broad,id=idx)
}

run_atlas <- function(samples=1:16,spacing=c("regular","ri"),output="runs/atlas",
                      methods=c("chen_li_global","prediction_global","support_global",
                                "chen_li_local","prediction_local","support_local")) {
  dir.create(output,showWarnings=FALSE,recursive=TRUE)
  design <- NULL
  for(s in samples) for(layout in spacing) {
    id <- sprintf("%s_%02d",layout,s)
    paths <- file.path(output,paste0(id,"_",methods,".csv"))
    if(all(file.exists(paths)))next
    if(is.null(design))design <- atlas_design()
    d <- atlas_sample(design,s,layout)
    for(j in seq_along(methods)){
      if(file.exists(paths[j]))next
      name <- methods[j]
      start <- Sys.time()
      fit <- bestrankGMF(d$y,poisson("identity"),nonnegative=TRUE,ordered=TRUE,
             max_rank=1500L,scope=sub("^.*_","",name),ic=sub("_[^_]+$","",name))
      elapsed <- as.numeric(difftime(Sys.time(),start,units="secs"))
      score <- score_case(id,d,fit,elapsed,name)
      # 'acid' in the legacy scorer denotes a simulated shape, not chemical identity.
      a <- score$metrics
      names(a) <- sub("^acid_","broad_",names(a))
      stopifnot(!a$bound,a$matched+a$FP==a$k,a$matched+a$FN==a$truth)
      tmp <- paste0(paths[j],".partial")
      utils::write.csv(a,tmp,row.names=FALSE)
      stopifnot(file.rename(tmp,paths[j]))
      cat(id,name,"true",a$truth,"selected",a$k,"matched",a$matched,
          "FP",a$FP,"missed",a$FN,"seconds",round(elapsed,2),"\n")
      flush.console()
      rm(fit)
    }
    rm(d)
  }
  invisible(NULL)
}

collect_atlas <- function(output="runs/atlas",dest="runs/results"){
  paths <- list.files(output,"^(regular|ri)_[0-9]+_.+\\.csv$",full.names=TRUE)
  if(length(paths)!=192L)stop("Complete all 16 samples, two layouts and six fits before pooling.")
  a <- do.call(rbind,lapply(paths,read.csv))
  a$spacing <- sub("_.*","",a$id)
  a$sample <- as.integer(sub("^.*_","",a$id))
  stopifnot(nrow(a)==192L,length(unique(a$id))==32L,length(unique(a$algorithm))==6L,
    all(table(a$id,a$algorithm)==1L),all(a$matched+a$FP==a$k),all(a$matched+a$FN==a$truth),
    all(tapply(a$truth,list(a$spacing,a$algorithm),sum)==8000),!any(a$bound),
    all(tapply(a$truth,a$sample,function(x)length(unique(x)))==1L))
  b <- aggregate(cbind(truth,k,matched,FP,FN)~spacing+algorithm,a,sum)
  b$F1 <- 2*b$matched/(b$k+b$truth)
  b$MAE <- aggregate(abs(k-truth)~spacing+algorithm,a,mean)[,3L]
  b$exact <- aggregate(I(k==truth)~spacing+algorithm,a,sum)[,3L]
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  write.csv(a,file.path(dest,"atlas.csv"),row.names=FALSE)
  write.csv(b,file.path(dest,"atlas_summary.csv"),row.names=FALSE)
  b
}
if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  run_atlas(if(length(args))as.integer(args) else 1:16)
  if(!length(args)) print(collect_atlas())
}
