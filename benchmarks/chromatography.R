library(bestrankGMF)
library(Matrix)
experiment <- Sys.getenv("GMF_ARCHIVE","inputs/experiment")
load_case <- function(id) {
  if(grepl("^sample_",id)) {
    inp <- file.path(experiment,"input",paste0(id,".cdf"))
    man <- read.csv(file.path(experiment,"inputs.csv"))
    stopifnot(unname(tools::md5sum(inp))==man$md5[man$sample==id])
    nc <- ncdf4::nc_open(inp)
    on.exit(ncdf4::nc_close(nc))
    stopifnot(all(ncdf4::ncvar_get(nc,"point_count")==550))
    y <- matrix(ncdf4::ncvar_get(nc,"intensity_values"),10000,byrow=TRUE)
    # Verify an exact count lattice on the observed signal itself.
    unit <- min(y[y>0])
    stopifnot(max(abs(y/unit-round(y/unit)))<1e-6)
    tr <- readRDS(file.path(experiment,"truth.rds"))[[id]]
    return(list(y=y,unit=unit,H=tr$H,P=tr$P,A=tr$area,acid=tr$acid))
  }
  load(Sys.getenv("GMF_SPECTRA","inputs/simulatedSpectra.rda"))
  source(Sys.getenv("GMF_SIMULATOR","inputs/simulateGCMS.R"),local=TRUE)
  pop <- simulatedSpectra
  if(grepl("^pool_",id)) {
    attr0 <- attr(pop,"RT")
    set.seed(34901)
    ix <- sample.int(nrow(pop),1000L)
    pop <- pop[ix,]
    attr(pop,"RT") <- attr0[ix]
  }
  seed <- as.integer(sub("^.*_","",id))
  z <- simulateGCMS(n=10000,k=500,S=pop,bg_scale=100,seed_compounds=seed,seed_peaks=seed+333)
  list(y=z$D,unit=1,H=z$W_true,P=as.matrix(z$H_true),A=Matrix::colSums(z$W_true),
      acid=rep(FALSE,500))
}
source("benchmarks/peak_matching.R")

# Public, self-contained simulation. No library spectra are needed.
toy_chromatogram <- function(seed=701,n=10000L,p=258L,k=500L){
  set.seed(seed)
  # Draw 500 of 1000 spectra with six to fourteen characteristic channels.
  pop <- matrix(0,1000,p)
  for(i in 1:1000){
    j <- sample.int(p,sample(6:14,1))
    pop[i,j] <- rexp(length(j))
  }
  P <- pop[sample.int(1000,k),,drop=FALSE]
  P <- P/rowSums(P)
  c <- sort(runif(k,15,n-15))
  H <- vapply(c,function(a)dnorm(seq_len(n),a,runif(1,1.8,4)),numeric(n))
  A <- exp(runif(k,log(700),log(40000)))
  H <- sweep(H,2,A/colSums(H),"*")
  mu <- H%*%P + .2
  y <- matrix(rpois(n*p,mu),n)
  list(y=y,unit=1,H=H,P=P,A=A,acid=rep(FALSE,k))
}
run_chrom <- function(ids=paste0("toy_",701:705),output="runs"){
  dir.create(output,showWarnings=FALSE)
  for(id in ids){
    path <- file.path(output,paste0("chrom_",id,".csv"))
    if(file.exists(path))next
    toy <- startsWith(id,"toy_")
    d <- if(toy)toy_chromatogram(as.integer(sub("^toy_","",id))) else load_case(id)
    family <- if(d$unit==1)poisson("identity") else quasipoisson("identity")
    out <- list()
    for(scope in c("local","global"))for(ic in c("prediction","support","chen_li")){
      t <- system.time(f <- bestrankGMF(d$y,family=family,dispersion=d$unit,
                  nonnegative=TRUE,ordered=TRUE,max_rank=1500,ic=ic,scope=scope))
      r <- score_case(id,d,f,unname(t[3]),paste0(ic,"_",scope))
      out[[length(out)+1L]] <- r$metrics
    }
    write.csv(do.call(rbind,out),path,row.names=FALSE)
  }
}
