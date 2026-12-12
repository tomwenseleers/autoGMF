# Follow-up with eight times as many variables and the same three disjoint
# 12-variable loading vectors. The seeds are independent of sparse_pca.csv.
source("benchmarks/sparse_pca.R")
run_wide <- function(reps=1:20, folder="runs/wide"){
  dir.create(folder, showWarnings=FALSE,recursive=TRUE)
  for(r in reps){
    out <- file.path(folder,sprintf("wide-%02d.csv",r))
    if(file.exists(out)) next
    z <- run_sparse_pca(reps=1L, n=96L, p=7680L, levels=c(0,.5,.8),
                        seed_base=810000L+r-1L)
    z$rep <- r
    stopifnot(nrow(z)==12L)
    write.csv(z, paste0(out,".partial"), row.names=FALSE)
    stopifnot(file.rename(paste0(out,".partial"),out))
    cat(r, z$k, "\n")
    flush.console()
  }
}
collect_wide <- function(folder="runs/wide", dest="runs/results"){
  files <- file.path(folder,sprintf("wide-%02d.csv",1:20))
  z <- do.call(rbind,lapply(files,read.csv))
  stopifnot(all(table(z$method,z$level,z$rep)==1L),nrow(z)==240L)
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  write.csv(z,file.path(dest,"sparse_wide.csv"),row.names=FALSE)
  print(aggregate(z[c("k","exact","loss","f1")],z[c("method","level")],mean,na.rm=TRUE))
  invisible(z)
}
if (sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if(length(args)) run_wide(as.integer(args)) else {
    run_wide()
    collect_wide()
  }
}
