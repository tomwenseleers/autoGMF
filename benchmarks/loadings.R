source("benchmarks/sparse_pca.R")
# Check whether the individual loading vectors are recovered in addition
# to their number and the union of selected variables. Recreate both fits.
run_loading_check <- function(p){
  stopifnot(p %in% c(960L,7680L))
  small <- p == 960L
  ref <- read.csv(if(small) "benchmarks/results/sparse_pca.csv" else "benchmarks/results/sparse_wide.csv")
  out <- run_sparse_pca(p=p,levels=sort(unique(ref$level[ref$level>0])),
                        seed_base=if(small)710000L else 810000L,loading_check=TRUE)
  h <- merge(out,ref,by=c("level","rep","method"))
  stopifnot(nrow(h)==nrow(out),all(h$k.x==h$k.y))
  dir.create("runs/results",recursive=TRUE,showWarnings=FALSE)
  write.csv(out,sprintf("runs/results/loadings_%s.csv",p),row.names=FALSE)
  print(aggregate(out[c("k","cosine","min_cosine","Jaccard","exact_masks")],
                  out[c("level","method")],mean))
}
if(sys.nframe()==0L) {
  sizes <- as.integer(commandArgs(trailingOnly=TRUE))
  for(p in if(length(sizes))sizes else c(960L,7680L))run_loading_check(p)
}
