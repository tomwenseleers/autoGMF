# Run from the repository root, with the package installed.
# Rscript --vanilla benchmarks/run.R families
# Rscript --vanilla benchmarks/run.R all
target <- commandArgs(trailingOnly=TRUE)
if(!length(target))target <- "families"
tasks <- c("families","spikes","panels","blocks","confirmation","ablation",
           "parts","lcd","spectra","chromatography","svd")
if("all"%in%target)target <- tasks
stopifnot(all(target%in%tasks))
dir.create("cache",showWarnings=FALSE)
dir.create("runs",showWarnings=FALSE)
dir.create("runs/results",showWarnings=FALSE)
for(task in target){
  message("Running ",task)
  combine <- function(pat,n){
    ff <- list.files("runs",paste0("^",pat,".*\\.csv$"),full.names=TRUE)
    stopifnot(length(ff)==n)
    do.call(rbind,lapply(ff,read.csv))
  }
  source(file.path("benchmarks",paste0(if(task=="confirmation")"confirm" else task,".R")))
  d <- switch(task,
    families={run_families();combine("grid",180)},
    spikes=run_spikes(),
    panels={run_panels();combine("panel",60)},
    blocks={run_blocks();combine("block",20)},
    confirmation={confirm();combine("confirm",90)},
    ablation={ablation();combine("ablate",72)},
    parts={run_parts("cache/swimmer.tsv.gz");combine("parts_",32)},
    lcd={lcd();combine("lcd_",48)},
    spectra=run_spectra("cache"),
    chromatography={
      run_chrom()
      z <- combine("chrom_toy_",5)
      z$set <- "toy"
      z[,c("set","id","algorithm","n","p","truth","k","matched","FP","FN","precision","recall",
           "F1","med_time","med_spec","med_abs_rel","seconds","bound")]
    },
    svd=speed()
  )
  write.csv(d,file.path("runs/results",paste0(task,".csv")),row.names=FALSE)
}
writeLines(capture.output(sessionInfo()),"runs/results/session.txt")
