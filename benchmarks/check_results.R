# Run from the repository root. No data downloads or fitting.
# Check the archived values quoted in the manuscript and website.
read_res <- function(name) read.csv(file.path("benchmarks/results",paste0(name,".csv")))
source("benchmarks/cutoffs.R")
a <- read_res("atlas")
b <- read_res("atlas_summary")
stopifnot(nrow(a)==192L, nrow(b)==12L, all(table(a$id,a$algorithm)==1L),
          !any(a$bound), all(a$k-a$matched==a$FP),all(a$truth-a$matched==a$FN),
          all(abs(a$F1-2*a$matched/(a$k+a$truth))<1e-10),
          all(tapply(a$truth,a$sample,function(x)length(unique(x)))==1L))
for(j in seq_len(nrow(b))){
  x <- a[a$algorithm==b$algorithm[j] & a$spacing==b$spacing[j],]
  stopifnot(nrow(x)==16L, setequal(x$sample,1:16),sum(x$truth)==8000L,
    sum(x$k)==b$k[j], sum(x$matched)==b$matched[j],
    sum(x$FP)==b$FP[j], sum(x$FN)==b$FN[j],
    sum(x$k==x$truth)==b$exact[j], mean(abs(x$k-x$truth))==b$MAE[j],
    abs(2*sum(x$matched)/sum(x$k+x$truth)-b$F1[j])<1e-10)
}
stopifnot(with(subset(b,spacing=="regular" & algorithm=="chen_li_global"),
               k==8027L && matched==7995L && MAE==1.6875),
          with(subset(b,spacing=="ri" & algorithm=="prediction_global"),
               k==8010L && matched==7147L && MAE==6.625))
o <- read_res("ordered_families")
stopifnot(nrow(o)==240L,all(o$exact),!any(o$bound),all(table(o$ic,o$family)==10L))
s <- read_res("spikes")
stopifnot(nrow(s)==1680L*6, all(s$exact==(s$selected==s$truth)))
for(met in c("prediction","support","simulated","edge","chen_li","known_rank")){
  d <- subset(s,method==met & level==2.4)
  cat(met,sum(d$exact),mean(d$loss),"\n")
}
stopifnot(sum(subset(s,method=="simulated" & level==2.4)$exact)==201L,
          sum(subset(s,method=="prediction" & level==2.4)$exact)==0L)
cs <- rbind(cutoffs(centred=FALSE),cutoffs(),cutoffs(p=7680))
stopifnot(isTRUE(all.equal(cs,read_res("cutoffs"))))
for(p in c(960,7680)){
  z <- read_res(if(p==960)"sparse_pca" else "sparse_wide")
  masks <- read_res(paste0("loadings_",p))
  stopifnot(nrow(z)==if(p==960)640L else 240L,
            all(table(z$method,z$level,z$rep)==1L),all(z$exact==(z$k==z$truth)))
  h <- merge(z,masks,by=c("method","level","rep","k"))
  stopifnot(nrow(h)==nrow(masks), all(h$cosine+1e-12>=h$min_cosine))
  d <- subset(z,method=="spca_prediction")
  hits <- as.numeric(tapply(d$exact,d$level,sum))
  stopifnot(all(hits==if(p==960)c(20,0,1,4,15,20,20,20) else c(20,5,20)))
  if(p==7680)stopifnot(sum(subset(h,level==.8 & method=="spca_prediction")$exact_masks)==50)
}
f <- read_res("families")
stopifnot(nrow(f)==360L,all(f$hit[f$truth==0]),
          all(tapply(f$hit[f$truth>0],f$ic[f$truth>0],sum)==107))
d <- read_res("ablation")
stopifnot(with(subset(d,ic=="support" & how=="adaptive"),
               sum(exact[amp==0])==24 && sum(exact[amp==.55])==19),
          sum(subset(d,ic=="support" & how=="nominal" & amp==.55)$exact)==10)
cf <- subset(read_res("confirmation"),amplitude>0)
h <- merge(subset(cf,ic=="prediction"),subset(cf,ic=="shrink"),by=c("panel","seed","amplitude"))
stopifnot(nrow(h)==72L,all(h$k.x==h$k.y),sum(h$risk.x>h$risk.y)==64L,
          all(h$risk.x[h$k.x==0]==h$risk.y[h$k.x==0]))
w <- subset(read_res("parts"),data=="swimmer")
l <- subset(read_res("lcd"),law=="bernoulli" & noise==.10)
stopifnot(all(w$k[w$noise<=.10]==16),all(w$mean_J[w$noise<=.10]==1),
          all(w$k[w$noise==.15 & w$ic=="support"]==1),
          all(tapply(l$hit,l$ic,sum)[c("chen_li","prediction","support")]==c(11,6,2)))
tm <- read_res("scaling_repeat")
stopifnot(nrow(tm)==50L,all(tm$seconds>0),
          all(tm$k[tm$regime=="SVD_sparse"]==c(15,6,5,5)))
# Single-cell and pixel comparisons, including the plotted neighbourhoods.
sp <- subset(read_res("swimmer_pixels"),flip==1)
stopifnot(nrow(sp)==4,all(sp$k==16),sum(sp$perfect==256)==2,
          with(subset(sp,seed==1),masks==16 && errors==0 && changed==2682))
blood <- read_res("pbmc")
ten <- subset(blood,populations==10 & model=="NB" & ic=="prediction")
stopifnot(nrow(blood)==27, sum(ten$k==10)==2, sum(ten$k==9)==3,
          ten$matched[ten$seed==612]==196)
genes <- read_res("pbmc_genes")
stopifnot(nrow(genes)==8,all(genes$covered[genes$set %in% c("KL64","KL256","all")]==1),
          all(genes$k[match(c("five_hundred","thousand","expressed","all","KL64","KL256"),
                            genes$set)]==c(10,9,3,1,7,8)))
g <- read_res("pbmc_grouping")
z <- read_res("pbmc_scale")
stopifnot(nrow(g)==2,all(g$umi==163414475),all(g$nnz==60001026),
          all(g$genes==32738),all(g$cells==94655),nrow(z)==6,
          all(!z$at_limit),all(z$seconds>0),
          z$k[z$cells==94655 & z$model=="NB"]==11,
          z$k[z$cells==94655 & z$model=="P"]==16,read_res("pbmc_sparse")$at_limit)
edges <- read_res("pbmc_pairs")
nb <- read_res("pbmc_neighbours")
stopifnot(nrow(nb)==40,nrow(edges)==1000,all(table(nb$panel)==5),
          all(xtabs(neighbours~panel+seed+from,edges)==400))
for(label in unique(edges$panel)) {
  for(i in unique(edges$seed)) {
    e <- subset(edges,panel==label & seed==i)
    row <- subset(nb,panel==label & seed==i)
    stopifnot(nrow(row)==1,abs(row$all - sum(e$neighbours[e$from==e$to])/4000)<1e-12)
  }
}
control <- subset(read_res("tissue_depth"),type=="control" & ic=="prediction" &
                    depth==1000 & seed!=612)
stopifnot(nrow(control)==12,all(control$k==4),sum(control$matched==400)==10)
rp <- read_res("pbmc_repeat")
stopifnot(nrow(rp)==3,all(rp$seed==612:614),all(rp$steps<rp$limit),
          all(rp$k==c(9,10,10)),all(!rp$at_limit),all(rp$cells==94655),
          all(abs(rp$neighbours_grouped-rp$neighbours_fitted)<0.01),
          all(rp$T_fitted>rp$T_raw))
sc_cor <- read_res("sparse_correlation")
stopifnot(nrow(sc_cor)==17L, all(sc_cor$seconds>0),
          all(subset(sc_cor, method=="sparse_correlation_pca")$k==5L),
          all(subset(sc_cor, n==94655L)$k==5L))
cpca <- read_res("correlation_pca")
stopifnot(nrow(cpca)==160L,
          all(subset(cpca, method=="correlation_pca")$exact),
          all(!subset(cpca, method=="covariance_pca")$exact))
omp <- read_res("openmp_scaling")
stopifnot(nrow(omp)==18L, all(omp$seconds>0))
o1 <- subset(omp, ncores==1L); o8 <- subset(omp, ncores>1L)
om <- merge(o1, o8, by=c("regime","n","p","truth"))
stopifnot(nrow(om)==9L, all(om$k.x==om$k.y), all(om$seconds.y < om$seconds.x))
at <- read_res("atlas_threads")
stopifnot(nrow(at)==8L, all(at$seconds>0),
          length(unique(subset(at, layout=="regular")$k))==1L,
          length(unique(subset(at, layout=="ri")$k))==1L)

# Recompute the published summaries from the independent validation tables.
load_result <- function(name) {
    d <- read.csv(file.path("benchmarks","results",paste0(name,".csv")),
                  stringsAsFactors=FALSE)
    stopifnot(nrow(d)>0L,!anyDuplicated(names(d)))
    d
}
close_value <- function(x,y,tol=1e-5) {
    stopifnot(length(x)==length(y),length(x)>0L,all(is.finite(x)),
              all(is.finite(y)),all(abs(x-y)<=tol))
}
v <- load_result("split_validation")
stopifnot(nrow(v)==10L, all(table(v$averages,v$strength)==1L),
          all(v$nrep==400L),all(v$free<=v$known),all(v$known<=v$fitted),
          all(v$false_known==0L),all(v$false_free==0L),
          all(v$absent_known>=0 & v$absent_known<=v$nrep),
          all(v$absent_free>=0 & v$absent_free<=v$absent_known))
signals <- v[v$strength==5,]
signals <- signals[order(signals$averages),]
stopifnot(nrow(signals)==2L,identical(signals$averages,c(1L,16L)))
close_value(as.vector(as.matrix(signals[,c("fitted","known","free")])),c(82,400,13,376,8,364),0)

folds <- load_result("cancer_lines_folds")
replicates <- load_result("cancer_lines_splits")
summary_table <- load_result("cancer_lines_summary")
stopifnot(nrow(folds)==550L,all(table(folds$rep_id,folds$fold,folds$method)==1L),
          nrow(replicates)==110L,all(replicates$N==59*3415),
          nrow(summary_table)==11L,!anyDuplicated(summary_table$method))
obs <- aggregate(cbind(sse,N)~method+rep_id,folds,sum)
chk <- merge(obs,replicates,by=c("method","rep_id"))
stopifnot(nrow(chk)==110L,all(chk$N.x==chk$N.y))
close_value(chk$sse.x,chk$sse.y)
null <- replicates[replicates$method=="Mean",]
r2 <- 1-chk$sse.x/null$sse[match(chk$rep_id,null$rep_id)]
close_value(chk$r2,r2)
for (i in seq_len(nrow(summary_table))) {
    z <- chk[chk$method==summary_table$method[i],]
    close_value(c(mean(z$r2),min(z$r2),max(z$r2),sqrt(sum(z$sse.x)/sum(z$N.x))),
                unlist(summary_table[i,c("r2","lowest","highest","rmse")]))
}
close_value(summary_table$r2[match(c("Prediction","Support","All","Attenuated"),
                                   summary_table$method)],
            c(.24211,.28606,.32083,.23349),5e-5)
z <- folds[folds$method=="Prediction",]
close_value(c(median(z$k_prediction),median(z$k_support)),c(8,18))
stopifnot(nrow(load_result("cancer_lines_scores"))==59L)
message("Matrix study, rank and validation summaries agree with the archived tables.")
