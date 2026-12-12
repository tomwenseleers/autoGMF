# KL clustering of gene profiles on an unlabelled sample of cells.
# x is genes x cells, sparse. All cells and genes contribute to the output.
source("benchmarks/pbmc.R")

kl_metagenes <- function(x, groups = 64L, pilot = 4096L, bins = 64L,
                         seed = 612L, iterations = 30L) {
  stopifnot(inherits(x,"sparseMatrix"), all(x@x>=0), all(is.finite(x@x)))
  set.seed(seed)
  ids <- sample.int(ncol(x), min(pilot,ncol(x)))
  a <- x[,ids,drop=FALSE]
  lib <- Matrix::colSums(a)
  stopifnot(all(lib > 0))
  # Hellinger coordinates for a coarse grouping of cells. No labels.
  v <- a %*% Matrix::Diagonal(x=1/lib)
  v@x <- sqrt(v@x)
  d <- min(12L, min(dim(v))-1L)
  sv <- RSpectra::svds(v,d, nu=0L,nv=d)
  pc <- sweep(sv$v,2,sv$d,"*")
  bin <- kmeans(pc,bins,iter.max=30,algorithm="Lloyd")$cluster
  C <- as.matrix(a %*% Matrix::sparseMatrix(i=seq_along(bin),j=bin,x=1))
  mass <- rowSums(C)
  present <- which(mass>0)
  C <- C[present,,drop=FALSE]
  b <- colSums(C)/sum(C)
  # Reserve a separate column for genes absent in the pilot.
  g <- groups - as.integer(length(present)<nrow(x))
  top <- head(order(-mass[present]),min(nrow(C),max(10*g,1000L)))
  stopifnot(length(top)>g, min(b)>0)
  init <- kmeans(sqrt(C[top,,drop=FALSE]/mass[present][top]),g,
                 iter.max=30,algorithm="Lloyd")$cluster
  aggregate_groups <- function(z,ix) {
    ans <- matrix(0,g,ncol(C))
    sm <- rowsum(z,ix)
    ans[as.integer(rownames(sm)),] <- sm
    # One prior count per pilot bin, distributed according to exposure.
    ans <- ans + matrix(bins*b,g,bins,byrow=TRUE)
    ans/rowSums(ans)
  }
  q <- aggregate_groups(C[top,,drop=FALSE],init)
  old <- NULL
  trace <- numeric()
  for(i in seq_len(iterations)){
    idx <- max.col(tcrossprod(C,log(q)), ties.method = "first")
    if(identical(old,idx))break
    old <- idx
    q <- aggregate_groups(C,idx)
    trace[i] <- -sum(C*log(q[idx,,drop=FALSE])) - bins*sum(log(q)%*%b)
  }
  stopifnot(all(diff(trace) < 1e-6*max(trace)))
  membership <- rep(g+1L,nrow(x))
  membership[present] <- idx
  membership <- match(membership,sort(unique(membership)))
  S <- Matrix::sparseMatrix(i=seq_along(membership),j=membership,x=1)
  y <- as.matrix(crossprod(x,S))
  stopifnot(all(rowSums(y)==Matrix::colSums(x)))
  list(y=unname(y), membership=membership, pilot=ids, objective=trace,
       detected=length(present), total=nrow(x), dropped=0L)
}

# Fit nonnegative models to sums in disjoint groups of genes.
metagene_fit <- function(z, labels, n = nrow(z$y), model = "NB") {
  set.seed(731)
  ix <- if (n == nrow(z$y)) seq_len(n) else sample.int(nrow(z$y),n)
  y <- z$y[ix,,drop=FALSE]
  fam <- switch(model, NB=gmf_nb(link="identity"), P=poisson("identity"))
  set.seed(8)
  elapsed <- system.time({
    f <- bestrankGMF(y, family=fam, nonnegative=TRUE, intercept=FALSE,
                     offset=1e-10, ic="prediction", max_rank=20L,
                     sweeps=2L, cycles=1L, anchors=0L, materialize=FALSE)
  })[["elapsed"]]
  scores <- sweep(f$U/rowSums(y), 2, colSums(f$V), "*")
  score <- function(ii) pbmc_score(list(summary=data.frame(k=f$k),
              scores=scores[ii,,drop=FALSE]), labels[ix[ii]])
  a <- score(seq_along(ix))
  test <- which(!ix %in% z$pilot)
  b <- score(test)
  result <- data.frame(model, cells=n, groups=ncol(y), k=f$k,
                       at_limit=f$k==20, theta=if(is.null(f$theta)) Inf else f$theta,
                       matched=a$matched, ARI=a$ari, nonpilot=length(test),
                       nonpilot_matched=b$matched, nonpilot_ARI=b$ari,
                       bytes=as.numeric(object.size(y)), seconds=elapsed)
  list(result=result, score=a, nonpilot=b, ix=ix, scores=scores,
       U=f$U, V=f$V, trace=f$trace)
}

# Refit exactly the same 400 cells using different sets of genes, or
# aggregate them with a fixed mapping learned from the full pilot.
pbmc_panel <- function(b, panel, membership = NULL) {
  x <- b$y
  if (!is.null(membership)) {
    stopifnot(length(membership)==ncol(x))
    S <- Matrix::sparseMatrix(i=seq_along(membership),j=membership,x=1)
    x <- unname(as.matrix(x %*% S))
    stopifnot(all(rowSums(x)==rowSums(b$y)))
  }
  keep <- switch(panel,
                 five_hundred = head(order(-colSums(x)),500),
                 thousand = head(order(-colSums(x)),1000),
                 expressed = which(colSums(x)>0),
                 seq_len(ncol(x)))
  z <- depth_fit(x,"NB",cap=20L,keep=keep)
  quality <- pbmc_score(z,b$labels)
  out <- data.frame(set=panel, genes=length(keep),
                    covered=sum(x[,keep])/sum(b$y), k=z$fit$k,
                    at_limit=z$fit$k==20,theta=z$fit$theta,
                    matched=quality$matched,ARI=quality$ari)
  list(result=out, score=quality, scores=z$scores, U=z$fit$U,
       V=z$fit$V, trace=z$fit$trace)
}

# Shuffle memberships over genes seen in the pilot. Preserve group sizes
# and keep the pool of genes with zero pilot counts intact.
shuffled_groups <- function(z) {
  set.seed(905)
  map <- z$membership
  active <- if(z$detected < z$total) which(map < max(map)) else seq_along(map)
  map[active] <- sample(map[active])
  map
}

# Engineering comparison on the original sparse matrix. Hellinger
# coordinates preserve zeros. The Gaussian cutoff is descriptive here.
sparse_pbmc <- function(x, cap=20L) {
  t1 <- system.time({
    v <- t(x %*% Matrix::Diagonal(x=1/Matrix::colSums(x)))
    v@x <- sqrt(v@x)
  })[["elapsed"]]
  set.seed(8)
  t2 <- system.time(f <- bestrankGMF(v,ic="prediction",max_rank=cap,
                                     materialize=FALSE))[["elapsed"]]
  stopifnot(is.null(f$mu), all(is.finite(f$shrunken$weights)),
            is.finite(f$dispersion), is.finite(f$threshold))
  list(result=data.frame(cells=nrow(v),genes=ncol(v),nnz=length(v@x),
                         backend=f$solver,k=f$k,cap=cap,at_limit=f$cap_reached,
                         dispersion=f$dispersion,threshold=f$threshold,
                         transform_seconds=t1,fit_seconds=t2),fit=f)
}

# Compare neighbourhoods in the count representations and fitted contributions.
# The same balanced draws are used for each panel. Exclude pilot cells.
neighbour_test <- function(blocks, z64, z256=NULL, seeds=c(612,101:104), neighbours=10L,
                           scores=list()) {
  maps <- Filter(Negate(is.null),list(z64,z256))
  if (!is.null(z256)) stopifnot(identical(z64$pilot,z256$pilot))
  total <- sum(vapply(blocks,ncol,1L))
  pop <- factor(rep(names(blocks),vapply(blocks,ncol,1L)),levels=names(blocks))
  nonpilot <- setdiff(seq_len(total),z64$pilot)
  eligible <- split(nonpilot,pop[nonpilot])
  # Maintain integer column indices in the original block order.
  offsets <- c(0,cumsum(vapply(blocks,ncol,1L))[-length(blocks)])
  profiles <- list()
  one <- function(seed) {
    set.seed(seed)
    ids <- unlist(lapply(eligible,sample,40),use.names=FALSE)
    X <- do.call(cbind, unname(lapply(seq_along(blocks),function(j){
      keep <- ids[pop[ids]==names(blocks)[j]] - offsets[j]
      blocks[[j]][,keep,drop=FALSE]
    })))
    perm <- sample.int(length(ids))
    ids <- ids[perm]
    X <- X[,perm]
    labs <- pop[ids]
    is_t <- as.integer(labs) %in% c(4,6:10)
    test <- function(name,y) {
      stopifnot(all(Matrix::colSums(y)>0))
      y <- y %*% Matrix::Diagonal(x=1/Matrix::colSums(y))
      y@x <- sqrt(y@x)
      # Largest inner products minimise Hellinger distance.
      a <- as.matrix(crossprod(y))
      diag(a) <- -Inf
      same <- function(ii) mean(vapply(ii,function(i){
        nb <- head(order(a[ii,i],decreasing=TRUE),neighbours)
        mean(labs[ii[nb]]==labs[i])
      },0.0))
      if (name %in% c("all","KL64_NB")) {
        idx <- vapply(seq_along(ids),function(i)
          head(order(a[,i],decreasing=TRUE),neighbours),integer(neighbours))
        paired <- table(from=rep(labs,each=neighbours),to=labs[c(idx)])
        profiles[[paste(seed,name)]] <<- data.frame(seed,panel=name,
          as.data.frame(paired,responseName="neighbours"))
      }
      data.frame(seed, panel=name, all=same(seq_along(ids)), T_only=same(which(is_t)))
    }
    top <- head(order(-Matrix::rowSums(X)),500L)
    r <- rbind(test("all",X),test("five_hundred",X[top,]))
    for(z in maps) for(m in c("KL","shuffle")){
      map <- if(m=="KL") z$membership else shuffled_groups(z)
      S <- Matrix::sparseMatrix(i=seq_along(map),j=map,x=1)
      r <- rbind(r,test(paste0(m,max(map)),crossprod(S,X)))
    }
    for (model in names(scores)) {
      panel <- Matrix::Matrix(t(scores[[model]][ids,,drop=FALSE]), sparse=TRUE)
      r <- rbind(r,test(paste0("KL64_",model),panel))
    }
    r
  }
  out <- do.call(rbind,lapply(seeds,one))
  attr(out,"profiles") <- do.call(rbind,profiles)
  out
}

# Sizes are storage of the matrices alone, in bytes. Time excludes
# downloading / reading the files, binding libraries and computing scores.
mapping_stats <- function(z, nnz, memory, elapsed) {
  data.frame(cells=nrow(z$y), genes=z$total, pilot=length(z$pilot),
             pilot_genes=z$detected, groups=ncol(z$y), nnz=nnz,
             umi=sum(z$y), iterations=length(z$objective),
             raw_bytes=as.numeric(memory), grouped_bytes=as.numeric(object.size(z$y)),
             group_seconds=as.numeric(elapsed))
}

# Each table can also be generated separately using the functions above.
pbmc_scale <- function(blocks = read_pbmc(), full_panels=TRUE) {
  save_table <- function(x,tag)
    write.csv(x,file.path("benchmarks/results",paste0("pbmc_",tag,".csv")),
              row.names=FALSE)
  labs <- factor(rep(names(blocks),vapply(blocks,ncol,1L)),levels=names(blocks))
  X <- do.call(cbind,unname(blocks))
  fit_svd <- sparse_pbmc(X)
  save_table(fit_svd$result,"sparse")
  maps <- list()
  for(j in c(64L,256L)) {
    tm <- system.time(z <- kl_metagenes(X,groups=j))
    meta <- mapping_stats(z,length(X@x),object.size(X),tm[["elapsed"]])
    maps[[as.character(j)]] <- list(z=z,stats=meta)
  }
  save_table(do.call(rbind,lapply(maps,function(o)o$stats)),"grouping")
  rm(X)
  z <- maps[["64"]]$z
  fits <- list()
  scores <- list()
  for(m in c("NB","P")) for(n in c(1000L,10000L,nrow(z$y))) {
    f <- metagene_fit(z,labs,n,m)
    fits[[paste(m,n)]] <- f$result
    if(n==nrow(z$y)) scores[[m]] <- f$scores
  }
  save_table(do.call(rbind,fits),"scale")
  nn <- neighbour_test(blocks,z,maps[["256"]]$z,scores=scores)
  save_table(nn,"neighbours")
  save_table(attr(nn,"profiles"),"pairs")
  if(full_panels) {
    b <- pbmc_sample(blocks)
    stopifnot(identical(colnames(b$y),rownames(blocks[[1]])))
    panels <- list()
    for(tag in c("five_hundred","thousand","expressed","all"))
      panels[[tag]] <- pbmc_panel(b,tag)$result
    for(j in names(maps)) for(type in c("KL","shuffle")) {
      w <- maps[[j]]$z
      map <- if(type=="KL") w$membership else shuffled_groups(w)
      tag <- paste0(type,j)
      panels[[tag]] <- pbmc_panel(b, tag, map)$result
    }
    save_table(do.call(rbind,panels),"genes")
  }
  invisible(list(maps=maps,scores=scores,scale=fits,neighbours=nn))
}

# Sensitivity to the pilot and to stopping the KL updates after 30 iterations.
# This is separate from the primary comparison in pbmc_scale().
pbmc_repeat <- function(blocks = read_pbmc(), seeds = 612:614) {
  labs <- factor(rep(names(blocks),vapply(blocks,ncol,1L)),levels=names(blocks))
  X <- do.call(cbind,unname(blocks))
  do.call(rbind,lapply(seeds,function(seed) {
    z <- kl_metagenes(X, iterations=200L, seed=seed)
    fit <- metagene_fit(z, labs)
    repeat_summary(blocks,seed,z,fit)
  }))
}

repeat_summary <- function(blocks,seed,z,fit) {
  nn <- neighbour_test(blocks,z,scores=list(NB=fit$scores))
  agreement <- function(panel) mean(nn$all[nn$panel==panel])
  t_agreement <- function(panel) mean(nn$T_only[nn$panel==panel])
  cbind(seed,limit=200L,steps=length(z$objective),fit$result,
        neighbours_raw=agreement("all"), neighbours_grouped=agreement("KL64"),
        neighbours_fitted=agreement("KL64_NB"),
        T_raw=t_agreement("all"), T_grouped=t_agreement("KL64"),
        T_fitted=t_agreement("KL64_NB"))
}
