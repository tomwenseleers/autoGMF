.info <- function(P,eta){
  f <- P$f
  mu <- f$linkinv(c(eta))
  d <- f$mu.eta(c(eta))
  v <- f$variance(mu)
  if(any(!is.finite(c(mu,d,v)))||any(v<=0))stop("Undefined GLM variance or derivative.")
  list(score=P$w*(P$y-mu)*d/v,weight=P$w*(d*d/v))
}
.loss <- function(P,eta){
  if(!is.null(P$native) && is.matrix(eta) && length(eta) >= 16384L) {
    v <- eval_loss_omp_cpp(P$y, P$w, eta, P$cfg, if(is.null(P$ncores)) 1L else P$ncores)
    return(if(is.finite(v)) v else Inf)
  }
  if(any(!is.finite(eta)) || min(eta)<P$lo-1e-10 || max(eta)>P$hi+1e-10 ||
     !isTRUE(P$f$valideta(c(eta))))return(Inf)
  all_obs <- is.null(P$obs) || all(P$obs)
  if(!is.null(P$native) && !is.null(P$constant) && all_obs){
    return(max(0,2*(sum(exp(eta)-P$y*eta)+P$constant)/P$phi))
  }
  mu <- suppressWarnings(P$f$linkinv(c(eta)))
  if(!all(is.finite(mu)) || !isTRUE(P$f$validmu(mu)))return(Inf)
  v <- if(all_obs){
    sum(P$f$dev.resids(c(P$y),mu,c(P$w)))/P$phi
  } else {
    ov <- c(P$obs)
    sum(P$f$dev.resids(c(P$y)[ov],mu[ov],c(P$w)[ov]))/P$phi
  }
  if(is.finite(v))v else Inf
}
.pen <- function(P,U,V) {
  k <- ncol(U)
  if(!k)return(0)
  n <- nrow(U);p <- nrow(V)
  if(!P$sparse)return(k*P$tax)
  s <- if(P$sparse_u) colSums(U!=0) else rep(n-(if(P$nn)0L else ncol(P$X)),k)
  t <- if(P$sparse_v) colSums(V!=0) else rep(p-(if(P$nn)0L else ncol(P$Z)),k)
  if(P$ic=="fgd")b <- mapply(gmf_gd_penalty,s,t) else b <- pmax(s,t)*log(pmin(s,t))
  code <- (if(P$sparse_u)log(n)+lchoose(n,s) else 0) +
          (if(P$sparse_v)log(p)+lchoose(p,t) else 0)
  sum(b+2*code)
}
.state <- function(P,U,V,a,eta=NULL,parent=NULL) {
  A <- if(is.null(parent$A))matrix(0,ncol(P$y),ncol(P$X)) else parent$A
  B <- if(is.null(parent$B))matrix(0,nrow(P$y),ncol(P$Z)) else parent$B
  if(P$design){
    sh_id <- if (is.null(P$shape_id)) c(0L, 0L) else P$shape_id
    nn_u <- isTRUE(if(!is.null(P$nn_u)) P$nn_u else P$nn)
    nn_v <- isTRUE(if(!is.null(P$nn_v)) P$nn_v else P$nn)
    if(ncol(U)){
      if(!nn_u && ncol(P$X) && !P$sparse_u && sh_id[1L] == 0L){
        C <- crossprod(P$X,U)
        A <- A+V%*%t(C)
        U <- U-P$X%*%C
      }
      if(!nn_v && ncol(P$Z) && !P$sparse_v && sh_id[2L] == 0L){
        C <- crossprod(P$Z,V)
        B <- B+U%*%t(C)
        V <- V-P$Z%*%C
      }
    }
    if(ncol(P$X) && ncol(P$Z)){
      C <- crossprod(P$X,B)
      A <- A+P$Z%*%t(C)
      B <- B-P$X%*%C
    }
  }
  keep <- colSums(abs(U))>0 & colSums(abs(V))>0
  U <- U[,keep,drop=FALSE];V <- V[,keep,drop=FALSE]
  ub_pair <- if(is.null(P$upper_bound)) c(Inf,Inf) else P$upper_bound
  gl_pair <- if(is.null(P$graph_lambda)) c(0,0) else P$graph_lambda
  an_pair <- if(is.null(P$angular)) c(0,0) else P$angular
  if(any(keep) && !any(is.finite(ub_pair)) && !any(gl_pair>0) && !any(an_pair>0)) {
    sc <- sqrt(colSums(V^2))
    V <- sweep(V,2,sc,"/"); U <- sweep(U,2,sc,"*")
  }
  if(is.null(eta)){
    eta <- P$offset+a+tcrossprod(U,V)
    if(ncol(P$X))eta <- eta+tcrossprod(P$X,A)
    if(ncol(P$Z))eta <- eta+tcrossprod(B,P$Z)
  }
  loss <- .loss(P,eta)
  reg_loss <- if(is.finite(loss)) .reg_penalty_value(P, U, V) else 0.0
  cal <- NULL
  if(P$ic%in%c("prediction","support")&&ncol(U)>0L&&is.finite(loss)){
    cal <- .adaptive(P,U,V,eta)
    penalty <- sum(cal$component)
  }else penalty <- .pen(P,U,V)
  list(k=ncol(U),U=U,V=V,a=a,eta=eta,A=A,B=B,calibration=cal,loss=loss,
       reg_penalty=reg_loss,penalty=penalty,gic=loss+reg_loss+penalty)
}
.intercept <- function(P,z) {
  z <- .nuisance(P,z)
  if(!P$intercept)return(z)
  D <- .info(P,z$eta)
  step <- sum(D$score)/max(1e-18,sum(D$weight))
  step <- min(P$hi-max(z$eta),max(P$lo-min(z$eta),step))
  for(i in 0:20) {
    if(!is.finite(step)||abs(step)<1.e-12)break
    trial <- .state(P,z$U,z$V,z$a+step,z$eta+step,z)
    if(trial$gic<=z$gic)return(trial)
    step <- .5*step
  }
  z
}
.null <- function(P) {
  a <- 0
  if(P$intercept) {
    ybar <- sum(P$w*P$y)/sum(P$w)
    if(P$id==2)ybar <- min(1-1e-7,max(1e-7,ybar))
    if(P$id %in% c(1,3,4,5,6))ybar <- max(1e-7,ybar)
    if(P$f$link=="inverse" && ybar==0)ybar <- 1e-3
    if(P$f$link=="log" && ybar<=0)ybar <- 1e-6
    a <- P$f$linkfun(ybar)-mean(P$offset)
    a <- min(P$hi-max(P$offset),max(P$lo-min(P$offset),a))
  }
  z <- .state(P,matrix(0,nrow(P$y),0),matrix(0,ncol(P$y),0),a)
  if(!is.finite(z$gic) && P$design) {
    # Give a constant direction in either design a legal starting mean.
    avg <- sum(P$w*P$y)/sum(P$w)
    if(P$id==2)avg <- min(1-1.e-6,max(1.e-6,avg))
    base <- matrix(P$f$linkfun(max(avg,1e-6)),nrow(P$y),ncol(P$y))-P$offset
    start <- list(A=t(crossprod(P$X,base)),B=.remove(P$X,base)%*%P$Z)
    z <- .state(P,z$U,z$V,0,parent=start)
  }
  if(!is.finite(z$gic))stop("No valid null predictor. Supply an admissible offset or intercept.")
  if(P$intercept || P$design)for(i in 1:15){
    alt <- .intercept(P,z)
    if(z$gic-alt$gic<1.e-9)break
    z <- alt
  }
  z
}
# Portable reference path for ordinary family objects, including custom links.
.half <- function(P,E,x,b,price) {
  if(!any(x!=0))return(0*b)
  D <- .info(P,E)
  step <- colSums(x*D$score)/pmax(colSums(x^2*D$weight),1e-18)
  target <- b+step
  if(P$nn)target <- pmax(0,target)
  y <- P$y; w <- P$w
  use <- x!=0
  for(j in seq_along(b)){
    u <- P
    u$y <- y[,j,drop=FALSE];u$w <- w[,j,drop=FALSE]
    if(!is.null(P$obs)) u$obs <- P$obs[,j,drop=FALSE]
    base <- E[,j,drop=FALSE]-x*b[j]
    # Intersect the coordinate interval with every predictor constraint.
    # Otherwise a feasible boundary optimum can be skipped by step halving.
    left <- (P$lo-base[use,1])/x[use]
    right <- (P$hi-base[use,1])/x[use]
    lo <- max(if(P$nn)0 else -Inf,pmin(left,right))
    hi <- min(pmax(left,right))
    if(lo>hi)next
    target[j] <- min(hi,max(lo,target[j]))
    loss <- .loss(u,E[,j,drop=FALSE])
    for(i in 0:24) {
      alt <- .loss(u,base+x*target[j])
      if(alt<=loss){loss <- alt;b[j] <- target[j];break}
      target[j] <- (target[j]+b[j])/2
    }
    if(price>0 && .loss(u,base)<=loss+price)b[j] <- 0
  }
  b
}
.sweep <- function(P,eta,U,V,prices,cycles=1L,block=0L){
  if(!ncol(U))return(list(U=U,V=V,eta=eta))
  sh_id <- if (is.null(P$shape_id)) c(0L, 0L) else as.integer(P$shape_id)
  nn_mode <- if (is.null(P$nn_mode)) c(isTRUE(P$nn), isTRUE(P$nn)) else as.logical(P$nn_mode)
  ub_mode <- if (is.null(P$upper_bound)) c(Inf, Inf) else as.numeric(P$upper_bound)
  ang_mode <- if (is.null(P$angular)) c(0.0, 0.0) else as.numeric(P$angular)
  gl_mode <- if (is.null(P$graph_lambda)) c(0.0, 0.0) else as.numeric(P$graph_lambda)
  lu_p <- if (!is.null(P$L_u)) P$L_u@p else NULL
  lu_i <- if (!is.null(P$L_u)) P$L_u@i else NULL
  lu_x <- if (!is.null(P$L_u)) P$L_u@x else NULL
  lv_p <- if (!is.null(P$L_v)) P$L_v@p else NULL
  lv_i <- if (!is.null(P$L_v)) P$L_v@i else NULL
  lv_x <- if (!is.null(P$L_v)) P$L_v@x else NULL
  if (isTRUE(P$use_gpu) && all(sh_id == 0L) && !is.null(P$native)) {
    gpu_res <- tryCatch(
      coordinate_sweep_gpu(
        P$y, P$w, eta, U, V, P$cfg, prices, nn_mode, ub_mode, ang_mode,
        cycles, block,
        if (is.null(lu_p)) integer(0) else lu_p,
        if (is.null(lu_i)) integer(0) else lu_i,
        if (is.null(lu_x)) numeric(0) else lu_x,
        if (is.null(lv_p)) integer(0) else lv_p,
        if (is.null(lv_i)) integer(0) else lv_i,
        if (is.null(lv_x)) numeric(0) else lv_x,
        gl_mode
      ),
      error = function(e) NULL
    )
    if (!is.null(gpu_res)) return(gpu_res)
  }
  if(!is.null(P$native)) {
    return(P$native(
      P$y, P$w, eta, U, V, P$cfg, prices, all(nn_mode), cycles, block,
      if(is.null(P$ncores)) 1L else P$ncores, sh_id,
      nn_mode_in = nn_mode, ub_in = ub_mode, ang_in = ang_mode,
      lu_p_in = lu_p, lu_i_in = lu_i, lu_x_in = lu_x,
      lv_p_in = lv_p, lv_i_in = lv_i, lv_x_in = lv_x,
      graph_lam_in = gl_mode
    ))
  }
  T <- P; T$y <- t(P$y);T$w <- t(P$w)
  if(!is.null(P$obs)) T$obs <- t(P$obs)
  for(side in switch(block+1L,2:1,2L,1L)) for(it in seq_len(cycles))for(q in seq_len(ncol(U))){
     if(side==2){
       b <- .half(P,eta,U[,q],V[,q],prices[2])
       eta <- eta+tcrossprod(U[,q],b-V[,q]);V[,q] <- b
     }else{
       b <- .half(T,t(eta),V[,q],U[,q],prices[1])
       eta <- eta+tcrossprod(b-U[,q],V[,q]);U[,q] <- b
     }
  }
  list(U=U,V=V,eta=eta)
}
# A constant score (loading) shift is absorbed exactly by a column
# (row) intercept. The median is only a proposal for a sparser origin.
# Re-screen at that origin and compare the complete criterion.
.shift_sparse <- function(P,z) {
  if(!P$design || P$nn || !P$sparse || !z$k)return(z)
  for(scores in c(TRUE,FALSE)){
    if(!(if(scores)P$sparse_u else P$sparse_v))next
    Q <- if(scores)P$X else P$Z
    if(!ncol(Q))next
    a <- colSums(Q)
    if(max(abs(Q%*%a-1))>1e-10)next
    coef <- if(scores)z$U else z$V
    delta <- apply(coef,2,median)
    if(!any(delta!=0))next
    alt <- z
    if(scores){
      alt$U <- sweep(z$U,2,delta)
      alt$A <- z$A+tcrossprod(drop(z$V%*%delta),a)
    }else{
      alt$V <- sweep(z$V,2,delta)
      alt$B <- z$B+tcrossprod(drop(z$U%*%delta),a)
    }
    step <- .sweep(P,z$eta,alt$U,alt$V,P$price,1L,if(scores)2L else 1L)
    cand <- .state(P,step$U,step$V,z$a,step$eta,alt)
    if(is.finite(cand$gic) && cand$gic<z$gic)z <- cand
    if(!z$k)break
  }
  z
}
# Revisit all terms using exact deviance to guard each sweep.
.refit <- function(P,z,sweeps) {
  z <- .shift_sparse(P,z)
  if(!z$k)return(z)
  for(i in seq_len(sweeps)){
    step <- .sweep(P,z$eta,z$U,z$V,P$price,P$cycles)
    alt <- .state(P,step$U,step$V,z$a,step$eta,z)
    if(!is.finite(alt$gic))break
    alt <- .intercept(P,alt)
    gain <- z$gic-alt$gic
    if(gain<0)break
    z <- alt
    if(!z$k||gain<=P$tol*(1+abs(z$gic)))break
  }
  z
}
.starts <- function(P,z) {
  sh_id <- if (is.null(P$shape_id)) c(0L, 0L) else P$shape_id
  nn_u <- isTRUE(if(!is.null(P$nn_u)) P$nn_u else P$nn)
  nn_v <- isTRUE(if(!is.null(P$nn_v)) P$nn_v else P$nn)
  if (isTRUE(P$use_gpu) && !P$design && !P$sparse_v && !is.null(P$native)) {
    u_gpu <- tryCatch(gmf_gpu_top_u_cpp(P$y, P$w, z$eta, P$cfg, 14L), error = function(e) NULL)
    if (!is.null(u_gpu) && sum(u_gpu * u_gpu) > 1e-20) {
      if (!nn_u && !(sh_id[1L] == 2L && P$f$link != "log")) {
        ans <- list(u_gpu)
        if (nn_v || sh_id[1L] == 1L) ans <- c(ans, list(-u_gpu))
        return(ans)
      }
      return(Filter(function(x) sum(x * x) > 1e-20, list(pmax(u_gpu, 0), pmax(-u_gpu, 0))))
    }
  }
  D <- .info(P,z$eta)
  S <- D$score
  if(!any(S!=0))return(list())
  if(P$design && !P$nn){
    if(!P$sparse_u && ncol(P$X))S <- .remove(P$X,S)
    if(!P$sparse_v && ncol(P$Z))S <- t(.remove(P$Z,t(S)))
  }
  # Row and column scaling is used only to initialise a direction.
  r <- sqrt(pmax(rowMeans(D$weight),1e-14))
  c <- sqrt(pmax(colMeans(D$weight),1e-14))
  B <- (S/r)/rep(c,each=nrow(S))
  top_u <- function(M){
    u0 <- NULL
    if(min(dim(M))>10L && requireNamespace("RSpectra",quietly=TRUE))
      u0 <- tryCatch(RSpectra::svds(M,1L,nu=1L,nv=0L,opts=list(tol=1e-7))$u[,1],error=function(e)NULL)
    if(is.null(u0)) u0 <- svd(M,nu=1L,nv=0L)$u[,1]
    u0/r
  }
  u <- top_u(B)
  sh_id <- if (is.null(P$shape_id)) c(0L, 0L) else P$shape_id
  nn_u <- isTRUE(if(!is.null(P$nn_u)) P$nn_u else P$nn)
  nn_v <- isTRUE(if(!is.null(P$nn_v)) P$nn_v else P$nn)
  if(!nn_u && !(sh_id[1L] == 2L && P$f$link != "log")){
    ans <- list(u)
    if (nn_v || sh_id[1L] == 1L) ans <- c(ans, list(-u))
    if (sh_id[1L] == 1L) ans <- c(ans, list(pmax(u, 0), pmax(-u, 0)))
    if(P$sparse_v && ncol(B)>12L){
      # Diagonal-screened starting directions for high-dimensional Sparse PCA.
      ec <- colSums(B*B)
      for(mkeep in unique(pmin(ncol(B),c(max(8L,as.integer(floor(sqrt(ncol(B))))),
                                         max(12L,as.integer(floor(2*sqrt(ncol(B))))))))) {
        if(mkeep < ncol(B)){
          idx <- order(ec,decreasing=TRUE)[seq_len(mkeep)]
          ans[[length(ans)+1L]] <- top_u(B[,idx,drop=FALSE])
        }
      }
    }
    return(Filter(function(x)sum(x*x)>1e-20,ans))
  }
  ans <- list(pmax(u,0),pmax(-u,0))
  A <- pmax(S,0)
  len <- sqrt(colSums(A^2))
  unit <- sweep(A,2,pmax(len,1.e-14),"/")
  priority <- len
  for(i in seq_len(min(P$anchors,ncol(A)))){
    j <- which.max(priority)
    if(priority[j]<=1e-10)break
    ans[[length(ans)+1L]] <- unit[,j]
    sim <- drop(crossprod(unit[,j],unit))
    priority <- pmin(priority,len*pmax(0,1-sim^2))
  }
  Filter(function(x)sum(x*x)>1e-20,ans)
}
.birth <- function(P,z) {
  best <- NULL
  for(seed in .starts(P,z)){
    U <- matrix(seed,ncol=1L)
    V <- matrix(0,ncol(P$y),1L)
    eta <- z$eta
    for(i in 1:5){
      a <- .sweep(P,eta,U,V,if(i==1L)c(0,0) else P$price)
      U <- a$U;V <- a$V;eta <- a$eta
      if(!any(U!=0)||!any(V!=0))break
    }
    if(!any(U!=0)||!any(V!=0))next
    cand <- .state(P,cbind(z$U,U),cbind(z$V,V),z$a,eta,z)
    if(is.finite(cand$gic)&&(is.null(best)||cand$gic<best$gic))best <- cand
  }
  if(is.null(best))return(NULL)
  .refit(P,best,P$sweeps)
}
# Correlation-based initial dictionary for sparse nonnegative binary data.
.dictionary <- function(P,z,cap){
  S <- .info(P,z$eta)$score
  S <- sweep(S,2,colMeans(S))
  sizes <- sqrt(colSums(S*S))
  ind <- which(sizes>sqrt(.Machine$double.eps)*max(1,sizes))
  total <- length(ind)
  if(!total || !cap)return(z)
  pool <- min(total,max(64L,6L*cap))
  idx <- sort(ind[head(order(sizes[ind],decreasing=TRUE),pool)])
  if(pool==1L) groups <- list(idx) else {
    X <- sweep(S[,idx,drop=FALSE],2,sizes[idx],"/")
    C <- crossprod(X)
    tree <- hclust(as.dist(pmax(1-C,0)),method="complete")
    th <- min(1-1.e-8,sqrt(2*log(2*total^2)/nrow(S)))
    groups <- split(idx,cutree(tree,h=1-th))
  }
  energy <- vapply(groups,function(g)sum(sizes[g]^2),0.)
  groups <- head(groups[order(energy,decreasing=TRUE)],cap)
  U <- matrix(0,nrow(S),length(groups))
  V <- matrix(0,ncol(S),length(groups))
  T <- P;T$y <- t(P$y);T$w <- t(P$w)
  if(!is.null(P$obs)) T$obs <- t(P$obs)
  base <- t(z$eta)
  for(q in seq_along(groups)){
    V[groups[[q]],q] <- 1
    for(i in 1:8) {
      prev <- U[,q]
      E <- base+tcrossprod(V[,q],prev)
      U[,q] <- .sweep(T,E,V[,q,drop=FALSE],matrix(prev,ncol=1L),
              c(0,if(i==1)0 else P$price[1]))$V[,1]
      if(max(abs(U[,q]-prev))<1e-6)break
    }
  }
  .state(P,U,V,z$a,parent=z)
}
# With the reference information fixed, deleting a term changes its own
# penalty and only the likelihood on its support rectangle. Rebuild the full
# state once for the winning deletion to guard against cancellation.
.deletion_costs <- function(P,z){
  vapply(seq_len(z$k),function(q){
    u <- z$U[,q]; v <- z$V[,q]
    i <- which(u!=0); j <- which(v!=0)
    p <- P
    p$y <- P$y[i,j,drop=FALSE];p$w <- P$w[i,j,drop=FALSE]
    if(!is.null(P$obs)) p$obs <- P$obs[i,j,drop=FALSE]
    p$constant <- NULL
    E <- z$eta[i,j,drop=FALSE]
    price <- if(!is.null(z$calibration))z$calibration$component[q] else
      .pen(P,matrix(u,ncol=1L),matrix(v,ncol=1L))
    .loss(p,E-tcrossprod(u[i],v[j]))-.loss(p,E)-price
  },0.)
}
.prune <- function(P,z){
  while(z$k>0) {
    cost <- .deletion_costs(P,z)
    if(!any(is.finite(cost)))break
    q <- which.min(replace(cost,!is.finite(cost),Inf))
    b <- .state(P,z$U[,-q,drop=FALSE],z$V[,-q,drop=FALSE],z$a,
                z$eta-tcrossprod(z$U[,q],z$V[,q]),z)
    if(!is.finite(b$gic))break
    b <- .refit(P,b,P$sweeps)
    if(b$gic>=z$gic-1e-8)break
    z <- b
  }
  z
}
.search <- function(P,cap,init=NULL,pilot=FALSE){
  null <- .null(P)
  if(P$ic%in%c("prediction","support")){
    P$information <- .info(P,null$eta)$weight/P$phi
    P$uniform <- (is.null(P$obs) || all(P$obs)) && all(P$information==P$information[1])
    P$inflation <- 1
    if(!is.null(P$blocks)){
      P$randomized <- .block_edges(P,null)
      m <- nrow(P$y)-ncol(P$X);p <- ncol(P$y)-ncol(P$Z)
      P$inflation <- max(1,median(P$randomized)/(sqrt(m)+sqrt(p))^2)
    }
  }
  z <- null
  path <- list()
  record <- function(z,action,accept=TRUE){
    path[[length(path)+1L]] <<- data.frame(action=action,k=z$k,loss=z$loss,
         penalty=z$penalty,Q=z$gic,accept=accept)
  }
  record(null,"null")
  if(!is.null(init)){
    U <- as.matrix(init$U);V <- as.matrix(init$V)
    nn_u <- isTRUE(if(!is.null(P$nn_u)) P$nn_u else P$nn)
    nn_v <- isTRUE(if(!is.null(P$nn_v)) P$nn_v else P$nn)
    stopifnot(nrow(U)==nrow(P$y),nrow(V)==ncol(P$y),ncol(U)==ncol(V),
         ncol(U)<=cap,all(is.finite(U)),all(is.finite(V)),
         (!nn_u||!ncol(U)||min(U)>=0),(!nn_v||!ncol(V)||min(V)>=0))
    z <- .state(P,U,V,if(is.null(init$a))null$a else init$a,parent=null)
    if(!is.finite(z$gic))stop("Supplied factors are outside the link domain.")
  } else if(P$dictionary && !pilot)z <- .dictionary(P,z,cap)
  if(z$k){
    z <- .refit(P,z,P$sweeps)
    z <- .prune(P,z)
    accept <- z$gic<null$gic
    record(z,"initial refit",accept)
    if(!accept)z <- null
  }
  for(j in seq_len(cap+1L)){
    if(z$k>=cap)break
    b <- .birth(P,z)
    if(is.null(b))break
    accept <- b$gic<z$gic-1.e-8
    record(b,"add and refit",accept)
    if(!accept)break
    z <- b
    if(P$sparse && !pilot) {
      z <- .prune(P,z)
      record(z,"prune")
    }
  }
  z$trace <- do.call(rbind,path)
  if(P$ic=="prediction" && !P$nn && !P$sparse && !isTRUE(P$any_shape) && z$k>0)
    z$shrunken <- .shrunken(P,z)
  z$inflation <- P$inflation
  z$randomized <- P$randomized
  z$cap_reached <- z$k==cap
  z
}
