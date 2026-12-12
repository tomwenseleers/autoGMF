gmf_spectral_variance <- function(values, n, p) {
  m <- max(n,p)
  beta <- min(n,p)/m
  # With x = (1-sqrt(beta))^2 + 4 sqrt(beta) sin(theta/2)^2 the
  # Marchenko-Pastur density times dx is 2 sin(theta)^2 / (pi*x) dtheta.
  x <- function(theta) (1-sqrt(beta))^2 + 4*sqrt(beta)*sin(theta/2)^2
  density <- function(theta) {
    if (beta == 1) return(2*cos(theta/2)^2/pi)
    2*sin(theta)^2/(pi*x(theta))
  }
  med <- uniroot(function(t) integrate(density,0,t)$value-.5, c(0,pi), tol=1e-11)$root
  median(values)^2 / (m*x(med))
}

gmf_gd_penalty <- function(n,p) {
  M <- max(n,p)
  beta <- min(n,p)/M
  M*(2*(1+beta)+8*beta/(1+beta+sqrt(beta^2+14*beta+1)))
}

# Partial SVD. The rank criterion has a constant cutoff and
# singular values are sorted. Stop when the first squared value below that cutoff is seen.
spectral <- function(y,cap,phi,ic,materialize,center,alpha,dx,dz,off,null_draws) {
  n <- nrow(y); p <- ncol(y); a0 <- n-ncol(dx$Q)-as.integer(center)
  b0 <- p-ncol(dz$Q)
  m <- min(a0,b0)
  sparse <- inherits(y,"sparseMatrix")
  if(sparse && center) stop("Column centring a sparse input would densify it. Supply the centred matrix.")
  z <- if(length(off)==1L && off==0)y else y-off
  A <- matrix(0,p,0)
  B <- matrix(0,n,0)
  if(ncol(dx$Q)){
    A <- t(crossprod(dx$Q,z))
    z <- z-tcrossprod(dx$Q,A)
  }
  if(ncol(dz$Q)){
    B <- z%*%dz$Q
    z <- z-tcrossprod(B,dz$Q)
  }
  if(center) {
    shift <- colMeans(z)
    z <- sweep(z,2,shift)
  } else shift <- 0
  energy <- if(sparse) sum(y@x^2) else sum(z*z)
  cap <- min(cap,m)
  if(is.null(phi)) {
    take <- function(n) unique(round(seq(1,n,length.out=min(384L,n))))
    a <- as.matrix(z[take(n),take(p),drop=FALSE])
    d <- svd(a,nu=0,nv=0)$d
    # Even sparse matrices can have more than 2^31 - 1 possible entries.
    size <- as.double(n)*p
    avg <- energy/size
    phi <- gmf_spectral_variance(d,nrow(a),ncol(a))*size/(as.double(a0)*b0)
    if(sparse && phi<.Machine$double.eps^.5*avg) phi <- avg
    phi <- if(energy==0)1 else max(phi,.Machine$double.eps^.5*avg)
  }
  price <- switch(ic,prediction=,fgd=gmf_gd_penalty(a0,b0),
        support=(sqrt(a0)+sqrt(b0)+sqrt(-2*log(alpha)))^2,
        chen_li=max(a0,b0)*log(m))
  if(null_draws>0){
    j <- min(null_draws,ceiling((1-alpha)*(1+null_draws)))
    price <- sort(white_edges(a0,b0,null_draws),partial=j)[j]
  }
  take <- min(8L,cap)
  backend <- "null"
  X <- list(u=matrix(0,n,0),v=matrix(0,p,0),d=numeric())
  if(energy>0 && take>0)repeat{
    if(take<min(n,p)-1 && (sparse || (m>=90L && take<.4*m)) && requireNamespace("RSpectra",quietly=TRUE)){
      X <- tryCatch(RSpectra::svds(z,take,opts=list(tol=1e-9)),error=function(e)NULL)
      backend <- "RSpectra"
    } else X <- NULL
    if(is.null(X)||length(X$d)<take){
      if(sparse && n*as.double(p)>1e7)stop("Install RSpectra and choose a smaller rank cap for this large sparse input.")
      X <- svd(as.matrix(z),nu=cap,nv=cap)
      take <- cap
      backend <- "SVD"
    }
    if(take==cap||X$d[take]^2<=phi*price)break
    take <- min(cap,2L*take)
  }
  d <- head(X$d,cap)
  k <- sum(d^2>phi*price)
  U <- X$u[,seq_len(k),drop=FALSE]; V <- X$v[,seq_len(k),drop=FALSE]
  if(k)U <- sweep(U,2,d[seq_len(k)],"*")
  tr <- data.frame(k=0:length(d),loss=pmax(0,energy-c(0,cumsum(d*d)))/phi)
  cal <- NULL
  if(length(d)&&ic%in%c("prediction","support")){
    tab <- component_price(a0,b0,d^2/phi,ic,alpha=alpha)
    if(null_draws>0L)tab$component <- price
    cal <- tab[seq_len(k),,drop=FALSE]
    tr$penalty <- c(0,cumsum(tab$component))
  } else tr$penalty <- price*tr$k
  tr$Q <- tr$loss+tr$penalty
  ans <- list(k=k,U=U,V=V,d=d,a=0,offset=off,A=A,B=B,calibration=cal,center=shift,solver=backend,loss=tr$loss[k+1],
        penalty=tr$penalty[k+1],gic=tr$Q[k+1],trace=tr,dispersion=phi,
        cap_reached=k==cap && cap<m,constrained=FALSE)
  ans <- .coefs(ans,dx,dz)
  ans$threshold <- sqrt(price*phi)
  if(ic=="prediction" && k>0L){
    w <- .weights_sv(d[seq_len(k)]^2/phi,a0,b0)
    ans$shrunken <- list(U=sweep(U,2,w,"*"),V=V,weights=w,step=1)
  }
  ans$null_draws <- null_draws
  if(materialize)ans$mu <- ans$eta <- predict.bestrankGMF(ans,type="link")
  ans
}
