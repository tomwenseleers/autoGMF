test_that("positive Gaussian screening uses the gain from zero on the right scale",{
  x <- matrix(c(.4,2,0,1.1))
  w <- matrix(rep(c(3,2,1,1),4),4)
  h <- sum(w[,1]*x^2)
  phi <- 2.5
  target <- c(-1,.98,1.02,3)
  b <- matrix(c(.25,2,.07,1))
  z <- outer(1:4,1:4)/5
  y <- z+tcrossprod(x,target)
  for(pos in c(TRUE,FALSE))for(scores in c(TRUE,FALSE)){
    co <- function(x) if(scores)t(x) else x
    r <- coordinate_sweep(co(y),co(w),co(z+tcrossprod(x,b)),
      if(scores)b else x,if(scores)x else b,c(0,0,1,-Inf,Inf,phi),
      rep(h/phi,2),pos,1L,if(scores)2L else 1L)
    v <- ifelse(abs(target)>1,target,0)
    expect_equal(c(if(scores)r$U else r$V),v)
    expect_equal(r$eta,co(z+tcrossprod(x,v)))
  }
})

test_that("certified log steps use observed curvature for scores and loadings",{
  x <- matrix(c(.4,-.1,1.2,0,.7))
  b <- matrix(c(.12,.06,-.2))
  eta <- .5+tcrossprod(x,b)
  mu <- exp(eta)
  w <- matrix(seq_len(length(mu))%%3+1,nrow(mu))
  for(id in c(3,5))for(scores in c(FALSE,TRUE)){
    th <- 2.4
    y <- if(id==3) mu*1.35 else round(mu*1.2)
    g <- if(id==3) y/mu-1 else th*(y-mu)/(th+mu)
    h <- if(id==3) y/mu else (y+th)*th*mu/(th+mu)^2
    step <- colSums(c(x)*g*w)/colSums(c(x)^2*h*w)
    expect_lt(max(abs(x))*max(abs(step)),1.75)
    co <- function(x) if(scores)t(x) else x
    ans <- coordinate_sweep(co(y),co(w),co(eta),if(scores)b else x,
       if(scores)x else b,c(id,1,th,-30,30,.4),c(0,0),FALSE,1L,if(scores)2L else 1L)
    expect_equal(ans$eta,co(eta+tcrossprod(x,step)),tolerance=1e-12)
  }
  expect_lt((expm1(1.75)-1.75)/1.75^2,1)
  expect_gt((expm1(1.8)-1.8)/1.8^2,1)
})

test_that("constrained large steps are feasible and decrease the exact objective",{
  set.seed(247)
  for(id in c(1,2,3,5)){
    f <- switch(as.character(id),"1"=poisson(),"2"=binomial(),"3"=Gamma("log"),"5"=gmf_nb(4))
    x <- matrix(runif(14),7)
    b <- matrix(runif(10),5)
    y <- matrix(sample(c(0,1),35,TRUE),7)
    if(id!=2)y <- .01+100*y
    if(id %in% c(1,5))y <- round(y)
    w <- matrix(1,7,5)
    eta <- matrix(.39,7,5)
    ans <- coordinate_sweep(y,w,eta,x,b,c(id,if(id==2)4 else 1,4,-.4,.4,1),c(0,0),TRUE,3L)
    loss <- function(a)sum(f$dev.resids(c(y),f$linkinv(c(a)),c(w)))
    expect_lte(loss(ans$eta),loss(eta)+1e-8)
    expect_lte(max(abs(ans$eta)),.4+1e-10)
    expect_equal(ans$eta,eta-tcrossprod(x,b)+tcrossprod(ans$U,ans$V))
  }
})

test_that("centred sparse fits preserve zeros and report the appropriate search dimensions",{
  set.seed(317)
  # Sparse scores are allowed to be fully populated if that scores better.
  # Check a known four-row signal here and a less sparse one separately.
  y <- tcrossprod(c(rep(0,28),rep(5,4)),rep(c(2,0,-1),16))+matrix(rnorm(32*48),32)
  for(side in c("scores","loadings","both")){
    z <- bestrankGMF(y,center=TRUE,sparse=side,dispersion=1)
    expect_gt(z$k,0)
    expect_equal(z$max_rank,if(side=="loadings")31L else 32L)
    expect_equal(z$loss,sum((y-predict(z))^2),tolerance=1e-7)
    expect_error(predict(z,shrink=TRUE),"signed dense")
    if(side=="loadings"){
      expect_lt(max(abs(colMeans(z$U))),1e-8)
      expect_true(all(z$calibration$rows==31))
    }else{
      expect_equal(which(z$U[,1]!=0),29:32)
      expect_equal(z$calibration$rows,colSums(z$U!=0))
    }
    null <- bestrankGMF(y,center=TRUE,sparse=side,max_rank=0,dispersion=1)
    expect_error(predict(null,shrink=TRUE),"signed dense")
    expect_equal(colMeans(predict(null)),colMeans(y))
  }
  y[25:28,] <- y[25:28,]+rep(rep(c(10,0,-5),16),each=4)
  z <- bestrankGMF(y,center=TRUE,sparse="scores",dispersion=1)
  expect_equal(z$calibration$rows,colSums(z$U!=0))
  expect_equal(sum((y-predict(z))^2),z$loss)
  expect_equal(bestrankGMF(y,center=TRUE,dispersion=1)$max_rank,31L)
  expect_equal(bestrankGMF(y,center=TRUE,dispersion=1,sparse="loadings",max_rank=35)$max_rank,35)
})

test_that("the code weights have unit mass for each choice of sparse factors",{
  for(sparse_u in c(FALSE,TRUE))for(sparse_v in c(FALSE,TRUE)){
    n <- 6L;p <- 5L
    ss <- if(sparse_u)seq_len(n) else n
    tt <- if(sparse_v)seq_len(p) else p
    total <- 0
    for(i in ss)for(j in tt){
      u <- matrix(as.double(1:n<=i));v <- matrix(as.double(1:p<=j))
      P <- list(sparse_u=sparse_u,sparse_v=sparse_v,nn=TRUE,
          information=1,uniform=TRUE,inflation=1,ic="support",alpha=.05)
      L <- .adaptive(P,u,v,NULL)$code
      total <- total+choose(n,i)*choose(p,j)*exp(-L)
    }
    expect_equal(total,1)
  }
})

test_that("the sparse single-component crossing includes both code-length units",{
  m <- 95
  t <- 12
  L <- log(960)+lchoose(960,t)
  d <- m+t+2*L
  x <- (d+sqrt(d^2+12*m*t))/2
  S <- m+t+x+m*t/x
  price <- function(e)component_price(m,t,e,code=L)$component
  expect_equal(price(S),S)
  expect_lt(price(S+1),S+1)
  expect_gt(price(S-1),S-1)
  expect_equal(S,370.0577674727085)
  expect_equal(component_price(m,t,S,"support",code=L)$component,636.4697423812146)
})
