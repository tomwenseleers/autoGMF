test_that("the selection crossing coincides with hard thresholding", {
  for(pair in list(c(16,16),c(12,65),c(500,35))){
    a <- pair[1];b <- pair[2]
    h <- gmf_gd_penalty(a,b)
    y <- c(.99,1,1.01)*h
    g <- component_price(a,b,y)
    expect_equal(g$component[2],h)
    expect_true(all(diff(g$component)<=0))
    expect_equal(y[c(1,3)]>g$component[c(1,3)],c(FALSE,TRUE))
  }
  expect_error(component_price(0,6,40))
  expect_error(component_price(4,5,10,alpha=1))
})
test_that("SVD and projected design solutions agree with direct algebra", {
  set.seed(12)
  X <- cbind(1,rnorm(55))
  Z <- cbind(1,seq_len(40))
  y <- tcrossprod(matrix(rnorm(110),55),matrix(rnorm(80),40))+
         matrix(rnorm(2200),55)+X%*%matrix(rnorm(80),2)+12
  w <- qr.resid(qr(X),y-12)
  w <- t(qr.resid(qr(Z),t(w)))
  S <- svd(w)
  for(ic in c("prediction","support","fgd","chen_li")){
    fit <- bestrankGMF(y, X=X, Z=Z, offset=12, dispersion=1,ic=ic)
    expect_equal(fit$k,2)
    expect_equal(as.vector(predict(fit)),as.vector(y-w+
            S$u[,1:2]%*%diag(S$d[1:2])%*%t(S$v[,1:2])),tolerance=1e-6)
    expect_equal(fit$gic, min(fit$trace$Q),tolerance=1e-7)
    expect_equal(drop(crossprod(X,fit$U)),matrix(0,2,2),tolerance=1e-6,ignore_attr=TRUE)
    expect_lt(max(abs(crossprod(Z,fit$V))),1e-6)
  }
  a <- bestrankGMF(y,center=TRUE,dispersion=1)
  b <- bestrankGMF(y,X=matrix(1,55),dispersion=1)
  expect_equal(predict(a),predict(b),tolerance=1e-6)
  expect_error(bestrankGMF(y,X=cbind(X,X)), "independent")
  expect_error(bestrankGMF(y,X=X,center=TRUE))
  expect_equal(bestrankGMF(y,max_rank=0)$k,0)
})
test_that("sparse and dense SVD agree",{
  set.seed(15)
  y <- outer(rnorm(150),rnorm(95))+matrix(rnorm(150*95),150)
  a <- bestrankGMF(y,dispersion=1)
  b <- bestrankGMF(Matrix::Matrix(y,sparse=TRUE),dispersion=1)
  expect_equal(a$k,1)
  expect_null(b$mu)
  expect_equal(predict(a),predict(b),tolerance=1e-6)
  expect_equal(predict(b,1:4,2:4),predict(a)[1:4,2:4],tolerance=1e-6)
  expect_equal(bestrankGMF(matrix(0,8,7))$k,0)
})
test_that("the chi model matches direct white Gaussian simulation", {
  set.seed(10)
  a <- white_edges(10L,19L,1500L)
  b <- replicate(1500,svd(matrix(rnorm(190),10),nu=0,nv=0)$d[1]^2)
  expect_lt(abs(mean(a)-mean(b))/mean(b),.03)
  expect_lt(abs(median(a)-median(b))/median(b),.04)
  set.seed(11)
  x <- matrix(rnorm(600),30)
  set.seed(17)
  z <- bestrankGMF(x,dispersion=1,ic="support",null_draws=199)
  set.seed(17)
  expect_equal(z$threshold^2,sort(white_edges(30,20,199))[190])
  expect_error(bestrankGMF(x,ic="prediction",null_draws=20))
})
