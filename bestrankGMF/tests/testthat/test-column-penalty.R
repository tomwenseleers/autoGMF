test_that("constant costs equal the paired column penalty on the RSS/2 scale", {
  set.seed(12)
  X <- 8*tcrossprod(matrix(runif(160),80),matrix(runif(120),60))
  y <- pmax(X+matrix(rnorm(4800,sd=.5),80),0)
  costs <- c(fgd=gmf_gd_penalty(80,60),chen_li=80*log(60),
             support=(sqrt(80)+sqrt(60)+sqrt(2*log(20)))^2)
  active <- function(a) sum(colSums(a^2)>0)
  for(phi in c(.25,1.3))for(ic in names(costs)){
    f <- bestrankGMF(y,nonnegative=TRUE,dispersion=phi,ic=ic,max_rank=5)
    expect_gt(f$k,0)
    lambda <- phi*unname(costs[ic])/4
    obj <- sum((y-predict(f))^2)/2 + lambda*(active(f$U)+active(f$V))
    expect_equal(phi*f$gic/2,obj,tolerance=1e-8)
  }
})
