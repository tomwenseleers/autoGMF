test_that("a local fit uses the supplied variance function, trial counts and dispersion",{
  n <- 180L; p <- 18L
  H <- outer(seq_len(n),c(42,130),function(i,j)exp(-.5*((i-j)/3)^2))
  V <- cbind(rep(c(1,0),each=9),rep(c(0,1),each=9))
  A <- tcrossprod(H,V)
  fits <- list(list(gaussian(),.04,0,20), list(poisson("identity"),1,.3,320),
    list(quasipoisson("identity"),2,.3,320),list(Gamma("identity"),.005,1,8),
    list(inverse.gaussian("identity"),.0001,1,8),list(gmf_nb(70,"identity"),1,1,300),
    list(binomial("identity"),1,.05,.80),list(quasibinomial("identity"),1.25,.05,.80))
  for(z in fits) {
    family <- z[[1L]]; phi <- z[[2L]]; offset <- z[[3L]]
    y <- offset+A*z[[4L]]
    bin <- grepl("binomial",family$family)
    w <- if(bin) matrix(rep(c(250,500),length.out=n*p),n) else matrix(1,n,p)
    if(bin || family$family=="poisson" || startsWith(family$family,"Negative"))
      y <- round(y*w)/w
    fit <- bestrankGMF(y,family,dispersion=phi,offset=offset,
        trials=w,ordered=TRUE,nonnegative=TRUE,radius=17,max_rank=5)
    expect_equal(fit$k,2L,info=family$family)
    mu <- predict(fit)
    expect_true(all(is.finite(mu)) && min(mu)>=offset-1e-8)
    if(bin)expect_lt(max(mu),1)
    expect_equal(fit$loss,sum(family$dev.resids(c(y),c(mu),c(w)))/phi,
                 tolerance=1e-6,info=family$family)
    expect_equal(fit$penalty,sum(fit$calibration$component+fit$calibration$entries))
    expect_equal(colSums(fit$V),rep(1,fit$k))
    expect_true(all(diff(fit$trace$Q[-1L])<=1e-4))
    # Reconstruct the Fisher length of an isolated fitted term.
    for(j in seq_len(fit$k)) {
      a <- tcrossprod(as.numeric(fit$U[,j]),fit$V[,j])
      expect_equal(fit$calibration$strength[j],sum(w*a^2/family$variance(offset+a))/phi,
                   tolerance=1e-6)
    }
  }
})

test_that("ordered fits guard the mean domain, scale and invalid sparse modes",{
  y <- matrix(1,50,5)
  f <- function(family,...)bestrankGMF(y,family,nonnegative=TRUE,ordered=TRUE,radius=8,...)
  expect_error(f(gaussian()),"background")
  expect_error(f(Gamma("identity"),offset=0,dispersion=1),"domain")
  expect_error(f(gaussian(),offset=0),"dispersion")
  expect_error(f(gmf_nb(link="identity"),offset=1),"size")
  expect_error(f(poisson("log")),"identity")
  expect_error(f(binomial("identity"),offset=1),"domain")
  expect_error(f(poisson("identity"),sparse="scores"),"together")
  expect_error(f(poisson("identity"),trials=2),"binomial")
  expect_error(f(gaussian(),offset=0,dispersion=1,peak_cutoff=0),"peak_cutoff")
  expect_equal(f(gaussian(),dispersion=1,offset=1)$k,0)
  expect_equal(f(poisson("identity"),max_rank=0)$k,0)
  # A nonstandard identity family takes the callback path.
  other <- quasi(link="identity",variance="constant")
  expect_error(f(other,dispersion=1,offset=1),"bounds")
  v <- f(other,dispersion=1,offset=1,bounds=c(0,4))
  expect_equal(v$loss,0)
  y[20:25,] <- 3
  v <- f(other,dispersion=.01,offset=1,bounds=c(0,4))
  expect_equal(v$k,1L)
  expect_equal(v$loss,sum((y-predict(v))^2)/.01,tolerance=1e-7)
})

test_that("archive caching is explicit and refuses changed content",{
  skip_if_not_installed("digest")
  f <- tempfile()
  expect_error(gcms_id_spectra(f,FALSE),"No cached")
  writeLines("broken archive",f)
  expect_error(gcms_id_spectra(f),"SHA-256")
  expect_equal(readLines(f),"broken archive")
})

test_that("a local charge never assumes more scans than were observed",{
  y <- matrix(1,48,8)
  fit <- function(scope) bestrankGMF(y,poisson("identity"),offset=1,
    ordered=TRUE,nonnegative=TRUE,ic="chen_li",scope=scope,radius=40)
  expect_equal(fit("local")$prices[3],48*log(8)+2*log(48))
  expect_equal(fit("global")$prices[3],48*log(8))
})
