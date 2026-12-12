test_that("support rectangle deletion equals full deviance and penalty differences", {
  set.seed(642)
  for(f in list(poisson(),binomial(),gaussian())){
    n <- 23L;p <- 17L
    U <- matrix(sample(c(0,0,1,-1),n*3,TRUE),n)
    V <- matrix(sample(c(0,0,1,-1),p*3,TRUE),p)
    mu <- matrix(f$linkinv(c(tcrossprod(U,V))),n)
    y <- if(f$family=="gaussian")mu else if(f$family=="poisson")
       matrix(rpois(n*p,mu),n) else matrix(rbinom(n*p,1,mu),n)
    P <- .model(f,y,matrix(1,n,p),matrix(0,n,p),FALSE,"prediction",TRUE,
                 FALSE,1,TRUE,3L,1L,1L,1.e-6,NULL)
    P$X <- matrix(0,n,0)
    P$Z <- matrix(0,p,0)
    P$design <- FALSE
    P$inflation <- 1
    P$information <- matrix(1,n,p)
    P$alpha <- .05
    z <- .state(P,U,V,0)
    P$uniform <- TRUE
    expect_equal(z$calibration,.adaptive(P,z$U,z$V,z$eta),tolerance=1.e-7)
    for(ic in c("prediction","support","fgd","chen_li")){
      P$ic <- ic
      z <- .state(P,U,V,0)
      ref <- vapply(1:3,function(j).state(P,U[,-j],V[,-j],0)$gic-z$gic,0.)
      expect_equal(.deletion_costs(P,z),ref,tolerance=1.e-7)
    }
  }
})
