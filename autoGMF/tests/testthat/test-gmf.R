test_that("a single Bernoulli contrast has an exact null expectation of one", {
    p0 <- .1
    p1 <- .99
    delta <- qlogis(p1)-qlogis(p0)
    expect_false("bestrankGMF" %in% getNamespaceExports("autoGMF"))
    expect_false(exists("bestrankGMF", asNamespace("autoGMF"), inherits = FALSE))
    obj <- structure(list(k=1L, family=binomial(), U=matrix(c(1,0)),
        V=matrix(c(delta,0)), a=0, offset=qlogis(p0), dispersion=1),
        class="autoGMF")
    calc <- function(r) validate_terms(obj,matrix(c(r,0,0,0),2))
    z <- do.call(rbind,lapply(0:1,calc))
    p <- dbinom(0:1,1,p0)
    expect_equal(z$e_value,dbinom(0:1,1,p1)/p)
    expect_equal(sum(p*z$e_value),1)
    expect_equal(z$log_e,z$gain/2)
    expect_lt(z$gain[1],0)
    expect_equal(z$p_value,pmin(1,1/z$e_value))
    expect_equal(sum(p[z$confirmed]),0)
    # The former chi-squared reference would reject with probability 0.1.
    old <- pchisq(pmax(0,z$gain),df=1,lower.tail=FALSE)
    expect_equal(sum(p[old <= .05]),.1)
})

test_that("replacement exposure offsets and training scales are honoured", {
    a <- matrix(seq(-1,1,length.out=10))
    b <- matrix(c(-3,-1,2))
    eta <- tcrossprod(a,b)
    fit <- structure(list(k=1L, family=poisson(), U=a, V=b, a=0, offset=3, dispersion=1),
                     class="autoGMF")
    x <- matrix(rep(1:10,3),10)
    y <- matrix(round(exp(eta)*x),10)
    z <- validate_terms(fit,y,offset=log(x))
    expect_equal(z$log_e,sum(dpois(y,exp(eta)*x,log=TRUE)-dpois(y,x,log=TRUE)))
    expect_error(validate_terms(fit,t(y)))
    set.seed(832)
    m <- matrix(rnorm(160),40)
    v <- c(5,2,-3,1)
    data <- m + outer(rnorm(40),v)
    obj <- gmf(data, scale=TRUE,center=TRUE,dispersion=.1,max_rank=1)
    expect_equal(obj$k,1)
    held <- data + matrix(rnorm(length(data)),40)
    u <- validate_terms(obj,held)
    sd <- rep(obj$scale*sqrt(.1),each=40)
    mu <- predict(obj)
    baseline <- mu-sweep(tcrossprod(obj$U,obj$V),2,obj$scale,"*")
    # Training SDs are useful in the predictive density, but need not be
    # proportional to the unknown validation noise standard deviations.
    expect_equal(u$method, "column scales")
    expect_error(validate_terms(obj,held,null="fixed"))
    sd0 <- rep(sqrt(colMeans((held-baseline)^2)),each=40)
    expect_equal(u$log_e,sum(dnorm(held,mu,sd,log=TRUE)-dnorm(held,baseline,sd0,log=TRUE)))
    expect_equal(u$gain/2,sum(dnorm(held,mu,sd,log=TRUE)-dnorm(held,baseline,sd,log=TRUE)))
})

test_that("a block calibration is not a joint validation distribution", {
    b <- structure(list(k=1L,family=poisson(),U=matrix(c(1,0)),V=matrix(c(1,0)),
                        a=0,offset=0,dispersion=1,randomized=1:4),class="autoGMF")
    y <- matrix(1,2,2)
    expect_true(is.na(validate_terms(b,y)$confirmed))
    expect_error(validate_terms(b,y,null="fixed"))
    expect_true(is.finite(validate_terms(b,y,null="bound",null_loglik=0)$log_e))
})
