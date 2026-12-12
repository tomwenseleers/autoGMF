test_that("the four published example cut-offs and ranks agree with the documentation", {
  y <- diag(c(24,22.8,22,seq(18,2,length.out=97)))
  ic <- c("prediction","fgd","support","chen_li")
  z <- lapply(ic,function(rule)bestrankGMF(y,ic=rule,dispersion=1))
  expect_equal(vapply(z,function(f)f$k,0.),c(1,1,2,3))
  expect_equal(vapply(z,function(f)f$threshold,0.),
               c(rep(40/sqrt(3),2),20+sqrt(2*log(20)),sqrt(100*log(100))))
  expect_false(isTRUE(all.equal(z[[1]]$penalty,z[[2]]$penalty)))
  expect_equal(predict(z[[1]]),predict(z[[2]]),tolerance=1e-7)
})
