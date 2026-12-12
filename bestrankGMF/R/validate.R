#' Check component deletions on independent observations
#'
#' Compare a frozen predictor to the predictor omitting each individual term.
#' The validation observations must be independent of all fitting and
#' tuning decisions. A positive gain favours retention. For simple nulls
#' with exactly specified laws, including the scale and every nuisance
#' coefficient, half this gain is a log likelihood ratio. Weighted
#' Bonferroni thresholds then control the chance of any false rejection.
#' The test concerns these frozen reduced means only. It is not a test of
#' a composite low rank null. Quasi families return descriptive gains only.
#'
#' @param object A fit built independently of y.
#' @param y Independent matrix with the same mean model and dimensions.
#' @param trials Binomial trial counts in the independent replicate.
#' @param alpha Overall type I error budget for the specified simple nulls.
#' @param weights Positive weights summing to one, chosen before seeing y.
#' @return Data frame of deviance gain, log likelihood ratio and decisions.
#'   Invalid deletion means give NA. No nuisance coefficients are re-estimated.
#' @export
#' @example examples/validate_terms.R
validate_terms <- function(object,y,trials=object$trials,alpha=.05,weights=NULL){
  k <- object$k;f <- object$family
  n <- nrow(object$U);p <- nrow(object$V)
  y <- as.matrix(y)
  stopifnot(inherits(object,"bestrankGMF"),all(is.finite(y)),identical(dim(y),c(n,p)),
            length(alpha)==1L,alpha>0,alpha<1)
  if(length(trials)==1L)trials <- matrix(trials,n,p)
  stopifnot(identical(dim(trials),dim(y)),all(is.finite(trials)),
            all(trials>0 & trials==floor(trials)))
  if(!f$family%in%c("binomial","quasibinomial")&&any(trials!=1))stop("Invalid trials.")
  if(f$family%in%c("binomial","quasibinomial") &&
       (any(y<0|y>1)||(f$family=="binomial" && any(abs(y*trials-round(y*trials))>1e-6))))
    stop("Supply binomial proportions compatible with trials.")
  if((f$family=="poisson"||startsWith(tolower(f$family),"negative binomial")) &&
      any(y<0|abs(y-round(y))>1e-6))stop("Invalid counts.")
  if(f$family%in%c("Gamma","inverse.gaussian")&&any(y<=0))stop("Positive responses required.")
  if(is.null(weights))weights <- rep(1/max(1,k),k)
  stopifnot(length(weights)==k,all(weights>0),k==0L||abs(sum(weights)-1)<1e-10)
  known <- f$family%in%c("gaussian","poisson","binomial","Gamma","inverse.gaussian")||
            startsWith(tolower(f$family),"negative binomial")
  exact <- known && identical(object$dispersion_method,"fixed") && !isTRUE(object$theta_estimated) &&
           is.null(object$randomized)
  gains <- rep(NA_real_,k)
  E <- predict(object,type="link")
  sc <- object[["scale", exact=TRUE]]
  if(length(sc)>1L){
    shift <- object[["center", exact=TRUE]]
    if(length(shift)>1L){
      y <- sweep(y,2,shift,"-")
      E <- sweep(E,2,shift,"-")
    }
    y <- sweep(y,2,sc,"/")
    E <- sweep(E,2,sc,"/")
  }
  dev <- function(e,v,w){
    m <- suppressWarnings(f$linkinv(c(e)))
    if(!isTRUE(f$valideta(c(e)))||any(!is.finite(m))||!isTRUE(f$validmu(m)))return(NA_real_)
    sum(f$dev.resids(c(v),m,c(w)))/object$dispersion
  }
  for(j in seq_len(k)){
    u <- as.numeric(object$U[,j]);v <- object$V[,j]
    a <- which(u!=0);b <- which(v!=0)
    full <- E[a,b,drop=FALSE]
    reduced <- full-tcrossprod(u[a],v[b])
    gains[j] <- dev(reduced,y[a,b],trials[a,b])-dev(full,y[a,b],trials[a,b])
  }
  logLR <- if(exact)gains/2 else rep(NA_real_,k)
  data.frame(term=seq_len(k),gain=gains,logLR=logLR,threshold=-log(alpha*weights),
             predictive=gains>0,confirmed=logLR>=-log(alpha*weights))
}
