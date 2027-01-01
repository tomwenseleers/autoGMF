.default_ncores <- function() {
  .hpc_available_cores()
}
#' Negative-binomial family with optional pilot size estimation
#' @param theta Positive NB2 size. Leave NULL to estimate one common size.
#' @param link Link accepted by \code{MASS::negative.binomial}.
#' @return An ordinary family object tagged for use in \code{autoGMF}.
#' @export
#' @example examples/gmf_nb.R
gmf_nb <- function(theta=NULL,link="log") {
  if(!is.null(theta))stopifnot(length(theta)==1L,is.finite(theta),theta>0)
  f <- MASS::negative.binomial(if(is.null(theta))1 else theta,link=link)
  attr(f,"gmf_auto") <- is.null(theta)
  f
}
.parse_center <- function(center) {
  if (is.logical(center) && length(center) == 1L && !is.na(center)) {
    return(c(center, FALSE))
  }
  if (is.character(center) && length(center) == 1L && !is.na(center)) {
    out <- switch(center,
      none = c(FALSE, FALSE),
      columns = , cols = , col = c(TRUE, FALSE),
      rows = , row = c(FALSE, TRUE),
      both = , double = c(TRUE, TRUE),
      NULL
    )
    if (!is.null(out)) return(out)
  }
  stop("Use FALSE/TRUE or one of 'none', 'columns', 'rows', 'both' for center.")
}
.parse_shape <- function(shape) {
  valid <- c("none", "unimodal", "logconcave")
  if (is.null(shape)) shape <- c("none", "none")
  if (!is.character(shape) || !(length(shape) %in% 1:2) || anyNA(shape) || !all(shape %in% valid)) {
    stop("shape must be a character vector of length 1 or 2 with values in c('none', 'unimodal', 'logconcave').")
  }
  if (length(shape) == 1L) shape <- c(shape, shape)
  list(names = unname(shape), id = as.integer(match(shape, valid) - 1L))
}

.parse_sparse <- function(sparse) {
  if (is.logical(sparse)) {
    if (length(sparse) == 1L && !is.na(sparse)) return(c(sparse, sparse))
    if (length(sparse) == 2L && !anyNA(sparse)) return(sparse)
  } else if (is.character(sparse) && length(sparse) == 1L && !is.na(sparse)) {
    out <- switch(sparse,
      none = c(FALSE, FALSE),
      both = c(TRUE, TRUE),
      loadings = c(FALSE, TRUE),
      scores = c(TRUE, FALSE),
      NULL
    )
    if (!is.null(out)) return(out)
  }
  stop("Use logical (length 1 or 2) or one of 'none', 'both', 'loadings', 'scores' for sparse.")
}

# Standard models use the compiled sweep. Other regular family objects
# can supply their own dev.resids, linkinv, mu.eta and variance functions.
.model <- function(f,y,trials,offset,nn,ic,sparse,intercept,phi,compiled,
                    sweeps,cycles,anchors,tol,bounds,obs=NULL,
                    upper_bound=c(Inf,Inf),angular=c(0,0),
                    L_u=NULL,L_v=NULL,graph_lambda=c(0,0),use_gpu=FALSE) {
  sp <- .parse_sparse(sparse)
  sparse_u <- sp[1L]; sparse_v <- sp[2L]; any_sparse <- sparse_u || sparse_v
  nn_mode <- .parse_nonneg(nn)
  nn_u <- nn_mode[1L]; nn_v <- nn_mode[2L]; nn_any <- any(nn_mode); nn_both <- all(nn_mode)
  key <- f$family;link <- f$link
  autoNB <- isTRUE(attr(f,"gmf_auto"))
  tw_power <- attr(f,"gmf_tweedie_power")
  theta <- 1
  if(!is.null(tw_power)) {
    theta <- as.numeric(tw_power)
    key <- "tweedie"
  } else if(grepl("^negative binomial",tolower(key))) {
    if(is.function(f$getTheta)) {
       autoNB <- isTRUE(f$n.theta>0)
       theta <- as.numeric(f$getTheta(TRUE))
       f <- MASS::negative.binomial(theta,link=link)
    }else theta <- get(".Theta",envir=environment(f$variance),inherits=FALSE)
    key <- "NB"
  }
  if(inherits(f,"extended.family"))stop("Supply a scalar ordinary GLM family, gmf_nb(), or tweedie().")
  quasi <- startsWith(key,"quasi")
  id <- match(key,c("gaussian","poisson","binomial","Gamma","inverse.gaussian","NB","tweedie"),0L)-1L
  if(key=="quasipoisson")id <- 1L
  if(key=="quasibinomial")id <- 2L
  lid <- match(link,c("identity","log","inverse","sqrt","logit","probit","cloglog","cauchit","1/mu^2"),0L)-1L
  if(is.null(obs)) obs <- trials > 0
  if(!any(obs)) stop("Matrix y has no observed entries.")
  all_obs <- all(obs)
  y_obs <- if(all_obs) y else y[obs]
  w_obs <- if(all_obs) trials else trials[obs]
  if(id==2L) {
    if(any(y_obs<0|y_obs>1) || (!quasi && any(abs(y_obs*w_obs-round(y_obs*w_obs))>1.e-6)))
       stop("Binomial y must contain proportions with compatible trial totals.")
  } else if(any(w_obs!=1))stop("Use trial totals only with binomial or quasibinomial.")
  if(id %in% c(1L,5L) && (any(y_obs<0)||(!quasi && any(abs(y_obs-round(y_obs))>1.e-6))))
      stop("Use nonnegative counts, or quasipoisson for noninteger intensities.")
  if(id==6L && theta<2 && any(y_obs<0)) stop("Tweedie(1 < p < 2) requires nonnegative responses.")
  if(id==6L && theta>2 && min(y_obs)<=0) stop("Tweedie(p > 2) requires strictly positive responses.")
  if(id %in% 3:4 && min(y_obs)<=0)stop("Positive responses required.")
  if(!quasi && id %in% c(1,2,5) && !is.null(phi) && phi!=1)stop("Unit dispersion is required.")
  autoPhi <- is.null(phi) && (quasi||id %in% c(0,3,4,6))
  if(is.null(phi))phi <- 1
  if(!all_obs) y[!obs] <- if(id %in% 3:4 || (id==6L && theta>2)) 1.0 else 0.0
  n <- nrow(y);p <- ncol(y)
  ll <- log(log(max(3,sum(w_obs))))
  s <- list(y=y,w=trials,obs=obs,n_obs=sum(obs),has_na=!all_obs,offset=offset,f=f,id=id,
            nn=nn_any,nn_u=nn_u,nn_v=nn_v,nn_both=nn_both,nn_mode=nn_mode,
            upper_bound=upper_bound,angular=angular,L_u=L_u,L_v=L_v,graph_lambda=graph_lambda,
            use_gpu=isTRUE(use_gpu),
            sparse=any_sparse,sparse_u=sparse_u,sparse_v=sparse_v,
            intercept=intercept,ic=ic,phi=phi,theta=theta,autoNB=autoNB,autoPhi=autoPhi,
            quasi=quasi,sweeps=sweeps,cycles=cycles,tol=tol,anchors=anchors,
            dictionary=nn_both&&sparse_u&&sparse_v&&id==2L&&link=="logit",
            tax=if(ic=="fgd")gmf_gd_penalty(n,p) else max(n,p)*log(min(n,p)),
            price=c(if(sparse_u)log(n)*ll else 0, if(sparse_v)log(p)*ll else 0))
  lo <- -Inf; hi <- Inf
  if(link=="log"){lo <- -30;hi <- if(id==2L)-1e-8 else 30}
  if(link=="identity" && id %in% 1:6)lo <- 1e-10
  if(link=="identity" && id==2L)hi <- 1-1.e-10
  if(link %in% c("sqrt","1/mu^2") || (link=="inverse"&&id>0))lo <- 1e-10
  if(link=="logit"){lo <- -8;hi <- 8}
  if(link=="probit"){lo <- -7;hi <- 7}
  if(link=="cauchit"){lo <- -1e6;hi <- 1e6}
  if(link=="cloglog"){lo <- -25;hi <- 3.3}
  if(!is.null(bounds)){
    stopifnot(length(bounds)==2L,!anyNA(bounds),bounds[1]<bounds[2])
    lo <- max(lo,bounds[1]); hi <- min(hi,bounds[2])
  }
  if(lo>=hi)stop("Empty predictor range.")
  s$lo <- lo;s$hi <- hi
  s$cfg <- c(id,lid,theta,lo,hi,phi)
  if(compiled && id>=0 && lid>=0)s$native <- coordinate_sweep
  if(compiled && id==1L && link=="log" && all_obs){
    positive <- y[y>0]
    s$constant <- sum(positive*(log(positive)-1))
  }
  s
}
# Use a single provisional mean fit for nuisance estimation. Holding the
# scale fixed prevents a candidate from improving its score by inflating it.
.estimate <- function(P,cap) {
  A <- P
  n <- nrow(P$y);p <- ncol(P$y)
  nr <- n-ncol(A$X);nc <- p-ncol(A$Z)
  k <- min(cap,6L,max(1L,floor(min(nr,nc)/12)))
  if(!all(P$obs)){
    df_nuis <- n*p - nr*nc + as.integer(A$intercept)
    while(k > 1L && (P$n_obs - df_nuis - k*(nr+nc-k)) < max(10, 0.70*P$n_obs)) k <- k - 1L
  }
  A$ic <- "pilot";A$tax <- 0; A$sparse <- FALSE;A$sparse_u <- FALSE;A$sparse_v <- FALSE;A$price <- c(0,0);A$dictionary <- FALSE;A$shape_id <- c(0L,0L);A$any_shape <- FALSE
  A$L_u <- NULL; A$L_v <- NULL; A$graph_lambda <- c(0,0); A$angular <- c(0,0); A$upper_bound <- c(Inf,Inf)
  A$sweeps <- min(P$sweeps,3L);A$cycles <- 1L;A$anchors <- min(A$anchors,1L)
  z <- .search(A,k,pilot=TRUE)
  mu <- A$f$linkinv(c(z$eta))
  df <- if(all(P$obs)) max(1,(nr-z$k)*(nc-z$k)-as.integer(A$intercept)) else
    max(1,P$n_obs-(n*p-(nr-z$k)*(nc-z$k))-as.integer(A$intercept))
  obs_v <- c(P$obs)
  if(P$autoNB) {
     yo <- c(P$y)[obs_v]; mo <- mu[obs_v]
     obj <- function(a) -sum(dnbinom(yo,mu=mo,size=exp(a),log=TRUE))
     th <- exp(optimize(obj,log(c(1e-4,1e6)))$minimum)
     P$f <- MASS::negative.binomial(th,link=P$f$link)
     P$theta <- P$cfg[3] <- th
  }else{
     v <- sum(c(P$w)[obs_v]*(c(P$y)[obs_v]-mu[obs_v])^2/P$f$variance(mu[obs_v]))/df
     if(!is.finite(v))stop("Cannot estimate dispersion. Supply a positive dispersion.")
     P$phi <- P$cfg[6] <- max(if(P$quasi)1 else 1e-10,v)
  }
  P$pilot_rank <- z$k
  P
}
#' Unified Generalised Exponential-Family Matrix Factorisation with Automatic Rank Selection
#'
#' Fits low-rank matrix factorisations under arbitrary exponential dispersion
#' families, differentiable link functions, and quasi-likelihoods while
#' automatically selecting the rank (or number of active sparse, nonnegative,
#' or localised components) in a single adaptive pass without cross-validation
#' grids or cubic \eqn{O(k^3)} factor inversions.
#'
#' Classical and generalised factorisations arise as special cases of one
#' penalised-deviance framework:
#' \itemize{
#'   \item \strong{Truncated SVD & Classical PCA}:
#'     \code{family = gaussian("identity")}, \code{nonnegative = FALSE},
#'     \code{sparse = FALSE}, with \code{column_intercept = FALSE, row_intercept = FALSE}
#'     (SVD), \code{column_intercept = TRUE} (covariance PCA; equivalent to
#'     \code{center = TRUE}), \code{column_intercept = TRUE, scale = TRUE}
#'     (correlation PCA), \code{row_intercept = TRUE} (row-centred PCA), or
#'     \code{row_intercept = TRUE, column_intercept = TRUE} (double-centred
#'     PCA / AMMI). Uses adaptive doubling Krylov partial SVD (\pkg{RSpectra})
#'     with matrix-free linear operators on sparse \code{Matrix::dgCMatrix}
#'     inputs so intercepts, standardisation, and \code{X}/\code{Z} projections
#'     never densify the matrix.
#'   \item \strong{Sparse PCA, Sparse SVD & Biclustering}:
#'     \code{family = gaussian("identity")}, \code{sparse = "loadings"}
#'     (Sparse PCA; add \code{scale = TRUE} for correlation Sparse PCA),
#'     \code{sparse = "scores"}, or \code{sparse = "both"} (sparse SVD /
#'     biclustering), with optional column and/or row intercepts.
#'   \item \strong{Exponential-Family PCA (EPCA) / GLM-PCA, Compositional
#'     GLM-PCA & Sparse GMF}: arbitrary
#'     exponential dispersion families or quasi-likelihoods---including Poisson
#'     PCA (\code{poisson("log")}), compositional GLM-PCA
#'     (\code{poisson("log")} or \code{\link{gmf_nb}()} with
#'     \code{row_intercept = TRUE, column_intercept = TRUE}, requiring no
#'     pseudocounts), Bernoulli/logistic/binomial PCA and exploratory MIRT
#'     (\code{binomial("logit")} or \code{"probit"}), Gamma / multiplicative
#'     compositional PCA (\code{Gamma("log")}), inverse-Gaussian PCA, and
#'     quasi-likelihood models---with optional \code{column_intercept},
#'     \code{row_intercept}, row/column covariates \code{X}, \code{Z}, binomial
#'     \code{trials}, fixed \code{offset}s, and entrywise sparsity
#'     (\code{sparse = "loadings" | "scores" | "both"}).
#'   \item \strong{Nonnegative & Sparse NMF Across Bregman Divergences}:
#'     \code{nonnegative = TRUE} under Euclidean (\code{gaussian}), generalised
#'     KL / I-divergence (\code{poisson("identity")}), Itakura--Saito
#'     (\code{Gamma("identity")}), negative-binomial
#'     (\code{gmf_nb(link = "identity")}), or logistic binary
#'     (\code{binomial("logit")}) losses, with optional one- or two-sided
#'     entrywise sparsity (\code{sparse = "loadings" | "scores" | "both"}).
#'   \item \strong{Ordered / Localised Additive Mixtures}: \code{ordered = TRUE}
#'     and \code{nonnegative = TRUE} on the identity link across 8 native
#'     exponential families (Gaussian, Poisson, quasi-Poisson, NB2, Gamma,
#'     inverse Gaussian, binomial, quasi-binomial) for localised, possibly
#'     overlapping and multimodal profiles where the component count can exceed
#'     the matrix rank.
#'   \item \strong{Matrix Completion with Missing Entries (\code{NA})}:
#'     native missing-entry (\code{NA}) handling across all models---including
#'     stagewise regularised EM-SVD with Gavish--Donoho shrinkage for incomplete
#'     dense signed Gaussian matrices and masked Fisher-weighted cyclic scoring
#'     for exponential-family, sparse, nonnegative, and ordered models---with
#'     missing-entry calibration invariance up to high missingness.
#' }
#'
#' With inverse link \eqn{h}, the structured mean model is \eqn{\mu = h(\eta)},
#' where
#' \deqn{\eta = O + c_0 \mathbf{1}\mathbf{1}^\top + X A^\top + B Z^\top + U V^\top.}
#' Use \code{ic = "prediction"} to minimise mean-matrix reconstruction error
#' (exact Gavish--Donoho hard thresholding on dense Gaussian SVD) or
#' \code{ic = "support"} to detect latent components and account for support
#' search complexity. Dense Gaussian SVD selects globally along the projected
#' SVD path; general, sparse, nonnegative, and ordered models use compiled
#' C++17 local cyclic scoring with one-step monotone Newton updates (falling
#' back to checked step-halving when needed). Under nonnegativity or sparsity,
#' the component count can exceed the ordinary algebraic matrix rank, and exact
#' recovery of individual nonzero entries requires further assumptions.
#'
#' @param y Numeric matrix. Missing entries (\code{NA}) are supported natively
#'   across Gaussian (stagewise regularised EM-SVD), exponential-family, sparse,
#'   nonnegative, and ordered fits. Use proportions for binomial responses. Sparse
#'   input (\code{Matrix::dgCMatrix}) is supported on the complete Gaussian
#'   SVD/PCA path, including \code{center = TRUE}, \code{scale = TRUE}, and
#'   \code{X}/\code{Z} designs via matrix-free operators without densifying
#'   \code{y}. Ordered input is densified.
#' @param family A scalar R family or constructor, or \code{\link{gmf_nb}}.
#' @param nonnegative Logical scalar or length-2 vector \code{c(nn_u, nn_v)}:
#'   \code{TRUE} constrains both \code{U} and \code{V} to be nonnegative (NMF),
#'   \code{FALSE} leaves both signed, and \code{c(FALSE, TRUE)} /
#'   \code{c(TRUE, FALSE)} fits Semi-NMF with one nonnegative and one signed mode.
#' @param sparse Entrywise sparsity specification: \code{FALSE} or \code{"none"}
#'   for dense factors, \code{TRUE} or \code{"both"} for sparse scores and
#'   loadings, \code{"loadings"} (or \code{c(FALSE, TRUE)}) for sparse loadings
#'   with dense scores (Sparse PCA), or \code{"scores"} (or \code{c(TRUE, FALSE)})
#'   for sparse scores with dense loadings. With sparse scores centring
#'   fits column intercepts without projecting the scores, which would
#'   generally destroy their zeros. Ordered fits always sparsify both sides.
#' @param max_rank Search ceiling. Defaults to the smaller dimension or,
#'   for ordered data, the ceiling of one third of the scan count. Dense
#'   signed dimensions exclude designs and centring. An explicit larger
#'   component budget is permitted for sparse or nonnegative factors.
#' @param intercept Include a scalar intercept. Defaults to \code{TRUE} for general
#'   models without designs, centring, or offsets, except Gaussian identity and
#'   ordered fits.
#' @param offset Scalar or matrix on the link scale. Ordered fits estimate a
#'   background for Poisson and quasi-Poisson when this is \code{NULL}.
#'   For other ordered families supply a fixed nonnegative background
#'   in the mean domain, strictly positive for Gamma, inverse Gaussian
#'   and NB2, and strictly between zero and one for binomial models.
#' @param trials Positive integer binomial trial totals, scalar or matrix.
#' @param dispersion Positive scale. If omitted, estimate by a spectral or
#'   pilot method where applicable. Ordered quasi-counts require a scale
#'   unless a noninteger count lattice can be verified. Supply a scale for
#'   ordered Gaussian, Gamma, inverse Gaussian and quasi-binomial fits.
#' @param ic Information criterion. Use \code{"prediction"} for reconstruction
#'   or \code{"support"} for component detection. Two alternative penalties
#'   are implemented for comparison. \code{"fgd"} uses the fixed
#'   Gavish--Donoho prediction threshold, and \code{"chen_li"} uses the
#'   joint-likelihood information criterion for estimating the number of
#'   latent factors. See Details for the assumptions and adaptations.
#' @param X,Z Full-column-rank numeric design matrices with one row per row
#'   or column of \code{y}. Include a constant in a design if needed. No separate
#'   intercept or centring is allowed with designs.
#' @param alpha Tail level in \code{(0,1)} for the support penalty. It is not a
#'   guaranteed error rate after adaptive non-Gaussian fitting.
#' @param null_draws Number of real white-Wishart draws for an optional
#'   Gaussian SVD support threshold. Zero uses the analytic envelope.
#'   For finite-sample error control use known variance and an independent
#'   random seed. Use at least \code{1/alpha - 1} draws. See the theory article.
#' @param blocks Optional vector of labels for dependent groups of columns.
#'   For signed dense general models, use a row-by-block sign randomization
#'   of the null Pearson residuals to estimate a spectral inflation factor.
#'   The result is a sensitivity analysis under fitted nuisance effects.
#' @param permutations Number of sign randomizations for block calibration.
#' @param ordered Fit an ordered additive mixture with nonnegative factors and an
#'   identity link. Each sparse profile lies within a window of consecutive
#'   rows. The channel loadings are also sparse.
#'   Gaussian, Poisson, binomial, Gamma, inverse Gaussian, NB2
#'   with fixed size, quasi-Poisson and quasi-binomial have native code.
#'   Other scalar families require a variance, unit deviance, dispersion
#'   and finite admissible \code{bounds}. R callbacks are slower.
#' @param peak_cutoff Positive threshold for smoothed channel maxima
#'   in ordered fits. Lower values propose more windows. This proposal
#'   threshold does not replace the information criterion.
#'   Requires nonnegativity and always applies entrywise selection.
#' @param scope Use the window width and number of possible locations
#'   (\code{"local"}) or both matrix dimensions (\code{"global"}) for
#'   the component penalty. Either choice uses the same local windows.
#' @param radius Window half-width in rows.
#' @param sweeps Maximum number of refit passes per stage.
#' @param cycles Repetitions per side in a general Fisher sweep.
#' @param anchors Number of additional positive starting directions.
#' @param rounds Extra searches for peaks in ordered residuals.
#' @param init Optional list of general starting factors \code{U}, \code{V} and scalar \code{a}.
#' @param tol Relative stopping tolerance for general refits.
#' @param column_intercept Logical. Fit one intercept per column
#'   (\eqn{\mathbf{1}_n \alpha^\top} on the link scale; equivalent to
#'   \code{X = matrix(1, n, 1)}, and to column centring \code{center = TRUE}
#'   in Gaussian PCA). Applied matrix-free on sparse \code{dgCMatrix} inputs on
#'   the Gaussian SVD/PCA path.
#' @param row_intercept Logical. Fit one intercept per row
#'   (\eqn{\beta \mathbf{1}_p^\top} on the link scale; equivalent to
#'   \code{Z = matrix(1, p, 1)}, and to row centring in Gaussian PCA).
#'   Combining \code{row_intercept = TRUE} and \code{column_intercept = TRUE}
#'   with \code{poisson("log")} gives a multinomial likelihood after profiling
#'   the row intercepts. Larger row totals give more weight to that sample.
#'   A log-linked \code{\link{gmf_nb}()} gives an overdispersed count model
#'   with its own likelihood. Both accept zeros without pseudocounts.
#'   With \code{gaussian()} the two intercepts give double-centred PCA.
#' @param center Optional convenience alias for \code{column_intercept} and
#'   \code{row_intercept} (familiar from Gaussian PCA): \code{FALSE} or
#'   \code{"none"} sets both to \code{FALSE}; \code{TRUE} or \code{"columns"}
#'   sets \code{column_intercept = TRUE}; \code{"rows"} sets
#'   \code{row_intercept = TRUE}; and \code{"both"} (or \code{"double"}) sets
#'   both to \code{TRUE}. Leave \code{NULL} when specifying
#'   \code{column_intercept} / \code{row_intercept} directly.
#' @param scale Logical. Standardise columns to unit variance (sample SD when
#'   \code{column_intercept = TRUE}, giving correlation PCA; root mean square
#'   when \code{column_intercept = FALSE}) for signed Gaussian identity models
#'   without \code{row_intercept}, \code{X}/\code{Z} designs, offsets, or
#'   explicit scalar intercepts. Constant zero-variance columns remain zero
#'   with stored scale 1. Applied matrix-free on sparse \code{dgCMatrix} inputs
#'   without densifying. Factors \code{U, V} are returned on the standardised
#'   scale and \code{predict()} maps them back to the original data units.
#' @param materialize Store fitted matrices. Defaults to \code{FALSE} on sparse
#'   inputs and ordered fits.
#' @param compiled Use compiled general sweeps. Set \code{FALSE} to use custom R
#'   variance or link functions with built-in names. Ordered fits require \code{TRUE}.
#' @param bounds Pair of predictor bounds, required for custom ordered fits.
#' @param ncores Positive integer number of OpenMP threads for compiled C++17
#'   kernels (cyclic coordinate updates, sparse column statistics, Wishart
#'   calibration, and ordered baseline estimation). Leave \code{NULL} to use
#'   \code{max(1L, round(parallel::detectCores() / 2))} (capped at 2 when
#'   \code{_R_CHECK_LIMIT_CORES_} is set). Results are deterministic across
#'   thread counts.
#' @details
#' The criterion is the residual deviance divided by the dispersion plus the
#' sum of the component penalties. In a Gaussian SVD a component reduces the
#' first term by its squared singular value divided by the error variance.
#' \describe{
#' \item{\code{prediction}}{Adjust the cost of retaining each component
#' according to its estimated strength and the Fisher information for its
#' individual scores and loadings. For a signed dense fit one can additionally
#' use \code{predict(fit, shrink = TRUE)} to reduce reconstruction error.}
#' \item{\code{fgd}}{Use the squared Gavish--Donoho threshold in noise units
#' for the given dimensions. In an unconstrained identity-Gaussian SVD this
#' selects the same rank as \code{prediction} at a common noise scale, even
#' though the numerical penalties differ. With a general link or unequal
#' Fisher weights the two rules can select different numbers of components.
#' This option is unavailable for ordered data.}
#' \item{\code{support}}{For a dense Gaussian matrix with residual dimensions
#' \eqn{m,l}, the squared threshold in noise units is
#' \eqn{(\sqrt m+\sqrt l+\sqrt{2\log(1/\alpha)})^2}.
#' With fixed designs, independent Gaussian errors and known variance, the
#' chance of retaining too many components is at most \code{alpha}.
#' A simulated threshold is available via \code{null_draws}. With sparse
#' factors the support is the set of nonzero entries. The penalty accounts
#' for the search over these sets. Correct recovery of the individual entries
#' requires additional assumptions.}
#' \item{\code{chen_li}}{For a complete matrix of dimensions \eqn{n,p}, the
#' Chen--Li penalty per factor is \eqn{\max(n,p)\log(\min(n,p))}.
#' The original consistency result concerns the number of latent factors
#' under the assumptions of their joint-likelihood model.}
#' }
#' On the Gaussian SVD path the dimensions exclude fitted design spaces.
#' For sparse fits, both comparison criteria use the numbers of active rows
#' and columns and include a penalty for the choice of these rows and columns.
#' Ordered Chen--Li fits use either the whole matrix or the local window,
#' adding twice the log of the scan count for the choice of a window.
#' The extensions to generalised, sparse and ordered models are proposals.
#' See the \href{https://tomwenseleers.github.io/autoGMF/articles/calibration.html}{derivation and numerical comparison}.
#'
#' For Gaussian nonnegative factorisation with active pairs, no nuisance
#' terms and no entrywise selection, a constant per-component cost C gives
#' the column penalty of He and Gu with \eqn{\lambda=\phi C/4} when their
#' ridge term is omitted. Each term has two nonzero factor columns. This
#' equality of objectives applies to \code{fgd}, \code{chen_li} and
#' analytic \code{support} in this setting. \code{prediction} uses
#' component-specific costs. The regularisation path and marginal loss
#' rule of He and Gu are separate procedures, not implemented here.
#' @references
#' He, Y. and Gu, R. (2026). Automatic model-order selection for nonnegative
#' matrix factorization via column \eqn{\ell_{2,0}} regularization.
#' \url{https://arxiv.org/abs/2607.24193}.
#'
#' Gavish, M. and Donoho, D. L. (2014). The optimal hard threshold for
#' singular values is \eqn{4/\sqrt{3}}. \doi{10.1109/TIT.2014.2323359}.
#'
#' Chen, Y. and Li, X. (2022). Determining the number of factors in
#' high-dimensional generalized latent factor models. \doi{10.1093/biomet/asab044}.
#'
#' Bunea, F., She, Y. and Wegkamp, M. H. (2011). Optimal selection of reduced
#' rank estimators of high-dimensional matrices. \doi{10.1214/11-AOS876}.
#'
#' Birge, L. and Massart, P. (2001). Gaussian model selection.
#' \doi{10.1007/s100970100031}.
#' @return An object of class \code{autoGMF}. Components include count
#'   \code{k}, factors \code{U,V}, score \code{gic}, \code{loss},
#'   \code{penalty}, \code{trace}, \code{cap_reached} and dispersion.
#'   Design coefficients \code{A,B} use the supplied bases. Adaptive fits
#'   report component penalties in \code{calibration} when terms survive.
#' @seealso \code{\link{component_price}}, \code{\link{validate_terms}},
#'   \code{\link{ordplot}}, \code{\link{clr_loadings}},
#'   \code{\link{fitted_compositions}}
#' @param weights Optional nonnegative observation weight matrix (or row/column
#'   vector) for weighted PCA and weighted GLRM factorisation.
#' @param simplex Logical; constrain rows of \code{U} to lie on the probability
#'   simplex (\eqn{u_{iq} \ge 0,\; \sum_q u_{iq} = 1}) for topic models and
#'   admixture factorisation.
#' @param archetypal Logical; fit Cutler--Breiman archetypal analysis
#'   (\eqn{U \in \Delta^{k-1}} and prototypes constrained to convex combinations
#'   of observed rows).
#' @param shape Optional per-mode shape constraint: a character vector of length
#'   1 (applied to both modes) or length 2 for \code{(U, V)} with values in
#'   \code{c("none", "unimodal", "logconcave")}. \code{"unimodal"} enforces exact
#'   \eqn{O(n)} prefix/suffix PAVA unimodality; \code{"logconcave"} enforces
#'   exact \eqn{O(q)} tridiagonal \eqn{\mathrm{LDL}^\top} discrete log-concavity
#'   (nonnegative on identity/non-log links, or concave on log links so
#'   \eqn{\exp(u)} is log-concave). Supported on both general and \code{ordered}
#'   fits.
#' @param upper_bound Optional positive box upper bound (scalar or length-2
#'   \code{c(ub_u, ub_v)}; default \code{Inf}). For nonnegative modes enforces
#'   \eqn{0 \le f \le \text{ub}}; for signed modes enforces \eqn{|f| \le \text{ub}}.
#' @param angular Nonnegative scalar or length-2 vector \code{c(ang_u, ang_v)}
#'   imposing an angular decorrelation / orthogonality penalty
#'   \eqn{\frac{\alpha}{2}\sum_{q \neq r}(f_q^\top f_r)^2} (default \code{0}).
#' @param graph_U,graph_V Optional \eqn{n \times n} / \eqn{p \times p} sparse
#'   (\code{Matrix::dgCMatrix}) or dense symmetric adjacency matrix \eqn{W \ge 0}
#'   or graph Laplacian \eqn{L = D - W} for spatial or gene-network smoothness
#'   regularisation \eqn{\frac{\lambda}{2}\mathrm{tr}(U^\top L_U U)} /
#'   \eqn{\frac{\lambda}{2}\mathrm{tr}(V^\top L_V V)}.
#' @param graph_lambda Nonnegative scalar or length-2 vector
#'   \code{c(lam_u, lam_v)} controlling graph-Laplacian smoothness strength
#'   (default \code{0}).
#' @param gpu Logical or \code{"auto"}: optional zero-dependency cross-platform
#'   OpenCL GPU acceleration (default \code{FALSE}; see \code{\link{gpu_support}}
#'   for Windows/Linux/macOS prerequisites and automatic CPU fallback).
#' @export
#' @example examples/gmf.R
gmf <- function(y,family=gaussian(),nonnegative=FALSE,sparse=FALSE,
       max_rank=NULL,intercept=NULL,offset=NULL,trials=1,dispersion=NULL,
       ic=c("prediction","support","fgd","chen_li"),X=NULL,Z=NULL,alpha=.05,
       ordered=FALSE,scope=c("local","global"),radius=40L,null_draws=0L,
       blocks=NULL,permutations=39L,
       sweeps=if(ordered)10L else if(any(.parse_nonneg(nonnegative)) && !any(.parse_sparse(sparse)))12L else 6L,
       cycles=2L,anchors=3L,rounds=1L,
       init=NULL,tol=1.e-6,column_intercept=FALSE,row_intercept=FALSE,
       center=NULL,scale=FALSE,materialize=NULL,compiled=TRUE,
       bounds=NULL,peak_cutoff=6,ncores=NULL,
       weights=NULL,simplex=FALSE,archetypal=FALSE,shape="none",
       upper_bound=Inf,angular=0,graph_U=NULL,graph_V=NULL,graph_lambda=0,
       gpu=FALSE) {
  ic <- match.arg(ic)
  scope <- match.arg(scope)
  nn_mode <- .parse_nonneg(nonnegative)
  nn <- any(nn_mode)
  nn_both <- all(nn_mode)
  ub_pair <- .parse_mode_pair(upper_bound, "upper_bound", default = Inf, allow_inf = TRUE)
  ang_pair <- .parse_mode_pair(angular, "angular", default = 0.0)
  glam_pair <- .parse_mode_pair(graph_lambda, "graph_lambda", default = 0.0)
  sh_parsed <- .parse_shape(shape)
  shape_id <- sh_parsed$id
  shape_names <- sh_parsed$names
  any_shape <- any(shape_id > 0L)
  stopifnot(length(alpha)==1L,alpha>0,alpha<1)
  if(is.null(ncores)) ncores <- .default_ncores()
  if(!is.numeric(ncores)||length(ncores)!=1L||!is.finite(ncores)||ncores<1||ncores!=floor(ncores))
    stop("ncores must be a positive integer.")
  ncores <- as.integer(ncores)
  .prev_thr <- .hpc_with_threads(blas = .hpc_blas_cap(ncores), openmp = ncores)
  on.exit(.hpc_restore_threads(.prev_thr), add = TRUE)
  # Direct 10x Genomics (.mtx/.mtx.gz/dir/.h5) or AnnData (.h5ad) sparse single-cell input
  if (is.character(y) && length(y) == 1L) {
    y <- read_10x(y)
    if (missing(family)) family <- gmf_nb()
    if (missing(row_intercept) && is.null(offset) && is.null(center)) row_intercept <- TRUE
    fam_chk <- if (is.function(family)) family() else family
    is_gauss_svd <- inherits(fam_chk, "family") && identical(fam_chk$family, "gaussian") &&
                    identical(fam_chk$link, "identity") && !nn && !isTRUE(ordered)
    if (!is_gauss_svd) {
      if (as.double(nrow(y)) * as.double(ncol(y)) > 2e8) {
        stop("Non-Gaussian dense GMF on >2e8 entries exceeds dense RAM budget; filter with read_10x(..., min_cells=...) or use family = gaussian() (matrix-free sparse SVD).")
      }
      y <- as.matrix(y)
    }
  }
  # Native complex-valued dense or sparse (complex_sparse) matrix path
  if (is.complex(y) || inherits(y, "complex_sparse")) {
    return(.gmf_complex(y = y, family = family, nonnegative = nonnegative,
                        sparse = sparse, max_rank = max_rank, dispersion = dispersion,
                        ic = ic, alpha = alpha, null_draws = null_draws,
                        sweeps = sweeps, cycles = cycles, tol = tol,
                        column_intercept = column_intercept, row_intercept = row_intercept,
                        center = center, scale = scale, materialize = materialize,
                        ncores = ncores, shape = shape))
  }
  # Dispatch extended GLRM families (ZIP, ZINB, DM, Student-t, Tobit, Ordinal, Mixed-Type),
  # continuous entrywise weights, simplex/topic NMF, and archetypal analysis
  is_ext_fam <- (is.list(family) && !inherits(family,"family")) ||
                (!is.function(family) && !is.null(attr(family,"gmf_ext"))) ||
                is.data.frame(y)
  if(is_ext_fam || !is.null(weights) || isTRUE(simplex) || isTRUE(archetypal)) {
    return(.gmf_extended(y=y,family=family,nonnegative=nonnegative,sparse=sparse,
                         max_rank=max_rank,intercept=intercept,offset=offset,
                         trials=trials,dispersion=dispersion,ic=ic,X=X,Z=Z,
                         alpha=alpha,sweeps=sweeps,cycles=cycles,tol=tol,
                         column_intercept=column_intercept,row_intercept=row_intercept,
                         center=center,scale=scale,weights=weights,
                         simplex=simplex,archetypal=archetypal,ncores=ncores,
                         shape_id=shape_id,shape_names=shape_names))
  }
  for(x in list(ordered,scale,compiled,column_intercept,row_intercept))
    if(!is.logical(x)||length(x)!=1L||is.na(x))stop("Switches must be TRUE or FALSE.")
  if(!is.null(center)) {
    cen <- .parse_center(center)
    if((!missing(column_intercept) && column_intercept != cen[1L]) ||
       (!missing(row_intercept) && row_intercept != cen[2L]))
      stop("Conflicting center and column_intercept/row_intercept arguments; specify one convention.")
    center_col <- cen[1L]; center_row <- cen[2L]
  } else {
    center_col <- column_intercept; center_row <- row_intercept
  }
  any_center <- center_col || center_row
  sp <- .parse_sparse(sparse)
  sparse_u <- sp[1L]; sparse_v <- sp[2L]; any_sparse <- sparse_u || sparse_v
  for(x in list(intercept,materialize))
    if(!is.null(x)&&(!is.logical(x)||length(x)!=1L||is.na(x)))stop("Invalid logical argument.")
  if(is.function(family))family <- family()
  if(!inherits(family,"family"))stop("Supply a scalar R family object.")
  if(!is.function(family$dev.resids) || !is.function(family$mu.eta) ||
     !is.function(family$variance)||!is.function(family$linkfun)||!is.function(family$linkinv)||
     length(family$link)!=1L||length(family$family)!=1L)
     stop("Need a named GLM family with deviance, variance, link, inverse and derivative.")
  if(!is.function(family$valideta))family$valideta <- function(x)TRUE
  if(!is.function(family$validmu))family$validmu <- function(x)TRUE
  if(length(dim(y))!=2L||min(dim(y))<2L)stop("Supply a matrix with at least two rows and columns.")
  n <- nrow(y);p <- ncol(y)
  L_u <- if (!is.null(graph_U)) .prep_graph_laplacian(graph_U, n, "graph_U") else NULL
  L_v <- if (!is.null(graph_V)) .prep_graph_laplacian(graph_V, p, "graph_V") else NULL
  if (is.null(L_u)) glam_pair[1L] <- 0.0
  if (is.null(L_v)) glam_pair[2L] <- 0.0
  has_extra_reg <- any(is.finite(ub_pair)) || any(ang_pair > 0) || any(glam_pair > 0)
  dx <- .basis(X,n);dz <- .basis(Z,p)
  design <- ncol(dx$Q)>0L||ncol(dz$Q)>0L
  if(design && (ordered || any_center || isTRUE(intercept)))
    stop("Include an intercept in X or Z. Design matrices require ordered=FALSE and center=FALSE.")
  thin <- inherits(y,"sparseMatrix")
  if(thin && !inherits(y,"dgCMatrix"))y <- methods::as(y,"dgCMatrix")
  if(!thin){y <- as.matrix(y);storage.mode(y)<-"double"}
  has_na <- if(thin) anyNA(y@x) else anyNA(y)
  if(if(thin) any(is.infinite(y@x)|is.nan(y@x)) else any(is.infinite(y)|is.nan(y)))
    stop("Observed entries of y must be finite (use NA for missing).")
  whole <- function(x,low=0)length(x)==1L&&is.finite(x)&&x>=low&&x==floor(x)
  if(is.null(max_rank))max_rank <- if(ordered)ceiling(n/3) else if(nn)min(n,p) else
    min(n-if(sparse_u)0L else ncol(dx$Q)+as.integer(center_col),
        p-if(sparse_v)0L else ncol(dz$Q)+as.integer(center_row))
  if(is.null(materialize))materialize <- !ordered&&!thin
  stopifnot(whole(max_rank),whole(sweeps,1),whole(cycles,1),whole(anchors),
       whole(rounds),length(tol)==1L,is.finite(tol),tol>=0,
       is.null(dispersion)||(length(dispersion)==1L && is.finite(dispersion)&&dispersion>0))
  spectral_ok <- family$family=="gaussian" && family$link=="identity"
  if(!is.null(blocks)){
    if(length(blocks)!=p || anyNA(blocks) || length(unique(blocks))<2L ||
       !whole(permutations,3) || spectral_ok || any_sparse || nn || ordered ||
       !ic%in%c("support","prediction"))
      stop("Use two or more column blocks with a signed, dense general model and an adaptive criterion.")
    blocks <- match(blocks,unique(blocks))
  }
  if(whole(null_draws) && null_draws>0L &&
      (!spectral_ok||ordered||any_sparse||nn||any_shape||isTRUE(intercept)||!is.null(init)||
       !is.null(bounds)||ic!="support"||alpha*(1+null_draws)<1-1e-12))
    stop("Use null_draws only for support on the Gaussian SVD path with enough draws.")
  if(!whole(null_draws))
    stop("Use null_draws only for support on the Gaussian SVD path with enough draws.")
  if(scale){
    if(!spectral_ok || nn || ordered || design || center_row || isTRUE(intercept) ||
       (!is.null(offset) && !(length(offset)==1L && isTRUE(offset==0))))
      stop("Column standardisation (scale=TRUE) is supported for signed Gaussian identity models without row centring, X/Z designs, offsets, or intercepts.")
  }
  if(is.null(intercept))intercept <- !design && !any_center && !scale && !ordered && !spectral_ok && is.null(offset)
  finish <- function(ans,f=family){
     ans$family <- f;ans$criterion <- ic;ans$alpha <- alpha
     ans$scope <- if(ordered)scope else NULL
     ans$trials <- trials
     ans$sparse <- if(ordered)c(TRUE,TRUE) else unname(sp)
     ans$nonnegative_mode <- if(ordered)c(TRUE,TRUE) else unname(nn_mode)
     ans$upper_bound <- unname(ub_pair)
     ans$angular <- unname(ang_pair)
     ans$graph_lambda <- unname(glam_pair)
     ans$shape <- shape_names
     ans$max_rank <- max_rank
     ans$ncores <- ncores
     ans$column_intercept <- center_col
     ans$row_intercept <- center_row
     if(!is.null(rownames(y)) && is.null(rownames(ans$U)) && nrow(ans$U)==n)
       rownames(ans$U) <- rownames(y)
     if(!is.null(colnames(y)) && is.null(rownames(ans$V)) && nrow(ans$V)==p)
       rownames(ans$V) <- colnames(y)
     class(ans) <- "autoGMF"
     ans
  }
  if(ordered){
    if(!nn_both || family$link!="identity" || intercept || any_center || !is.null(init) || !compiled)
      stop("Ordered fitting requires nonnegative=TRUE, an identity link, no intercept or init, and compiled=TRUE.")
    if(ic=="fgd")stop("Ordered fits support prediction, support or chen_li.")
    if(sparse_u!=sparse_v)stop("Ordered fits use sparse time profiles and spectra together.")
    if(thin)y <- as.matrix(y)
    obs_ord <- !is.na(y)
    if(!any(obs_ord))stop("Matrix y has no observed entries.")
    if(length(trials)!=1L && !identical(dim(trials),dim(y)))
      stop("Use a scalar trial count or a matrix matching y.")
    w_ord <- if(length(trials)==1L) matrix(as.numeric(trials),n,p) else {
      tm <- as.matrix(trials); storage.mode(tm) <- "double"; tm
    }
    if(!is.numeric(w_ord)||any(!is.finite(w_ord[obs_ord]))||any(w_ord[obs_ord]<1|w_ord[obs_ord]!=floor(w_ord[obs_ord])))
      stop("Supply positive integer trial counts.")
    if(has_na) w_ord[!obs_ord] <- 0
    if(length(peak_cutoff)!=1L || !is.finite(peak_cutoff) || peak_cutoff<=0)
      stop("Use a positive peak_cutoff.")
    method <- "fixed"
    count <- family$family %in% c("poisson","quasipoisson")
    if(count && !is.null(bounds))stop("Ordered Poisson fits use their natural mean bounds.")
    if(!count && is.null(offset))
      stop("Supply a fixed nonnegative background via offset for this ordered family.")
    if(is.null(dispersion) && family$family=="quasipoisson"){
      yo <- y[obs_ord]
      unit <- if(any(yo>0))min(yo[yo>0]) else 1
      if(unit>1 && abs(unit-round(unit))>1.e-6 &&
         max(abs(yo/unit-round(yo/unit)))<1.e-6){
        dispersion <- unit; method <- "observed lattice"
      } else stop("Supply dispersion for ordered quasi-counts unless scaled by a verifiable noninteger count unit.")
    }
    # Reuse the response-domain, dispersion and NB2 checks of the general path.
    P <- .model(family,y,w_ord,offset,TRUE,ic,TRUE,FALSE,dispersion,TRUE,
                sweeps,cycles,anchors,tol,bounds,obs=obs_ord)
    if(P$autoNB) stop("Specify the negative-binomial size for ordered data.")
    if(P$autoPhi || (P$id<0L && is.null(dispersion)))
      stop("Supply dispersion for this ordered family.")
    if(!count) {
      if(!is.numeric(offset)||!(length(offset)==1L || identical(dim(offset),dim(y))) ||
         !all(is.finite(offset)) || min(offset)<max(0,P$lo) || max(offset)>P$hi ||
         !isTRUE(P$f$valideta(c(offset))) || !isTRUE(P$f$validmu(c(offset))))
        stop("The ordered background must be a scalar or matching matrix in the mean domain.")
      if(P$id<0L && (!is.finite(P$hi) || !isTRUE(P$f$validmu(c(min(offset),P$hi))) ||
                     !isTRUE(P$f$valideta(c(min(offset),P$hi)))))
        stop("Provide finite, admissible mean bounds for an ordered custom family.")
    }
    price <- if(scope=="global")c(log(c(n,p))*log(log(max(3,sum(w_ord[obs_ord])))),max(n,p)*log(min(n,p))) else NULL
    ans <- .ordered(P$y,P$phi,offset,max_rank,radius,sweeps,rounds,cutoff=peak_cutoff,
                 prices=price,materialize=materialize,ic=ic,scope=scope,alpha=alpha,P=P,ncores=ncores,
                 shape_id=shape_id)
    ans$dispersion_method <- method
    ans$has_na <- has_na
    ans$missing_fraction <- mean(!obs_ord)
    if(P$id==5L){ ans$theta <- P$theta; ans$theta_estimated <- FALSE }
    return(finish(ans,P$f))
  }
  if(!nn && !any_sparse)max_rank <- min(max_rank,n-ncol(dx$Q)-as.integer(center_col),p-ncol(dz$Q)-as.integer(center_row))
  if(is.null(offset))off <- 0 else{
    off <- offset
    if(length(off)!=1 && !identical(dim(off),dim(y)))stop("Offset must be scalar or match y.")
    if(!all(is.finite(off)))stop("Offset must be finite.")
    if(length(off)==1L)off <- as.numeric(off) else off <- as.matrix(off)
  }
  if(thin && (length(off)>1||off!=0))
      stop("Nonzero offsets require a dense response.")
  if(spectral_ok && !nn && !any_sparse && !any_shape && !has_extra_reg && !intercept && is.null(init) && is.null(bounds)){
    if(!has_na){
      stopifnot(all(trials==1))
      use_gpu_svd <- !thin && .use_gpu_gmf(gpu, as.double(n) * p, threshold = 2e6)
      if(use_gpu_svd) on.exit(gmf_gpu_clear_cache_cpp(), add = TRUE)
      if(center_row){
        if(center_col) dx <- .basis(matrix(1,n,1),n)
        dz <- .basis(matrix(1,p,1),p)
        ans <- spectral(y,max_rank,dispersion,ic,materialize,FALSE,FALSE,alpha,dx,dz,off,null_draws,ncores=ncores,use_gpu=use_gpu_svd)
      } else {
        ans <- spectral(y,max_rank,dispersion,ic,materialize,center_col,scale,alpha,dx,dz,off,null_draws,ncores=ncores,use_gpu=use_gpu_svd)
      }
      ans$dispersion_method <- if(is.null(dispersion))"spectral" else "fixed"
      ans$has_na <- FALSE
      ans$missing_fraction <- 0
      ans$backend <- if(use_gpu_svd) "gpu_opencl" else "cpu_openmp"
      return(finish(ans))
    } else if(is.null(blocks)){
      if(thin){ y <- as.matrix(y); storage.mode(y) <- "double"; thin <- FALSE }
      obs_tr <- !is.na(y)
      if(length(trials)==1L) stopifnot(trials==1) else stopifnot(all(trials[obs_tr]==1))
      if(center_row){
        if(center_col) dx <- .basis(matrix(1,n,1),n)
        dz <- .basis(matrix(1,p,1),p)
        ans <- spectral_masked(y,max_rank,dispersion,ic,materialize,FALSE,FALSE,alpha,dx,dz,off,null_draws,ncores=ncores)
      } else {
        ans <- spectral_masked(y,max_rank,dispersion,ic,materialize,center_col,scale,alpha,dx,dz,off,null_draws,ncores=ncores)
      }
      return(finish(ans))
    }
  }
  if(thin){
    if(has_na){
      y <- as.matrix(y); storage.mode(y) <- "double"; thin <- FALSE
    } else stop("For non-SVD fits supply an in-memory dense response matrix.")
  }
  shift_vec <- 0; scale_vec <- 1
  if(scale){
    if(has_na){
      obs_sc <- !is.na(y)
      n_col <- colSums(obs_sc)
      if(center_col){
        shift_vec <- ifelse(n_col>0L, colSums(ifelse(obs_sc,y,0))/pmax(1L,n_col), 0)
        y <- sweep(y,2,shift_vec,"-")
      }
      ssq <- colSums(ifelse(obs_sc,y*y,0))
      sc_raw <- sqrt(ssq/pmax(1,n_col-1))
      active <- is.finite(sc_raw) & sc_raw>0 & n_col>=2L
      scale_vec <- ifelse(active,sc_raw,1)
      y <- sweep(y,2,ifelse(active,1/scale_vec,0),"*")
    } else {
      if(center_col){
        shift_vec <- colMeans(y)
        y <- sweep(y,2,shift_vec,"-")
      }
      ssq <- colSums(y*y)
      sc_raw <- sqrt(ssq/(n-1))
      active <- is.finite(sc_raw) & sc_raw>0
      scale_vec <- ifelse(active,sc_raw,1)
      y <- sweep(y,2,ifelse(active,1/scale_vec,0),"*")
    }
  }
  if(any_center){
    if(nn_both)stop("Row/column centring is defined only when at least one mode is signed.")
    if(isTRUE(intercept))stop("Row/column centring already includes intercepts; omit intercept=TRUE.")
    if(center_col) dx <- .basis(matrix(1,n,1),n)
    if(center_row) dz <- .basis(matrix(1,p,1),p)
    design <- TRUE
    intercept <- FALSE
  }
  mat <- function(x) {
    if(length(x)==1L)return(matrix(as.numeric(x),n,p))
    stopifnot(identical(dim(x),dim(y)));x <- as.matrix(x);storage.mode(x)<-"double";x
  }
  obs <- !is.na(y)
  if(!any(obs))stop("Matrix y has no observed entries.")
  w <- mat(trials)
  off <- mat(if(is.null(offset))0 else offset)
  stopifnot(all(is.finite(w[obs])),all(w[obs]>0),all(w[obs]==floor(w[obs])),all(is.finite(off)))
  if(has_na) w[!obs] <- 0
  if(!intercept && family$link=="identity" && family$family %in% c("poisson","quasipoisson") && nn_both)
      off[off==0] <- 1e-10
  use_gpu_gen <- !any_shape && compiled && .use_gpu_gmf(gpu, as.double(n) * p, threshold = 250000)
  P <- .model(family,y,w,off,nn_mode,ic,sp,intercept,dispersion,compiled,
              sweeps,cycles,anchors,tol,bounds,obs=obs,
              upper_bound=ub_pair,angular=ang_pair,L_u=L_u,L_v=L_v,
              graph_lambda=glam_pair,use_gpu=use_gpu_gen)
  if(isTRUE(P$use_gpu)) {
    if(!(P$id %in% c(0L,1L,2L,3L,5L,6L)) || !(P$f$link %in% c("identity","log","logit"))) {
      P$use_gpu <- FALSE
    } else {
      on.exit(gmf_gpu_clear_cache_cpp(), add = TRUE)
    }
  }
  P$shape_id <- shape_id; P$shape_names <- shape_names; P$any_shape <- any_shape
  if (any_shape && is.null(P$native))
    stop("Shape constraints require compiled = TRUE with a built-in exponential family.")
  P$X <- dx$Q;P$Z <- dz$Q;P$design <- design;P$alpha <- alpha
  P$blocks <- blocks;P$permutations <- permutations;P$ncores <- ncores
  if(P$autoPhi && P$id==2L && all(w[obs]==1)){
    P$autoPhi <- FALSE
    warning("Single Bernoulli observations cannot identify extra-binomial dispersion. Using one.")
  }
  if(P$autoPhi || P$autoNB) P <- .estimate(P,max_rank)
  z <- .coefs(.search(P,max_rank,init),dx,dz)
  z$solver <- if(is.null(P$native))"R Fisher" else if(isTRUE(P$use_gpu))"OpenCL GPU Fisher" else "compiled Fisher"
  z$backend <- if(isTRUE(P$use_gpu)) "gpu_opencl" else "cpu_openmp"
  z$dispersion <- P$phi;z$dispersion_method <- if(P$autoPhi)"pilot Pearson" else "fixed"
  if(P$id==5L){z$theta <- P$theta;z$theta_estimated <- P$autoNB}
  if(P$id==6L){z$tweedie_power <- P$theta}
  z$pilot_rank <- P$pilot_rank
  z$offset <- off; z$constrained <- nn
  z$has_na <- has_na; z$missing_fraction <- mean(!obs)
  if(scale){ z$center <- shift_vec; z$scale <- scale_vec }
  if(materialize){
    if(scale) z$mu <- z$eta <- predict.autoGMF(z,type="link") else
      z$mu <- matrix(P$f$linkinv(c(z$eta)),n,p)
  } else z$eta <- NULL
  finish(z,P$f)
}
# Reconstruct just a slice when a full dense result is unnecessary.
#' Reconstruct an in-sample block or project out-of-sample data
#' @param object A fitted \code{autoGMF} object.
#' @param rows,cols Integer row and column indices for in-sample reconstruction.
#'   \code{NULL} includes all.
#' @param type Report fitted means (\code{"response"}), linear predictors
#'   (\code{"link"}), or latent factor scores (\code{"scores"}, either in-sample
#'   or out-of-sample when \code{newdata} is supplied).
#' @param shrink If TRUE apply spectral shrinkage within the retained
#'   subspace for signed dense prediction fits. The fitted count stays fixed.
#'   General families use a separable approximation to the Fisher metric.
#' @param newdata Optional new observation matrix (\code{n_new x p}, dense or
#'   sparse \code{dgCMatrix}; \code{NA}s permitted) projected onto frozen
#'   loadings \code{object$V} via \code{\link{project}}.
#' @param ... Additional arguments passed to \code{\link{project}} when
#'   \code{newdata} is supplied.
#' @return A dense numeric matrix.
#' @export
#' @example examples/predict.autoGMF.R
predict.autoGMF <- function(object,rows=NULL,cols=NULL,type=c("response","link","scores"),
                               shrink=FALSE,newdata=NULL,...) {
  type <- match.arg(type)
  if(!is.null(newdata)) {
    pr <- project.autoGMF(object, newdata = newdata, ...)
    if(type == "scores") return(pr$U)
    if(type == "link") return(pr$eta)
    return(pr$mu)
  }
  if (isTRUE(object$is_complex)) {
    if (is.null(rows)) rows <- seq_len(nrow(object$U))
    if (is.null(cols)) cols <- seq_len(nrow(object$V))
    if (type == "scores") return(object$U[rows, , drop = FALSE])
    U <- object$U[rows, , drop = FALSE]
    V <- object$V[cols, , drop = FALSE]
    if (shrink && object$k > 0L && !is.null(object$shrunken)) {
      U <- object$shrunken$U[rows, , drop = FALSE]
      V <- object$shrunken$V[cols, , drop = FALSE]
    }
    e <- if (object$k > 0L) U %*% Conj(t(V)) else matrix(0 + 0i, length(rows), length(cols))
    sc <- object[["scale", exact = TRUE]]
    if (length(sc) > 1L) e <- sweep(e, 2L, sc[cols], "*")
    rsh <- object[["row_center", exact = TRUE]]
    if (length(rsh) > 1L) e <- sweep(e, 1L, rsh[rows], "+")
    csh <- object[["center", exact = TRUE]]
    if (length(csh) > 1L) e <- sweep(e, 2L, csh[cols], "+")
    return(e)
  }
  if(is.null(rows))rows <- seq_len(nrow(object$U))
  if(is.null(cols))cols <- seq_len(nrow(object$V))
  if(type == "scores") return(object$U[rows,,drop=FALSE])
  U <- object$U[rows,,drop=FALSE];V <- object$V[cols,,drop=FALSE]
  if(shrink && (isTRUE(object$constrained)||any(object$sparse)||object$criterion!="prediction"))
    stop("Shrinkage requires a signed dense prediction fit.")
  if(shrink && object$k){
    if(is.null(object$shrunken))stop("Shrinkage requires a signed dense prediction fit.")
    U <- object$shrunken$U[rows,,drop=FALSE]
    V <- object$shrunken$V[cols,,drop=FALSE]
  }
  e <- if(inherits(U,"Matrix")) as.matrix(Matrix::tcrossprod(U,V)) else tcrossprod(U,V)
  if(shrink && object$k && object$shrunken$step<1){
    t <- object$shrunken$step
    e <- t*e+(1-t)*tcrossprod(object$U[rows,,drop=FALSE],object$V[cols,,drop=FALSE])
  }
  a <- object$offset
  e <- e+object$a+(if(length(a)==1)a else a[rows,cols,drop=FALSE])
  if(length(object$X))e <- e+tcrossprod(object$X[rows,,drop=FALSE],object$A[cols,,drop=FALSE])
  if(length(object$Z))e <- e+tcrossprod(object$B[rows,,drop=FALSE],object$Z[cols,,drop=FALSE])
  sc <- object[["scale", exact=TRUE]]
  if(length(sc)>1L)e <- sweep(e,2,sc[cols],"*")
  shift <- object[["center", exact=TRUE]]
  if(length(shift)>1L)e <- sweep(e,2,shift[cols],"+")
  if(type=="link")return(e)
  matrix(object$family$linkinv(c(e)),nrow(e),ncol(e))
}

#' Print a fitted generalised matrix factorisation
#' @param x A fitted model to print.
#' @param ... Reserved for S3 compatibility.
#' @return The fit, invisibly.
#' @usage \method{print}{autoGMF}(x, ...)
#' @example examples/print.autoGMF.R
#' @export
print.autoGMF <- function(x,...) {
  fam_lbl <- if (isTRUE(x$is_complex)) paste0("complex ", x$family$family) else x$family$family
  cat("autoGMF  ",fam_lbl," / ",x$family$link,"\n",sep="")
  cat(x$k,"components |",x$criterion,"|",x$solver)
  if(!is.null(x$missing_fraction) && x$missing_fraction>0)
    cat(sprintf(" | %.1f%% missing",100*x$missing_fraction))
  cat("\n")
  cat("Scaled deviance",format(x$loss),"  penalty",format(x$penalty),
      "  criterion",format(x$gic),"\n")
  if(isTRUE(x$cap_reached))cat("Search ceiling reached. Check max_rank.\n")
  invisible(x)
}
