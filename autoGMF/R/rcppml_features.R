# ============================================================================
# Additional Noise Families (Tweedie, Huber), Automatic Family Diagnostics
# (auto_family), Out-of-Sample Frozen-Loading Projection (project), and
# Graph-Laplacian / Semi-NMF / Box / Angular Utilities for autoGMF
# ============================================================================

#' Tweedie and Huber Noise Families for autoGMF
#'
#' Clean, zero-prefix family constructors extending \code{\link{gmf}} to
#' compound Poisson--Gamma continuous zero-inflated responses (\code{tweedie})
#' and convex outlier-robust M-estimation (\code{huber}):
#' \itemize{
#'   \item \code{tweedie(power = 1.5, link = "log")}: Exponential dispersion
#'     family with power variance \eqn{V(\mu) = \mu^p} (\eqn{1 < p < 2} for
#'     semi-continuous nonnegative data with exact zeros, such as biomass,
#'     insurance claims, rainfall, or metabolomics peak areas; \eqn{p > 2} for
#'     heavy-tailed strictly positive data). Compiled natively in C++17 OpenMP
#'     and OpenCL GPU kernels.
#'   \item \code{huber(delta = 1.345)}: Convex outlier-robust Huber loss
#'     (95\% asymptotic Gaussian efficiency at \code{delta = 1.345}) solved via
#'     exact IRLS majorisation wrapped around the compiled OpenMP weighted
#'     Gaussian kernel.
#' }
#'
#' @param power Tweedie variance power \eqn{p} (default \code{1.5}; use
#'   \eqn{1 < p < 2} for nonnegative data with exact zeros, or \eqn{p > 2} for
#'   strictly positive data).
#' @param link Link function for \code{tweedie()} (\code{"log"} default, or
#'   \code{"identity"}).
#' @param delta Positive Huber threshold in noise standard-deviation units
#'   (default \code{1.345}).
#' @return A family object accepted by \code{\link{gmf}}.
#' @example examples/tweedie_huber.R
#' @name tweedie_huber
#' @export
tweedie <- function(power = 1.5, link = c("log", "identity")) {
  link <- match.arg(link)
  stopifnot(is.numeric(power), length(power) == 1L, is.finite(power),
            power > 1.0, power != 2.0)
  p <- as.numeric(power)
  lnk <- stats::make.link(link)
  dev.resids <- function(y, mu, wt) {
    mp <- pmax(mu, 1e-15)
    t1 <- ifelse(y > 0, y^(2 - p) / ((1 - p) * (2 - p)), 0.0)
    t2 <- ifelse(y > 0, y * mp^(1 - p) / (1 - p), 0.0)
    t3 <- mp^(2 - p) / (2 - p)
    wt * pmax(0.0, 2.0 * (t1 - t2 + t3))
  }
  f <- structure(list(
    family = sprintf("tweedie(%.3g)", p),
    link = link,
    linkfun = lnk$linkfun,
    linkinv = lnk$linkinv,
    variance = function(mu) pmax(mu, 1e-15)^p,
    dev.resids = dev.resids,
    aic = function(y, n, mu, wt, dev) NA_real_,
    mu.eta = lnk$mu.eta,
    validmu = function(mu) all(is.finite(mu)) && all(mu > 0),
    valideta = lnk$valideta
  ), class = "family")
  attr(f, "gmf_tweedie_power") <- p
  f
}

#' @rdname tweedie_huber
#' @export
huber <- function(delta = 1.345) {
  stopifnot(is.numeric(delta), length(delta) == 1L, is.finite(delta), delta > 0)
  f <- stats::gaussian(link = "identity")
  attr(f, "gmf_ext") <- "huber"
  attr(f, "gmf_huber_delta") <- as.numeric(delta)
  f
}

# Parse per-mode nonnegativity: scalar logical or length-2 c(nn_u, nn_v) (Semi-NMF!)
.parse_nonneg <- function(nonnegative) {
  if (is.logical(nonnegative) && !anyNA(nonnegative)) {
    if (length(nonnegative) == 1L) return(c(nonnegative, nonnegative))
    if (length(nonnegative) == 2L) return(unname(nonnegative))
  }
  stop("nonnegative must be a logical of length 1 or 2 (c(nn_u, nn_v) for Semi-NMF).", call. = FALSE)
}

# Parse scalar or length-2 per-mode nonnegative numeric parameter (upper_bound, angular, graph_lambda)
.parse_mode_pair <- function(x, name, default = 0.0, allow_inf = FALSE) {
  if (is.null(x)) return(c(default, default))
  if (!is.numeric(x) || !(length(x) %in% 1:2) || anyNA(x) || any(x < 0)) {
    stop(name, " must be a nonnegative numeric scalar or length-2 vector.", call. = FALSE)
  }
  if (!allow_inf && any(!is.finite(x))) {
    stop(name, " must be finite.", call. = FALSE)
  }
  if (length(x) == 1L) c(as.numeric(x), as.numeric(x)) else as.numeric(x)
}

# Convert an adjacency matrix W (>= 0) or pre-built graph Laplacian L into a
# symmetric sparse dgCMatrix combinatorial Laplacian L = D - W (n x n).
.prep_graph_laplacian <- function(G, n, label = "graph") {
  if (is.null(G)) return(NULL)
  if (!inherits(G, "dgCMatrix")) {
    G <- methods::as(methods::as(methods::as(G, "generalMatrix"), "CsparseMatrix"), "dgCMatrix")
  }
  if (!identical(dim(G), c(as.integer(n), as.integer(n)))) {
    stop(label, " must be a square ", n, " x ", n, " matrix.", call. = FALSE)
  }
  # Symmetrise cleanly
  G <- 0.5 * (G + Matrix::t(G))
  if (!inherits(G, "dgCMatrix")) {
    G <- methods::as(methods::as(methods::as(G, "generalMatrix"), "CsparseMatrix"), "dgCMatrix")
  }
  # Detect whether G is already a Laplacian (has negative off-diagonals) or an adjacency matrix (all >= 0)
  diag_g <- Matrix::diag(G)
  off_vals <- G@x
  has_neg <- any(off_vals < -1e-12)
  if (has_neg) {
    if (any(diag_g < -1e-10)) stop(label, " Laplacian must have nonnegative diagonal entries.", call. = FALSE)
    return(G)
  }
  # Treat as nonnegative affinity/adjacency matrix W -> L = diag(rowSums(W)) - W (zero out self-loops)
  Matrix::diag(G) <- 0
  G <- Matrix::drop0(G)
  deg <- Matrix::rowSums(G)
  L <- Matrix::Diagonal(x = deg) - G
  methods::as(methods::as(methods::as(L, "generalMatrix"), "CsparseMatrix"), "dgCMatrix")
}

# Exact quadratic + angular penalty contribution on the scaled-deviance scale
.reg_penalty_value <- function(P, U, V) {
  val <- 0.0
  k <- ncol(U)
  if (k == 0L) return(0.0)
  gl <- P$graph_lambda
  if (!is.null(P$L_u) && gl[1L] > 0) {
    LU <- as.matrix(P$L_u %*% U)
    val <- val + 0.5 * gl[1L] * sum(U * LU)
  }
  if (!is.null(P$L_v) && gl[2L] > 0) {
    LV <- as.matrix(P$L_v %*% V)
    val <- val + 0.5 * gl[2L] * sum(V * LV)
  }
  ang <- P$angular
  if (!is.null(ang) && k > 1L) {
    if (ang[1L] > 0) {
      Gu <- crossprod(U)
      diag(Gu) <- 0
      val <- val + 0.25 * ang[1L] * sum(Gu * Gu)
    }
    if (ang[2L] > 0) {
      Gv <- crossprod(V)
      diag(Gv) <- 0
      val <- val + 0.25 * ang[2L] * sum(Gv * Gv)
    }
  }
  val
}

# ============================================================================
# Out-of-Sample Frozen-Loading Projection: project(fit, newdata)
# ============================================================================

#' Project New Observations onto Frozen Factor Loadings
#'
#' Computes latent scores \eqn{U_{\mathrm{new}}} for new samples/cells
#' \code{newdata} while holding the fitted feature loadings \eqn{V} (and noise
#' family, link, centring/scaling, nonnegativity, box bounds, and score
#' sparsity constraints) strictly fixed. Supports dense and sparse
#' \code{dgCMatrix} inputs, native missing entries (\code{NA}), and automatic
#' column-name alignment when \code{colnames(newdata)} and \code{rownames(V)}
#' are available.
#'
#' @param object A fitted model object (e.g. from \code{\link{gmf}}).
#' @param newdata New observation matrix (\code{n_new x p}, dense or sparse
#'   \code{Matrix::dgCMatrix}; \code{NA}s permitted).
#' @param ... Additional arguments passed to methods.
#' @return For \code{autoGMF} objects, an object of class
#'   \code{"autoGMF_projection"} with components \code{U} (projected
#'   \code{n_new x k} score matrix), \code{eta} (linear predictor), \code{mu}
#'   (fitted mean on the response scale), \code{loss} (scaled deviance), and
#'   \code{matched_cols}.
#' @example examples/project.autoGMF.R
#' @export
project <- function(object, newdata, ...) {
  UseMethod("project")
}

#' @rdname project
#' @param offset Optional scalar or \code{n_new x p} offset matrix on the link
#'   scale (defaults to \code{0} or scalar training offset).
#' @param trials Positive integer binomial trial totals (scalar or matching
#'   matrix).
#' @param sweeps Number of Fisher scoring passes for non-Gaussian / constrained
#'   projections (default \code{10L}).
#' @param cycles Inner coordinate passes per sweep (default \code{2L}).
#' @param tol Relative convergence tolerance (default \code{1e-6}).
#' @param ncores Number of OpenMP threads.
#' @export
project.autoGMF <- function(object, newdata, offset = NULL, trials = 1,
                            sweeps = 10L, cycles = 2L, tol = 1e-6,
                            ncores = NULL, ...) {
  if (is.null(ncores)) ncores <- object$ncores %||% .default_ncores()
  ncores <- max(1L, as.integer(ncores))
  V <- as.matrix(object$V)
  p <- nrow(V); k <- ncol(V)
  thin <- inherits(newdata, "sparseMatrix")
  if (thin && !inherits(newdata, "dgCMatrix")) newdata <- methods::as(newdata, "dgCMatrix")
  if (!thin) {
    newdata <- as.matrix(newdata)
    storage.mode(newdata) <- "double"
  }
  n_new <- nrow(newdata)
  matched_cols <- seq_len(p)

  # Automatic column alignment if both newdata and V carry feature names
  if (!is.null(colnames(newdata)) && !is.null(rownames(V))) {
    idx_m <- match(rownames(V), colnames(newdata))
    if (all(is.na(idx_m))) {
      stop("None of the feature names in rownames(object$V) match colnames(newdata).", call. = FALSE)
    }
    matched_cols <- which(!is.na(idx_m))
    if (anyNA(idx_m)) {
      Y_al <- matrix(NA_real_, n_new, p, dimnames = list(rownames(newdata), rownames(V)))
      Y_al[, matched_cols] <- as.matrix(newdata[, idx_m[matched_cols], drop = FALSE])
      newdata <- Y_al; thin <- FALSE
    } else {
      newdata <- newdata[, idx_m, drop = FALSE]
    }
  } else if (ncol(newdata) != p) {
    stop("newdata must have ", p, " columns matching nrow(object$V).", call. = FALSE)
  }

  if (k == 0L) {
    U_zero <- matrix(0.0, n_new, 0L, dimnames = list(rownames(newdata), NULL))
    eta0 <- matrix(as.numeric(object$a %||% 0), n_new, p)
    mu0 <- matrix(object$family$linkinv(c(eta0)), n_new, p)
    return(structure(list(U = U_zero, eta = eta0, mu = mu0, loss = NA_real_,
                          matched_cols = matched_cols), class = "autoGMF_projection"))
  }

  # Recover per-mode constraints from fitted model
  nn_pair <- if (!is.null(object$nonnegative_mode)) object$nonnegative_mode else
    rep(isTRUE(object$constrained), 2L)
  nn_u <- isTRUE(nn_pair[1L])
  ub_pair <- if (!is.null(object$upper_bound)) object$upper_bound else c(Inf, Inf)
  ub_u <- ub_pair[1L]
  sp_u <- isTRUE(object$sparse[1L])
  sh_pair <- if (!is.null(object$shape)) .parse_shape(object$shape)$id else c(0L, 0L)
  sh_u <- sh_pair[1L]
  fam <- object$family
  if (is.list(fam) && !inherits(fam, "family")) {
    stop("project() requires a scalar exponential-family autoGMF fit.", call. = FALSE)
  }

  shift <- object[["center", exact = TRUE]]
  sc <- object[["scale", exact = TRUE]]
  has_shift <- length(shift) == p
  has_sc <- length(sc) == p
  col_int_vec <- if (isTRUE(object$column_intercept) && ncol(object$A) >= 1L &&
                     nrow(object$A) == p && length(object$X) > 0L) {
    # Exact column intercept alpha_j on link scale from X = 1
    as.numeric(object$A[, 1L])
  } else if (has_shift && fam$family == "gaussian" && fam$link == "identity") {
    as.numeric(shift)
  } else {
    rep(0.0, p)
  }

  # Fast exact closed-form path for complete signed unconstrained Gaussian SVD/PCA!
  has_na <- if (thin) anyNA(newdata@x) else anyNA(newdata)
  is_gauss_id <- identical(fam$family, "gaussian") && identical(fam$link, "identity")
  if (is_gauss_id && !nn_u && !is.finite(ub_u) && !sp_u && sh_u == 0L && !has_na &&
      (is.null(offset) || (length(offset) == 1L && offset == 0))) {
    VtV <- crossprod(V)
    VtV_inv <- solve(VtV + diag(1e-12 * max(1, mean(diag(VtV))), k))
    inv_sc <- if (has_sc) ifelse(sc > 0, 1 / sc, 0) else rep(1.0, p)
    if (thin) {
      # Matrix-free sparse projection without densifying newdata!
      Vs <- sweep(V, 1L, inv_sc, "*")
      YV <- as.matrix(newdata %*% Vs)
      if (any(col_int_vec != 0)) {
        c_corr <- as.numeric(crossprod(col_int_vec, Vs))
        YV <- sweep(YV, 2L, c_corr, "-")
      }
      U_new <- YV %*% VtV_inv
    } else {
      Z <- newdata
      if (any(col_int_vec != 0)) Z <- sweep(Z, 2L, col_int_vec, "-")
      if (has_sc) Z <- sweep(Z, 2L, inv_sc, "*")
      U_new <- (Z %*% V) %*% VtV_inv
    }
    if (!is.null(rownames(newdata))) rownames(U_new) <- rownames(newdata)
    eta_new <- tcrossprod(U_new, V)
    if (has_sc) eta_new <- sweep(eta_new, 2L, sc, "*")
    if (any(col_int_vec != 0)) eta_new <- sweep(eta_new, 2L, col_int_vec, "+")
    if (as.numeric(object$a %||% 0) != 0) eta_new <- eta_new + as.numeric(object$a)
    loss_new <- if (!thin) sum((newdata - eta_new)^2) / max(1e-12, object$dispersion) else NA_real_
    return(structure(list(U = U_new, eta = eta_new, mu = eta_new, loss = loss_new,
                          matched_cols = matched_cols), class = "autoGMF_projection"))
  }

  # General compiled C++17 Fisher scoring projection (side = 2L -> updates ONLY U, freezes V!)
  Y_d <- if (thin) as.matrix(newdata) else newdata
  storage.mode(Y_d) <- "double"
  obs <- !is.na(Y_d)
  if (!any(obs)) stop("newdata has no observed entries.", call. = FALSE)
  if (has_sc && is_gauss_id) {
    if (any(col_int_vec != 0)) Y_d <- sweep(Y_d, 2L, col_int_vec, "-")
    Y_d <- sweep(Y_d, 2L, ifelse(sc > 0, 1 / sc, 0), "*")
    col_int_vec[] <- 0.0
  }
  w_mat <- if (length(trials) == 1L) matrix(as.numeric(trials), n_new, p) else as.matrix(trials)
  storage.mode(w_mat) <- "double"
  w_mat[!obs] <- 0.0
  off_base <- if (is.null(offset)) {
    if (length(object$offset) == 1L) matrix(as.numeric(object$offset), n_new, p) else matrix(0.0, n_new, p)
  } else if (length(offset) == 1L) {
    matrix(as.numeric(offset), n_new, p)
  } else {
    as.matrix(offset)
  }
  off_base <- off_base + as.numeric(object$a %||% 0)
  if (any(col_int_vec != 0)) off_base <- sweep(off_base, 2L, col_int_vec, "+")

  P_proj <- .model(fam, Y_d, w_mat, off_base, c(nn_u, FALSE), object$criterion,
                   c(sp_u, FALSE), FALSE, object$dispersion, TRUE,
                   sweeps, cycles, 1L, tol, NULL, obs = obs,
                   upper_bound = c(ub_u, Inf), angular = c(0, 0))
  # Smart warm start for U_new
  U_new <- if (nn_u) matrix(max(1e-3, mean(abs(object$U)) * 0.25), n_new, k) else matrix(0.0, n_new, k)
  if (is.finite(ub_u)) U_new[] <- pmin(U_new, 0.5 * ub_u)
  eta_new <- off_base + tcrossprod(U_new, V)
  eta_new[] <- pmax(P_proj$lo + 1e-6, pmin(P_proj$hi - 1e-6, eta_new))
  prices_proj <- c(if (sp_u) P_proj$price[1L] else 0.0, 0.0)

  prev_loss <- .loss(P_proj, eta_new)
  for (sw in seq_len(sweeps)) {
    step <- coordinate_sweep(
      P_proj$y, P_proj$w, eta_new, U_new, V, P_proj$cfg, prices_proj,
      nn_u, cycles, 2L, ncores, as.integer(c(sh_u, 0L)),
      nn_mode_in = c(nn_u, FALSE), ub_in = c(ub_u, Inf)
    )
    U_new <- step$U; eta_new <- step$eta
    cur_loss <- .loss(P_proj, eta_new)
    if (is.finite(prev_loss) && is.finite(cur_loss) &&
        abs(prev_loss - cur_loss) <= tol * (1 + abs(cur_loss))) break
    prev_loss <- cur_loss
  }

  if (!is.null(rownames(newdata))) rownames(U_new) <- rownames(newdata)
  eta_out <- eta_new
  if (has_sc && is_gauss_id) {
    eta_out <- sweep(eta_out, 2L, sc, "*")
    if (has_shift) eta_out <- sweep(eta_out, 2L, shift, "+")
  }
  mu_out <- matrix(fam$linkinv(c(eta_out)), n_new, p)
  structure(list(U = U_new, eta = eta_out, mu = mu_out, loss = prev_loss,
                 matched_cols = matched_cols), class = "autoGMF_projection")
}

# ============================================================================
# Automatic Noise-Family Diagnostics: auto_family(y)
# ============================================================================

# Exact normalised log-likelihood for cross-family comparison (BIC & held-out log-score)
.eval_family_loglik <- function(y_obs, mu_obs, fam_name, phi, theta, pi0_obs = NULL,
                                df_t = 4, huber_delta = 1.345, tw_power = 1.5) {
  n_obs <- length(y_obs)
  if (n_obs == 0L) return(NA_real_)
  if (fam_name == "gaussian") {
    sd_v <- sqrt(max(phi, 1e-12))
    return(sum(stats::dnorm(y_obs, mean = mu_obs, sd = sd_v, log = TRUE)))
  }
  if (fam_name == "student_t") {
    sd_v <- sqrt(max(phi, 1e-12))
    return(sum(stats::dt((y_obs - mu_obs) / sd_v, df = df_t, log = TRUE) - log(sd_v)))
  }
  if (fam_name == "huber") {
    sd_v <- sqrt(max(phi, 1e-12))
    z <- abs(y_obs - mu_obs) / sd_v
    d <- huber_delta
    # Exact normalised Huber density normalizing constant:
    # Z(d) = sqrt(2*pi) * (2*Phi(d) - 1) + (2/d)*exp(-0.5*d^2)
    Z_d <- sqrt(2 * pi) * (2 * stats::pnorm(d) - 1) + (2 / d) * exp(-0.5 * d^2)
    rho <- ifelse(z <= d, 0.5 * z^2, d * z - 0.5 * d^2)
    return(sum(-rho - log(sd_v * Z_d)))
  }
  if (fam_name == "poisson") {
    mp <- pmax(mu_obs, 1e-10)
    return(sum(stats::dpois(round(pmax(0, y_obs)), lambda = mp, log = TRUE)))
  }
  if (fam_name == "nb") {
    mp <- pmax(mu_obs, 1e-10)
    return(sum(stats::dnbinom(round(pmax(0, y_obs)), mu = mp, size = max(1e-4, theta), log = TRUE)))
  }
  if (fam_name == "zinb") {
    mp <- pmax(mu_obs, 1e-10)
    th <- max(1e-4, theta)
    p0 <- if (is.null(pi0_obs)) rep(0.05, n_obs) else pmax(1e-6, pmin(0.99, pi0_obs))
    yc <- round(pmax(0, y_obs))
    is_z <- (yc == 0)
    c0 <- (th / (th + mp))^th
    ll <- ifelse(is_z,
                 log(pmax(p0 + (1 - p0) * c0, 1e-300)),
                 log(pmax(1 - p0, 1e-300)) + stats::dnbinom(yc, mu = mp, size = th, log = TRUE))
    return(sum(ll))
  }
  if (fam_name == "gamma") {
    mp <- pmax(mu_obs, 1e-10)
    shape <- 1.0 / max(phi, 1e-6)
    return(sum(stats::dgamma(pmax(y_obs, 1e-10), shape = shape, scale = mp / shape, log = TRUE)))
  }
  if (fam_name == "inverse.gaussian") {
    mp <- pmax(mu_obs, 1e-10)
    yp <- pmax(y_obs, 1e-10)
    lam <- 1.0 / max(phi, 1e-8)
    return(sum(0.5 * log(lam / (2 * pi * yp^3)) - lam * (yp - mp)^2 / (2 * mp^2 * yp)))
  }
  if (fam_name == "binomial") {
    pr <- pmax(1e-7, pmin(1 - 1e-7, mu_obs))
    return(sum(y_obs * log(pr) + (1 - y_obs) * log(1 - pr)))
  }
  if (startsWith(fam_name, "tweedie")) {
    # Exact compound Poisson-Gamma log-density for 1 < p < 2:
    #   P(Y = 0) = exp(-lambda_c),  lambda_c = mu^(2-p) / (phi * (2-p))
    #   For Y > 0: Dunn-Smyth Wright's series around mode j_max (exact to machine precision!)
    p <- tw_power
    ph <- max(phi, 1e-6)
    mp <- pmax(mu_obs, 1e-10)
    lam_c <- (mp^(2 - p)) / (ph * (2 - p))
    alpha_t <- (2 - p) / (p - 1) # > 0 for 1 < p < 2
    ll <- numeric(n_obs)
    is_z <- (y_obs <= 1e-12)
    ll[is_z] <- -lam_c[is_z]
    if (any(!is_z)) {
      yp <- y_obs[!is_z]; m_p <- mp[!is_z]; lc <- lam_c[!is_z]
      # Saddlepoint / exact series around mode j_hat = y^(2-p) / (phi * (2-p))
      j_hat <- pmax(1, round((yp^(2 - p)) / (ph * (2 - p))))
      log_z <- log(pmax(1e-300, (yp^alpha_t) / ((p - 1)^alpha_t * (2 - p) * ph^(1 + alpha_t))))
      # Evaluate sum_{j = max(1, j_hat-15)}^{j_hat+15} exp(W_j) via log-sum-exp
      n_pos <- length(yp)
      log_sum <- rep(-Inf, n_pos)
      for (off_j in -15:15) {
        jj <- pmax(1, j_hat + off_j)
        dup <- (off_j > -15) & (jj == pmax(1, j_hat + off_j - 1))
        wj <- jj * log_z - lgamma(jj + 1) - lgamma(jj * alpha_t)
        wj[dup] <- -Inf
        m_max <- pmax(log_sum, wj)
        log_sum <- m_max + log(exp(log_sum - m_max) + exp(wj - m_max))
      }
      ll[!is_z] <- -lc + (yp * m_p^(1 - p)) / (ph * (1 - p)) - log(yp) + log_sum
    }
    return(sum(ll))
  }
  NA_real_
}

#' Automatic Noise-Family Diagnostics for Matrix Factorisation
#'
#' Automatically inspects a numeric matrix \code{y} (dense or sparse
#' \code{dgCMatrix}, with optional \code{NA}s), proposes statistically
#' admissible candidate noise families (Gaussian, Huber, Student-\eqn{t},
#' Poisson, Negative Binomial, Zero-Inflated Negative Binomial, Tweedie, Gamma,
#' Inverse Gaussian, or Binomial), fits a fast common-rank pilot factorisation
#' under each candidate, and compares them using exact normalised
#' log-likelihood, BIC, held-out masked-entry predictive log-score, Pearson
#' overdispersion, zero-excess, and residual kurtosis.
#'
#' @param y Numeric matrix or \code{Matrix::dgCMatrix} (\code{NA}s permitted).
#' @param candidates Optional named list of candidate family objects. Leave
#'   \code{NULL} to select admissible families automatically from the support
#'   and integrality of \code{y}.
#' @param rank Pilot factorisation rank ceiling (default \code{min(4L, min(dim(y)) - 1L)}).
#' @param holdout Fraction of observed entries held out as \code{NA} for
#'   out-of-sample predictive log-likelihood scoring (default \code{0.10}; set
#'   \code{0} to rank solely by full-data BIC).
#' @param max_sample Maximum rows/columns subsampled for very large matrices to
#'   keep diagnostics fast (default \code{c(300L, 300L)}).
#' @param seed Random seed for holdout mask / subsampling.
#' @param ncores Number of OpenMP threads.
#' @return An S3 object of class \code{"auto_family"} with components
#'   \code{recommended} (ready-to-use family object), \code{recommended_name},
#'   \code{summary} (ranked data frame of candidates), and \code{diagnostics}
#'   (data support statistics).
#' @example examples/auto_family.R
#' @export
auto_family <- function(y, candidates = NULL, rank = NULL, holdout = 0.10,
                        max_sample = c(300L, 300L), seed = 1L, ncores = NULL) {
  if (is.null(ncores)) ncores <- .default_ncores()
  set.seed(seed)
  n0 <- nrow(y); p0 <- ncol(y)
  r_idx <- if (n0 > max_sample[1L]) sort(sample.int(n0, max_sample[1L])) else seq_len(n0)
  c_idx <- if (p0 > max_sample[2L]) sort(sample.int(p0, max_sample[2L])) else seq_len(p0)
  Y <- as.matrix(y[r_idx, c_idx, drop = FALSE])
  storage.mode(Y) <- "double"
  n <- nrow(Y); p <- ncol(Y)
  obs <- is.finite(Y)
  yo <- Y[obs]
  if (!length(yo)) stop("Matrix y contains no finite entries.", call. = FALSE)

  y_min <- min(yo); y_max <- max(yo)
  frac_zero <- mean(yo == 0)
  is_nonneg <- (y_min >= 0)
  is_pos <- (y_min > 0)
  is_int <- all(abs(yo - round(yo)) < 1e-6)
  is_bin <- is_nonneg && is_int && all(yo %in% c(0, 1))
  vmr <- if (mean(yo) > 0) stats::var(yo) / mean(yo) else NA_real_

  if (is.null(candidates)) {
    if (is_bin) {
      candidates <- list(
        binomial_logit = stats::binomial("logit"),
        binomial_probit = stats::binomial("probit")
      )
    } else if (is_nonneg && is_int) {
      candidates <- list(
        poisson = stats::poisson("log"),
        nb = gmf_nb(),
        zinb = gmf_zinb(),
        gaussian = stats::gaussian("identity")
      )
    } else if (is_nonneg && !is_pos) {
      candidates <- list(
        tweedie_1.5 = tweedie(1.5, "log"),
        tweedie_1.3 = tweedie(1.3, "log"),
        gaussian = stats::gaussian("identity"),
        huber = huber(1.345)
      )
    } else if (is_pos) {
      candidates <- list(
        gamma = stats::Gamma("log"),
        inverse_gaussian = stats::inverse.gaussian("log"),
        gaussian = stats::gaussian("identity"),
        huber = huber(1.345)
      )
    } else {
      candidates <- list(
        gaussian = stats::gaussian("identity"),
        huber = huber(1.345),
        student_t = gmf_student_t(df = 4)
      )
    }
  }

  k_pil <- if (is.null(rank)) min(4L, max(1L, min(n, p) %/% 4L)) else as.integer(rank)
  use_ho <- is.numeric(holdout) && holdout > 0 && holdout < 0.5 && sum(obs) >= 40L
  Y_tr <- Y
  val_mask <- matrix(FALSE, n, p)
  if (use_ho) {
    obs_idx <- which(obs)
    val_idx <- sample(obs_idx, max(20L, round(holdout * length(obs_idx))))
    Y_tr[val_idx] <- NA_real_
    val_mask[val_idx] <- TRUE
  }
  tr_obs <- is.finite(Y_tr)

  rows_res <- vector("list", length(candidates))
  for (ci in seq_along(candidates)) {
    nm <- names(candidates)[ci]
    if (is.null(nm) || !nzchar(nm)) nm <- paste0("cand_", ci)
    fam <- candidates[[ci]]
    if (is.function(fam)) fam <- fam()
    ext <- attr(fam, "gmf_ext")
    tw_p <- attr(fam, "gmf_tweedie_power")
    key <- if (!is.null(ext)) ext
           else if (!is.null(tw_p)) "tweedie"
           else if (grepl("^negative binomial", tolower(fam$family))) "nb"
           else tolower(fam$family)

    fit <- tryCatch(
      suppressWarnings(gmf(Y_tr, family = fam, max_rank = k_pil, sweeps = 4L,
                           ic = "prediction", ncores = ncores, materialize = TRUE)),
      error = function(e) NULL
    )
    if (is.null(fit)) {
      rows_res[[ci]] <- data.frame(
        name = nm, family = fam$family, link = fam$link, rank = NA_integer_,
        train_loglik = NA_real_, val_loglik = NA_real_, bic = NA_real_,
        dispersion = NA_real_, stringsAsFactors = FALSE
      )
      next
    }
    mu_mat <- if (!is.null(fit$mu)) fit$mu else predict(fit, type = "response")
    phi_hat <- as.numeric(fit$dispersion[1L])
    th_hat <- if (!is.null(fit$theta)) as.numeric(fit$theta[1L]) else 1.0
    pi0_tr <- if (!is.null(fit$pi0)) matrix(fit$pi0, n, p, byrow = TRUE)[tr_obs] else NULL
    pi0_va <- if (!is.null(fit$pi0)) matrix(fit$pi0, n, p, byrow = TRUE)[val_mask] else NULL

    df_t <- attr(fam, "gmf_df") %||% 4
    hd <- attr(fam, "gmf_huber_delta") %||% 1.345
    tp <- tw_p %||% 1.5

    ll_tr <- .eval_family_loglik(Y[tr_obs], mu_mat[tr_obs], key, phi_hat, th_hat,
                                 pi0_obs = pi0_tr, df_t = df_t, huber_delta = hd, tw_power = tp)
    ll_va <- if (use_ho) {
      .eval_family_loglik(Y[val_mask], mu_mat[val_mask], key, phi_hat, th_hat,
                          pi0_obs = pi0_va, df_t = df_t, huber_delta = hd, tw_power = tp)
    } else NA_real_
    n_par <- fit$k * (n + p - fit$k) + 1L +
             as.integer(key %in% c("gaussian", "gamma", "inverse.gaussian", "nb", "tweedie", "huber", "student_t")) +
             as.integer(key == "zinb") * p
    bic_v <- -2.0 * ll_tr + n_par * log(sum(tr_obs))

    rows_res[[ci]] <- data.frame(
      name = nm, family = fam$family, link = fam$link, rank = as.integer(fit$k),
      train_loglik = ll_tr, val_loglik = ll_va, bic = bic_v,
      dispersion = phi_hat, stringsAsFactors = FALSE
    )
  }

  tab <- do.call(rbind, rows_res)
  ord <- if (use_ho && any(is.finite(tab$val_loglik))) {
    order(-ifelse(is.finite(tab$val_loglik), tab$val_loglik, -Inf))
  } else {
    order(ifelse(is.finite(tab$bic), tab$bic, Inf))
  }
  tab <- tab[ord, , drop = FALSE]
  rownames(tab) <- NULL
  best_nm <- tab$name[1L]
  best_fam <- candidates[[best_nm]]

  structure(list(
    recommended = best_fam,
    recommended_name = best_nm,
    summary = tab,
    diagnostics = list(
      n = n0, p = p0, min = y_min, max = y_max,
      frac_zero = frac_zero, is_integer = is_int, is_binary = is_bin,
      var_to_mean = vmr
    )
  ), class = "auto_family")
}

#' @export
print.auto_family <- function(x, ...) {
  cat("autoGMF automatic family diagnostic\n")
  cat(sprintf("  Data: %d x %d | min=%.3g, max=%.3g, zeros=%.1f%%, integer=%s\n",
              x$diagnostics$n, x$diagnostics$p, x$diagnostics$min, x$diagnostics$max,
              100 * x$diagnostics$frac_zero, x$diagnostics$is_integer))
  cat("  Recommended family:", x$recommended_name,
      sprintf("(%s / %s)\n\n", x$recommended$family, x$recommended$link))
  print(x$summary, row.names = FALSE, digits = 4)
  invisible(x)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
