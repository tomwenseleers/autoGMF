#' Extended GLRM and Harmonised Noise Families for autoGMF
#'
#' Family constructors extending \code{\link{gmf}} across the full Udell et al.
#' (2016) Generalized Low Rank Model spectrum and harmonising noise families
#' across the \pkg{auto}-suite:
#' \itemize{
#'   \item \code{gmf_zip()}: Zero-Inflated Poisson (exact structural-zero EM
#'     wrapped around the compiled OpenMP weighted Poisson kernel).
#'   \item \code{gmf_zinb()}: Zero-Inflated Negative Binomial (fixed or
#'     automatically estimated \eqn{\theta}; ideal for single-cell RNA-seq).
#'   \item \code{gmf_dm()}: Overdispersed Dirichlet-Multinomial compositional
#'     factorisation via exact Chinese-Restaurant-Table (CRT) Poisson
#'     Majorisation--Minimisation without pseudocounts.
#'   \item \code{gmf_student_t()}: Outlier-robust Student-\eqn{t} PCA and
#'     matrix completion via exact scale-mixture EM.
#'   \item \code{gmf_tobit()}: Left-censored Gaussian factorisation for
#'     limit-of-detection (LOD) proteomics and metabolomics assays via exact
#'     inverse-Mills-ratio EM.
#'   \item \code{gmf_ordinal()}: Cumulative-logit (proportional-odds) ordinal
#'     matrix factorisation.
#' }
#' Any combination of standard GLM and extended families can also be supplied as
#' a length-\code{ncol(y)} \code{list()} to \code{\link{gmf}} for mixed-type
#' data table factorisation with native missing values (\code{NA}).
#'
#' @param theta Positive NB2 size parameter for \code{gmf_zinb()}, or
#'   \code{NULL} to estimate automatically.
#' @param link Link function (default \code{"log"}).
#' @param df Student-\eqn{t} degrees of freedom \eqn{\nu > 1.5} (default \code{4}).
#' @param lod Left-censoring limit of detection for \code{gmf_tobit()}
#'   (\code{NULL} uses column minimum).
#' @param levels Optional integer number of ordinal levels.
#' @return A tagged family object accepted by \code{\link{gmf}}.
#' @examples
#' set.seed(1)
#' n <- 50; p <- 24
#' U <- matrix(rnorm(n * 2), n, 2); V <- matrix(rnorm(p * 2), p, 2)
#' eta <- tcrossprod(U, V)
#'
#' # 1. Zero-Inflated NB2 (scRNA-seq dropout) & Zero-Inflated Poisson
#' Y_zinb <- matrix(rnbinom(n * p, mu = exp(1 + 0.5 * eta), size = 3), n, p)
#' Y_zinb[runif(n * p) < 0.35] <- 0
#' fit_zinb <- gmf(Y_zinb, family = gmf_zinb(), max_rank = 3, ncores = 1)
#' c(rank = fit_zinb$k, mean_pi0 = round(mean(fit_zinb$pi0), 2))
#'
#' Y_zip <- matrix(rpois(n * p, exp(1 + 0.5 * eta)), n, p)
#' Y_zip[runif(n * p) < 0.30] <- 0
#' gmf(Y_zip, family = gmf_zip(), max_rank = 3, ncores = 1)$k
#'
#' # 2. Overdispersed Dirichlet-Multinomial (pseudocount-free microbiome)
#' A <- exp(0.6 + 0.5 * eta)
#' Y_dm <- t(apply(A, 1, function(a) { g <- rgamma(p, a, 1); rmultinom(1, 300, g / sum(g)) }))
#' fit_dm <- gmf(Y_dm, family = gmf_dm(), max_rank = 3, ncores = 1)
#' c(dm_rank = fit_dm$k, max_rowsum_err = max(abs(rowSums(fit_dm$mu) - 1)))
#'
#' # 3. Outlier-robust Student-t & Left-censored Tobit (LOD = 0)
#' Y_out <- 1.5 * eta + matrix(rnorm(n * p, sd = 0.4), n, p)
#' Y_out[sample.int(n * p, 35)] <- Y_out[sample.int(n * p, 35)] + 25
#' gmf(Y_out, family = gmf_student_t(df = 4), max_rank = 3, ncores = 1)$k
#'
#' Y_tob <- pmax(1.2 + eta + matrix(rnorm(n * p, sd = 0.4), n, p), 0)
#' gmf(Y_tob, family = gmf_tobit(lod = 0), max_rank = 3, ncores = 1)$k
#'
#' # 4. Mixed-type table (Gaussian + Poisson + Binomial + Ordinal + NA)
#' df_mix <- data.frame(
#'   g1 = 1 + eta[, 1] + rnorm(n, sd = 0.4), g2 = eta[, 2] + rnorm(n, sd = 0.4),
#'   p1 = rpois(n, exp(1 + 0.5 * eta[, 3])),  b1 = rbinom(n, 1, plogis(eta[, 4])),
#'   o1 = as.integer(cut(eta[, 5] + rnorm(n, sd = 0.4), c(-Inf, -1, 0, 1, Inf)))
#' )
#' df_mix$g1[1:5] <- NA
#' fams <- list(gaussian(), gaussian(), poisson(), binomial(), gmf_ordinal())
#' gmf(df_mix, family = fams, max_rank = 3, ncores = 1)$k
#'
#' # 5. Simplex / Topic NMF and Archetypal Analysis
#' W_s <- matrix(rexp(n * 2), n, 2); W_s <- W_s / rowSums(W_s)
#' Y_s <- tcrossprod(W_s, matrix(runif(p * 2, 1, 8), p, 2)) + matrix(rnorm(n * p, sd = 0.2), n, p)
#' fit_arch <- gmf(Y_s, archetypal = TRUE, max_rank = 3, ncores = 1)
#' max(abs(rowSums(fit_arch$U) - 1))
#' @name gmf_extended_families
#' @export
gmf_zip <- function(link = "log") {
  f <- stats::poisson(link = link)
  attr(f, "gmf_ext") <- "zip"
  f
}

#' @rdname gmf_extended_families
#' @export
gmf_zinb <- function(theta = NULL, link = "log") {
  if (!is.null(theta)) stopifnot(is.numeric(theta), length(theta) == 1L, is.finite(theta), theta > 0)
  f <- gmf_nb(theta = theta, link = link)
  attr(f, "gmf_ext") <- "zinb"
  attr(f, "gmf_auto") <- is.null(theta)
  attr(f, "gmf_theta") <- if (is.null(theta)) 2 else as.numeric(theta)
  f
}

#' @rdname gmf_extended_families
#' @export
gmf_dm <- function() {
  f <- stats::poisson(link = "log")
  attr(f, "gmf_ext") <- "dm"
  f
}

#' @rdname gmf_extended_families
#' @export
gmf_student_t <- function(df = 4) {
  stopifnot(is.numeric(df), length(df) == 1L, is.finite(df), df > 1.5)
  f <- stats::gaussian(link = "identity")
  attr(f, "gmf_ext") <- "student_t"
  attr(f, "gmf_df") <- as.numeric(df)
  f
}

#' @rdname gmf_extended_families
#' @export
gmf_tobit <- function(lod = NULL) {
  if (!is.null(lod)) stopifnot(is.numeric(lod), length(lod) == 1L, is.finite(lod))
  f <- stats::gaussian(link = "identity")
  attr(f, "gmf_ext") <- "tobit"
  attr(f, "gmf_lod") <- lod
  f
}

#' @rdname gmf_extended_families
#' @export
gmf_ordinal <- function(levels = NULL) {
  f <- stats::binomial(link = "logit")
  attr(f, "gmf_ext") <- "ordinal"
  attr(f, "gmf_levels") <- levels
  f
}

# Exact Euclidean projection of each row of U onto the probability simplex {u >= 0, sum(u) = 1}
.proj_simplex_rows <- function(U) {
  k <- ncol(U)
  if (k == 0L) return(U)
  if (k == 1L) return(matrix(1.0, nrow(U), 1L))
  out <- U
  for (i in seq_len(nrow(U))) {
    v <- as.numeric(U[i, ])
    u <- sort(v, decreasing = TRUE)
    cssv <- cumsum(u) - 1.0
    ind <- seq_len(k)
    cond <- u - cssv / ind > 0
    rho <- max(which(cond))
    theta <- cssv[rho] / rho
    out[i, ] <- pmax(0.0, v - theta)
  }
  out
}

# Exact inverse Mills ratio phi(z) / Phi(z)
.gmf_inv_mills <- function(z) {
  out <- numeric(length(z))
  deep <- z <= -6
  if (any(!deep)) {
    zd <- z[!deep]
    out[!deep] <- stats::dnorm(zd) / pmax(1e-300, stats::pnorm(zd))
  }
  if (any(deep)) {
    zd <- z[deep]
    iz <- 1 / zd
    out[deep] <- -zd - iz + 2 * iz^3
  }
  out
}

# Automatic rank threshold on the scaled deviance / 2*loglik scale
.ext_rank_price <- function(n, p, ic, alpha) {
  if (ic == "chen_li") return(max(n, p) * log(max(2, min(n, p))))
  if (ic == "support") return((sqrt(n) + sqrt(p) + sqrt(2 * log(1 / alpha)))^2)
  # prediction / fgd: Gavish-Donoho / Birge-Massart
  (sqrt(n) + sqrt(p))^2 * 1.15
}

# Main unified dispatcher for extended GLRM families, mixed-type tables, entrywise weights,
# simplex/topic NMF, and archetypal analysis
.gmf_extended <- function(y, family, nonnegative = FALSE, sparse = FALSE,
                          max_rank = NULL, intercept = NULL, offset = NULL,
                          trials = 1, dispersion = NULL, ic = "prediction",
                          X = NULL, Z = NULL, alpha = 0.05, sweeps = 8L,
                          cycles = 2L, tol = 1e-6, column_intercept = FALSE,
                          row_intercept = FALSE, center = NULL, scale = FALSE,
                          weights = NULL, simplex = FALSE, archetypal = FALSE,
                          ncores = 1L, shape_id = c(0L, 0L), shape_names = c("none", "none")) {
  is_df <- is.data.frame(y)
  is_mixed <- is.list(family) && !inherits(family, "family")
  if (is_df) {
    n <- nrow(y); p <- ncol(y)
    Y <- matrix(NA_real_, n, p, dimnames = list(rownames(y), colnames(y)))
    auto_fams <- vector("list", p)
    for (j in seq_len(p)) {
      v <- y[[j]]
      if (is.ordered(v)) {
        auto_fams[[j]] <- gmf_ordinal(nlevels(v)); Y[, j] <- as.numeric(v)
      } else if (is.factor(v) || is.character(v)) {
        vf <- as.factor(v); auto_fams[[j]] <- stats::binomial(); Y[, j] <- as.numeric(vf) - 1
      } else if (is.logical(v)) {
        auto_fams[[j]] <- stats::binomial(); Y[, j] <- as.numeric(v)
      } else {
        Y[, j] <- as.numeric(v); auto_fams[[j]] <- stats::gaussian()
      }
    }
    if (!is_mixed) { family <- auto_fams; is_mixed <- TRUE }
  } else {
    Y <- as.matrix(y); storage.mode(Y) <- "double"
    n <- nrow(Y); p <- ncol(Y)
  }
  obs <- is.finite(Y)
  has_na <- !all(obs)
  if (!is.null(center)) {
    cen <- .parse_center(center); column_intercept <- cen[1L]; row_intercept <- cen[2L]
  }
  if (is.null(max_rank)) max_rank <- min(12L, max(1L, min(n, p) - 1L))
  max_rank <- min(as.integer(max_rank), min(n, p))

  # Entrywise observation weights matrix W_base
  W_base <- matrix(1.0, n, p)
  if (!is.null(weights)) {
    if (is.matrix(weights)) W_base <- weights
    else if (length(weights) == n) W_base <- matrix(as.numeric(weights), n, p)
    else if (length(weights) == p) W_base <- matrix(as.numeric(weights), n, p, byrow = TRUE)
    else W_base <- matrix(as.numeric(weights[1L]), n, p)
    storage.mode(W_base) <- "double"
  }
  if (length(trials) > 1L || trials != 1) {
    W_base <- W_base * (if (is.matrix(trials)) trials else as.numeric(trials))
  }
  W_base[!obs] <- 0.0

  off_mat <- if (is.null(offset)) matrix(0.0, n, p) else if (is.matrix(offset)) offset else matrix(as.numeric(offset), n, p)
  storage.mode(off_mat) <- "double"

  ext_type <- if (is_mixed) "mixed" else attr(family, "gmf_ext")
  if (is.null(ext_type)) ext_type <- "standard"
  if (is.null(ncores)) ncores <- .default_ncores()

  # Helper to wrap into standard autoGMF S3 object
  make_fit <- function(U, V, eta, mu, loss, pen, phi, f_out, extra = list()) {
    k <- ncol(U)
    if (!is.null(rownames(Y)) && nrow(U) == n) rownames(U) <- rownames(Y)
    if (!is.null(colnames(Y)) && nrow(V) == p) rownames(V) <- colnames(Y)
    out <- c(list(
      k = as.integer(k), U = U, V = V, eta = eta, mu = mu,
      loss = loss, penalty = pen, gic = loss + pen,
      dispersion = phi, family = f_out, criterion = ic, alpha = alpha,
      offset = if (is.null(offset)) 0 else offset,
      trials = trials, sparse = unname(.parse_sparse(sparse)),
      max_rank = max_rank, ncores = ncores,
      column_intercept = column_intercept, row_intercept = row_intercept,
      has_na = has_na, missing_fraction = mean(!obs),
      a = 0, A = matrix(0, p, 0), B = matrix(0, n, 0),
      X = matrix(0, n, 0), Z = matrix(0, p, 0),
      cap_reached = (k >= max_rank)
    ), extra)
    class(out) <- "autoGMF"
    out
  }

  # -------------------------------------------------------------------------
  # 1. SIMPLEX / TOPIC NMF & ARCHETYPAL ANALYSIS (Udell et al. GLRM)
  # -------------------------------------------------------------------------
  if (isTRUE(simplex) || isTRUE(archetypal)) {
    Y0 <- ifelse(obs, Y, 0.0)
    is_pois <- inherits(family, "family") && family$family == "poisson"
    if (is_pois) Y0 <- pmax(Y0, 0.0)
    col_means <- colSums(Y0 * W_base) / pmax(1e-12, colSums(W_base))
    # Pilot dispersion for Gaussian
    phi_use <- if (!is.null(dispersion)) as.numeric(dispersion) else if (is_pois) 1.0 else {
      sv <- svd(sweep(Y0, 2, col_means, "-"), nu = 0, nv = 0)$d
      max(1e-6, stats::median(sv)^2 / max(n, p))
    }
    price_k <- .ext_rank_price(n, p, ic, alpha) * (if (isTRUE(archetypal)) 0.5 else 0.7)

    best_obj <- Inf; best_fit <- NULL
    Y_ref <- Y0
    if (has_na) for (j in seq_len(p)) Y_ref[!obs[, j], j] <- col_means[j]

    for (k_cand in seq_len(min(max_rank, min(n, p)))) {
      # Seed U on simplex via k-means++ style farthest points
      set.seed(101L + k_cand)
      idx_seed <- integer(k_cand)
      idx_seed[1L] <- which.max(rowSums(Y_ref^2))
      if (k_cand > 1L) {
        d2 <- rowSums(sweep(Y_ref, 2, Y_ref[idx_seed[1L], ], "-")^2)
        for (q in 2L:k_cand) {
          idx_seed[q] <- which.max(d2)
          d2 <- pmin(d2, rowSums(sweep(Y_ref, 2, Y_ref[idx_seed[q], ], "-")^2))
        }
      }
      W_arch <- matrix(0.0, k_cand, n)
      for (q in seq_len(k_cand)) W_arch[q, idx_seed[q]] <- 1.0
      V <- t(W_arch %*% Y_ref) # p x k_cand (each archetype is a column of V)
      if (is_pois) V <- pmax(V, 1e-4)
      U <- matrix(1 / k_cand, n, k_cand)

      for (it in seq_len(max(25L, 5L * sweeps))) {
        # Update U rows on simplex (projected gradient / multiplicative for Poisson)
        if (is_pois) {
          mu_cur <- pmax(U %*% t(V), 1e-8)
          U <- U * ((W_base * Y0 / mu_cur) %*% V) / pmax(W_base %*% V, 1e-12)
          U <- U / pmax(rowSums(U), 1e-12)
        } else {
          VtV <- crossprod(V)
          L_u <- max(1e-8, max(eigen(VtV, symmetric = TRUE, only.values = TRUE)$values))
          R <- W_base * (U %*% t(V) - Y0)
          U <- .proj_simplex_rows(U - (R %*% V) / L_u)
        }
        # Update V (either archetypal convex hull W_arch %*% Y_ref or free/nonnegative V)
        if (isTRUE(archetypal)) {
          # Update W_arch (k x n, rows on n-simplex) so V = t(W_arch %*% Y_ref)
          UtU <- crossprod(U)
          G_v <- crossprod(U, W_base * (U %*% t(V) - Y0)) # k x p
          G_w <- G_v %*% t(Y_ref) # k x n
          step_w <- 0.5 / max(1e-6, norm(G_w, "F") + norm(UtU, "F") * norm(Y_ref, "F"))
          W_arch <- .proj_simplex_rows(W_arch - step_w * G_w)
          V <- t(W_arch %*% Y_ref)
          if (is_pois) V <- pmax(V, 1e-4)
        } else if (is_pois) {
          mu_cur <- pmax(U %*% t(V), 1e-8)
          V <- V * (crossprod(W_base * Y0 / mu_cur, U) / pmax(crossprod(W_base, U), 1e-12))
          V <- pmax(V, 1e-8)
        } else {
          UtU <- crossprod(U) + diag(1e-8, k_cand)
          if (isTRUE(nonnegative)) {
            L_v <- max(1e-8, max(eigen(UtU, symmetric = TRUE, only.values = TRUE)$values))
            R <- W_base * (U %*% t(V) - Y0)
            V <- pmax(V - crossprod(R, U) / L_v, 0.0)
          } else {
            for (j in seq_len(p)) {
              wj <- W_base[, j]
              H <- crossprod(U, U * wj) + diag(1e-8, k_cand)
              V[j, ] <- solve(H, crossprod(U, wj * Y0[, j]))
            }
          }
        }
      }
      mu_hat <- U %*% t(V)
      loss_k <- if (is_pois) {
        mu_hat <- pmax(mu_hat, 1e-10)
        sum(W_base * ifelse(obs, 2 * (ifelse(Y0 > 0, Y0 * log(Y0 / mu_hat), 0) - (Y0 - mu_hat)), 0)) / phi_use
      } else {
        sum(W_base * ifelse(obs, (Y0 - mu_hat)^2, 0)) / phi_use
      }
      pen_k <- k_cand * price_k
      if (loss_k + pen_k < best_obj) {
        best_obj <- loss_k + pen_k
        best_fit <- make_fit(U, V, mu_hat, mu_hat, loss_k, pen_k, phi_use, family,
                             extra = list(simplex = isTRUE(simplex), archetypal = isTRUE(archetypal),
                                          archetype_weights = if (isTRUE(archetypal)) W_arch else NULL))
      } else if (k_cand >= 2L && (loss_k + pen_k > best_obj + 0.5 * price_k)) {
        break
      }
    }
    return(best_fit)
  }

  # -------------------------------------------------------------------------
  # 2. ZERO-INFLATED POISSON (ZIP) & ZERO-INFLATED NEGATIVE BINOMIAL (ZINB)
  # Exact structural-zero EM wrapping compiled OpenMP weighted coordinate_sweep!
  # -------------------------------------------------------------------------
  if (ext_type %in% c("zip", "zinb")) {
    Y0 <- ifelse(obs, pmax(Y, 0.0), 0.0)
    is_zero <- obs & (Y0 <= 1e-12)
    is_zinb <- (ext_type == "zinb")
    theta <- if (!is_zinb) Inf else if (!is.null(attr(family, "gmf_theta"))) attr(family, "gmf_theta") else 3.0
    auto_th <- is_zinb && isTRUE(attr(family, "gmf_auto"))
    # Initialise column intercepts + dropout probabilities pi0_j
    col_pos_mean <- apply(Y0, 2L, function(v) { vp <- v[v > 0]; if (length(vp)) mean(vp) else 0.5 })
    alpha_col <- log(pmax(1e-3, col_pos_mean))
    pi0 <- pmax(0.01, pmin(0.85, colMeans(is_zero) - exp(-col_pos_mean)))
    cfg_id <- if (is_zinb) 5L else 1L
    cfg <- c(cfg_id, 1L, if (is_zinb) theta else 1.0, -20.0, 20.0, 1.0)
    price_k <- .ext_rank_price(n, p, ic, alpha)

    # Exact marginal ZIP/ZINB -2 * log-likelihood
    eval_zi_nll2 <- function(eta_m, pi0_v, th) {
      mu_m <- exp(pmax(pmin(eta_m, 20), -20))
      p0_mat <- matrix(pi0_v, n, p, byrow = TRUE)
      log_c0 <- if (is_zinb) th * log(th / (th + mu_m)) else -mu_m
      ll_z <- log(pmax(p0_mat + (1 - p0_mat) * exp(log_c0), 1e-15))
      ll_p <- if (is_zinb) {
        log(pmax(1 - p0_mat, 1e-15)) + lgamma(Y0 + th) - lgamma(th) - lgamma(Y0 + 1) +
          log_c0 + Y0 * log(pmax(mu_m / (th + mu_m), 1e-15))
      } else {
        log(pmax(1 - p0_mat, 1e-15)) + Y0 * log(pmax(mu_m, 1e-15)) - mu_m - lgamma(Y0 + 1)
      }
      -2.0 * sum(W_base * ifelse(is_zero, ll_z, ifelse(obs, ll_p, 0.0)))
    }

    # Build stagewise ranks k = 0..max_rank with exact EM updates
    eta_base <- off_mat + matrix(alpha_col, n, p, byrow = TRUE)
    best_fit <- make_fit(matrix(0, n, 0), matrix(0, p, 0), eta_base, exp(eta_base),
                         eval_zi_nll2(eta_base, pi0, theta), 0, 1.0, family,
                         extra = list(pi0 = pi0, theta = if (is_zinb) theta else NULL))
    U <- matrix(0, n, 0); V <- matrix(0, p, 0); eta <- eta_base

    for (k_cand in seq_len(max_rank)) {
      # E-step structural zero posterior tau
      mu_c <- exp(pmax(pmin(eta, 20), -20))
      p0_m <- matrix(pi0, n, p, byrow = TRUE)
      p_c0 <- if (is_zinb) (theta / (theta + mu_c))^theta else exp(-mu_c)
      tau <- ifelse(is_zero, p0_m / pmax(p0_m + (1 - p0_m) * p_c0, 1e-15), 0.0)
      W_em <- W_base * (1.0 - tau)
      # Seed new rank-1 direction from weighted working residual SVD
      resid_w <- W_em * (Y0 - mu_c) / sqrt(pmax(if (is_zinb) mu_c * (1 + mu_c / theta) else mu_c, 1e-4))
      sv1 <- svd(resid_w, nu = 1L, nv = 1L)
      u_new <- sv1$u[, 1L] * sqrt(sv1$d[1L]) * 0.1
      v_new <- sv1$v[, 1L] * sqrt(sv1$d[1L]) * 0.1
      if (isTRUE(nonnegative)) { u_new <- abs(u_new); v_new <- abs(v_new) }
      U_try <- cbind(U, u_new); V_try <- cbind(V, v_new)
      eta_try <- eta + tcrossprod(u_new, v_new)
      pi0_try <- pi0
      th_try <- theta

      for (em_it in seq_len(max(5L, sweeps))) {
        mu_t <- exp(pmax(pmin(eta_try, 20), -20))
        p0_m <- matrix(pi0_try, n, p, byrow = TRUE)
        p_c0 <- if (is_zinb) (th_try / (th_try + mu_t))^th_try else exp(-mu_t)
        tau <- ifelse(is_zero, p0_m / pmax(p0_m + (1 - p0_m) * p_c0, 1e-15), 0.0)
        W_em <- W_base * (1.0 - tau)
        pi0_try <- pmax(1e-4, pmin(0.95, colSums(tau) / pmax(1L, colSums(obs))))
        if (auto_th && em_it >= 2L) {
          ok_w <- W_em > 1e-6
          y_w <- Y0[ok_w]; m_w <- mu_t[ok_w]; wt_w <- W_em[ok_w]
          opt_th <- tryCatch(stats::optimize(function(lt) {
            -sum(wt_w * stats::dnbinom(round(y_w), mu = m_w, size = exp(lt), log = TRUE))
          }, c(-0.5, 4.5), tol = 1e-2), error = function(e) list(minimum = log(th_try)))
          th_try <- exp(opt_th$minimum)
          cfg[3L] <- th_try
        }
        # Compiled OpenMP weighted coordinate sweep on (U_try, V_try)
        sw <- coordinate_sweep(Y0, W_em, eta_try, U_try, V_try, cfg, c(0, 0),
                               isTRUE(nonnegative), cycles, 0L, ncores, shape_id)
        U_try <- sw$U; V_try <- sw$V; eta_try <- sw$eta
      }
      loss_k <- eval_zi_nll2(eta_try, pi0_try, th_try)
      pen_k <- k_cand * price_k
      if (loss_k + pen_k < best_fit$gic) {
        U <- U_try; V <- V_try; eta <- eta_try; pi0 <- pi0_try; theta <- th_try
        best_fit <- make_fit(U, V, eta, exp(eta), loss_k, pen_k, 1.0, family,
                             extra = list(pi0 = pi0, theta = if (is_zinb) theta else NULL))
      } else {
        break
      }
    }
    return(best_fit)
  }

  # -------------------------------------------------------------------------
  # 3. OVERDISPERSED DIRICHLET-MULTINOMIAL (DM) VIA EXACT CRT-POISSON MM
  # -------------------------------------------------------------------------
  if (ext_type == "dm") {
    Y0 <- ifelse(obs, pmax(Y, 0.0), 0.0)
    N_row <- rowSums(Y0)
    # Initial alpha_ij = exp(eta_ij) from empirical proportions * modest precision
    p_bar <- pmax(colSums(Y0) / max(1, sum(Y0)), 1e-4)
    init_A <- min(40.0, max(2.0, p * 0.4))
    alpha_col <- log(init_A * p_bar)
    eta <- matrix(alpha_col, n, p, byrow = TRUE)
    cfg <- c(1L, 1L, 1.0, -14.0, 14.0, 1.0) # Poisson log-link compiled kernel!
    price_k <- .ext_rank_price(n, p, ic, alpha)

    eval_dm_nll2 <- function(eta_m) {
      A_mat <- exp(pmax(pmin(eta_m, 12), -12)) * obs
      A_row <- pmax(rowSums(A_mat), 1e-8)
      ll <- lgamma(N_row + 1) - rowSums(ifelse(obs, lgamma(Y0 + 1), 0)) +
            lgamma(A_row) - lgamma(N_row + A_row) +
            rowSums(ifelse(obs, lgamma(Y0 + A_mat) - lgamma(pmax(A_mat, 1e-12)), 0))
      -2.0 * sum(ll)
    }

    best_fit <- make_fit(matrix(0, n, 0), matrix(0, p, 0), eta,
                         sweep(exp(eta), 1, rowSums(exp(eta)), "/"),
                         eval_dm_nll2(eta), 0, 1.0, family, extra = list(alpha_dm = exp(eta)))
    U <- matrix(0, n, 0); V <- matrix(0, p, 0)

    for (k_cand in seq_len(max_rank)) {
      # Exact CRT-Poisson MM E-step: pseudo-counts y_tilde & exposure e_tilde
      A_cur <- exp(pmax(pmin(eta, 12), -12))
      A_row <- pmax(rowSums(A_cur * obs), 1e-8)
      y_crt <- ifelse(obs & Y0 > 0, A_cur * (digamma(Y0 + A_cur) - digamma(A_cur)), 0.0)
      e_crt <- pmax(digamma(N_row + A_row) - digamma(A_row), 1e-8)
      # Seed from working residual SVD
      resid_dm <- y_crt - sweep(A_cur, 1, e_crt, "*")
      sv1 <- svd(resid_dm, nu = 1L, nv = 1L)
      u_new <- sv1$u[, 1L] * sqrt(sv1$d[1L]) * 0.1
      v_new <- sv1$v[, 1L] * sqrt(sv1$d[1L]) * 0.1
      U_try <- cbind(U, u_new); V_try <- cbind(V, v_new)
      eta_try <- eta + tcrossprod(u_new, v_new)

      for (mm_it in seq_len(max(6L, sweeps))) {
        A_t <- exp(pmax(pmin(eta_try, 12), -12))
        A_r <- pmax(rowSums(A_t * obs), 1e-8)
        y_crt <- ifelse(obs & Y0 > 0, A_t * (digamma(Y0 + A_t) - digamma(A_t)), 0.0)
        e_crt <- pmax(digamma(N_row + A_r) - digamma(A_r), 1e-8)
        # Exact Poisson-log M-step with offset log(e_crt): eta_shifted = eta_try + log(e_crt)
        eta_sh <- sweep(eta_try, 1, log(e_crt), "+")
        sw <- coordinate_sweep(y_crt, W_base, eta_sh, U_try, V_try, cfg, c(0, 0),
                               isTRUE(nonnegative), cycles, 0L, ncores, shape_id)
        U_try <- sw$U; V_try <- sw$V
        eta_try <- sweep(sw$eta, 1, log(e_crt), "-")
      }
      loss_k <- eval_dm_nll2(eta_try)
      pen_k <- k_cand * price_k
      if (loss_k + pen_k < best_fit$gic) {
        U <- U_try; V <- V_try; eta <- eta_try
        A_fin <- exp(pmax(pmin(eta, 12), -12))
        best_fit <- make_fit(U, V, eta, sweep(A_fin, 1, rowSums(A_fin), "/"),
                             loss_k, pen_k, 1.0, family, extra = list(alpha_dm = A_fin))
      } else {
        break
      }
    }
    return(best_fit)
  }

  # -------------------------------------------------------------------------
  # 4. OUTLIER-ROBUST STUDENT-t & LEFT-CENSORED TOBIT GAUSSIAN (Exact EM)
  # -------------------------------------------------------------------------
  if (ext_type %in% c("student_t", "tobit")) {
    is_t <- (ext_type == "student_t")
    nu <- if (is_t) attr(family, "gmf_df") else Inf
    lod <- if (!is_t) {
      lv <- attr(family, "gmf_lod")
      if (is.null(lv)) apply(Y, 2L, min, na.rm = TRUE) else rep_len(as.numeric(lv), p)
    } else rep(-Inf, p)
    lod_mat <- matrix(lod, n, p, byrow = TRUE)
    is_cens <- (!is_t) & obs & (Y <= lod_mat + 1e-12)

    col_med <- apply(Y, 2L, stats::median, na.rm = TRUE)
    col_med[!is.finite(col_med)] <- 0
    Y_init <- ifelse(obs, Y, matrix(col_med, n, p, byrow = TRUE))
    eta_base <- off_mat + if (column_intercept) matrix(col_med, n, p, byrow = TRUE) else matrix(0.0, n, p)
    # Spectral median-singular-value pilot noise variance (unaffected by low-rank signal!)
    phi_use <- if (!is.null(dispersion)) as.numeric(dispersion) else {
      if (is_t) {
        r0 <- (Y - eta_base)[obs]
        # Winsorise gross outliers before spectral noise estimate
        med0 <- stats::median(r0); md0 <- max(1e-4, stats::mad(r0, constant = 1.4826))
        Yw <- pmax(pmin(Y_init - eta_base, med0 + 3.5 * md0), med0 - 3.5 * md0)
        sv0 <- svd(Yw, nu = 0, nv = 0)$d
        max(1e-4, stats::median(sv0)^2 / max(n, p))
      } else {
        sv0 <- svd(Y_init - eta_base, nu = 0, nv = 0)$d
        max(1e-4, stats::median(sv0)^2 / max(n, p))
      }
    }
    cfg <- c(0L, 0L, 1.0, -Inf, Inf, phi_use)
    price_k <- .ext_rank_price(n, p, ic, alpha)

    eval_rob_nll2 <- function(eta_m, phi_v) {
      if (is_t) {
        r <- (Y - eta_m)
        sum(W_base * ifelse(obs, (nu + 1) * log1p((r * r) / (nu * phi_v)), 0.0))
      } else {
        sd_v <- sqrt(phi_v)
        z <- (lod_mat - eta_m) / sd_v
        ll_c <- stats::pnorm(z, log.p = TRUE)
        ll_o <- -0.5 * ((Y - eta_m)^2 / phi_v)
        -2.0 * sum(W_base * ifelse(is_cens, ll_c, ifelse(obs, ll_o, 0.0)))
      }
    }

    best_fit <- make_fit(matrix(0, n, 0), matrix(0, p, 0), eta_base, eta_base,
                         eval_rob_nll2(eta_base, phi_use), 0, phi_use, family)
    U <- matrix(0, n, 0); V <- matrix(0, p, 0); eta <- eta_base

    for (k_cand in seq_len(max_rank)) {
      res0 <- ifelse(obs, Y - eta, 0.0)
      if (is_t) res0 <- res0 * (nu + 1) / (nu + res0^2 / phi_use)
      sv1 <- svd(res0, nu = 1L, nv = 1L)
      u_new <- sv1$u[, 1L] * sqrt(sv1$d[1L]); v_new <- sv1$v[, 1L] * sqrt(sv1$d[1L])
      if (isTRUE(nonnegative)) { u_new <- abs(u_new); v_new <- abs(v_new) }
      U_try <- cbind(U, u_new); V_try <- cbind(V, v_new)
      eta_try <- eta + tcrossprod(u_new, v_new)

      for (em_it in seq_len(max(6L, sweeps))) {
        if (is_t) {
          r <- ifelse(obs, Y - eta_try, 0.0)
          W_em <- W_base * (nu + 1.0) / (nu + (r * r) / phi_use)
          Y_em <- ifelse(obs, Y, 0.0)
        } else {
          sd_v <- sqrt(phi_use)
          z <- (lod_mat - eta_try) / sd_v
          Y_em <- ifelse(is_cens, eta_try - sd_v * .gmf_inv_mills(z), ifelse(obs, Y, 0.0))
          W_em <- W_base
        }
        sw <- coordinate_sweep(Y_em, W_em, eta_try, U_try, V_try, cfg, c(0, 0),
                               isTRUE(nonnegative), cycles, 0L, ncores, shape_id)
        U_try <- sw$U; V_try <- sw$V; eta_try <- sw$eta
      }
      loss_k <- eval_rob_nll2(eta_try, phi_use)
      pen_k <- k_cand * price_k
      if (loss_k + pen_k < best_fit$gic) {
        U <- U_try; V <- V_try; eta <- eta_try
        best_fit <- make_fit(U, V, eta, eta, loss_k, pen_k, phi_use, family)
      } else {
        break
      }
    }
    return(best_fit)
  }

  # -------------------------------------------------------------------------
  # 5. MIXED-TYPE DATA TABLES (family = list(...)) & ORDINAL & WEIGHTED GMF
  # -------------------------------------------------------------------------
  fam_list <- if (is_mixed) family else rep(list(family), p)
  col_type <- character(p)
  col_phi <- rep(1.0, p)
  col_cuts <- vector("list", p)
  col_alpha <- numeric(p)
  for (j in seq_len(p)) {
    fj <- fam_list[[j]]
    if (is.function(fj)) fj <- fj()
    ex <- attr(fj, "gmf_ext")
    yj <- Y[obs[, j], j]
    if (!is.null(ex) && ex == "ordinal") {
      col_type[j] <- "ordinal"
      L <- max(3L, as.integer(max(yj)))
      tab <- tabulate(as.integer(round(yj)), nbins = L)
      cp <- pmax(1e-4, pmin(1 - 1e-4, cumsum(tab[-L] + 0.5) / (sum(tab) + 0.5 * L)))
      col_cuts[[j]] <- stats::qlogis(cp)
      col_alpha[j] <- 0.0
    } else if (!is.null(ex) && ex == "tobit") {
      col_type[j] <- "tobit"
      col_alpha[j] <- stats::median(yj)
      col_phi[j] <- max(1e-4, stats::var(yj))
    } else if (!is.null(ex) && ex == "student_t") {
      col_type[j] <- "student_t"
      col_alpha[j] <- stats::median(yj)
      col_phi[j] <- max(1e-4, stats::mad(yj)^2)
    } else if (fj$family == "gaussian") {
      col_type[j] <- "gaussian"
      col_alpha[j] <- if (is.null(dispersion)) mean(yj) else 0.0
      col_phi[j] <- if (!is.null(dispersion)) as.numeric(dispersion) else max(1e-4, stats::var(yj))
    } else if (fj$family == "poisson") {
      col_type[j] <- "poisson"
      col_alpha[j] <- log(max(1e-4, mean(pmax(0, yj))))
    } else if (fj$family == "binomial") {
      col_type[j] <- "binomial"
      col_alpha[j] <- stats::qlogis(max(0.01, min(0.99, mean(yj))))
    } else {
      col_type[j] <- "gaussian"
      col_alpha[j] <- mean(yj)
      col_phi[j] <- max(1e-4, stats::var(yj))
    }
  }

  # Helper computing column-wise score gradient g_ij, Fisher weight h_ij, and scaled deviance
  mixed_eval <- function(eta_m) {
    G_sc <- matrix(0.0, n, p); H_fi <- matrix(0.0, n, p); tot_dev <- 0.0
    for (j in seq_len(p)) {
      ok <- obs[, j]
      if (!any(ok)) next
      yj <- Y[ok, j]; ej <- eta_m[ok, j]; wj <- W_base[ok, j]
      ct <- col_type[j]
      if (ct == "gaussian") {
        G_sc[ok, j] <- wj * (yj - ej) / col_phi[j]
        H_fi[ok, j] <- wj / col_phi[j]
        tot_dev <- tot_dev + sum(wj * (yj - ej)^2) / col_phi[j]
      } else if (ct == "student_t") {
        nu_j <- attr(fam_list[[j]], "gmf_df"); if (is.null(nu_j)) nu_j <- 4
        r <- yj - ej; wt_t <- (nu_j + 1) / (nu_j + r^2 / col_phi[j])
        G_sc[ok, j] <- wj * wt_t * r / col_phi[j]
        H_fi[ok, j] <- wj * wt_t / col_phi[j]
        tot_dev <- tot_dev + sum(wj * (nu_j + 1) * log1p(r^2 / (nu_j * col_phi[j])))
      } else if (ct == "tobit") {
        lv <- attr(fam_list[[j]], "gmf_lod"); if (is.null(lv)) lv <- min(yj)
        sd_j <- sqrt(col_phi[j])
        cs <- yj <= lv + 1e-12
        y_imp <- yj
        if (any(cs)) y_imp[cs] <- ej[cs] - sd_j * .gmf_inv_mills((lv - ej[cs]) / sd_j)
        G_sc[ok, j] <- wj * (y_imp - ej) / col_phi[j]
        H_fi[ok, j] <- wj / col_phi[j]
        tot_dev <- tot_dev - 2 * sum(wj * ifelse(cs, stats::pnorm((lv - ej) / sd_j, log.p = TRUE),
                                                 -0.5 * ((yj - ej)^2 / col_phi[j])))
      } else if (ct == "poisson") {
        ej_c <- pmax(-15, pmin(15, ej)); mj <- exp(ej_c)
        G_sc[ok, j] <- wj * (yj - mj)
        H_fi[ok, j] <- wj * mj
        tot_dev <- tot_dev + sum(wj * 2 * (ifelse(yj > 0, yj * log(yj / mj), 0) - (yj - mj)))
      } else if (ct == "binomial") {
        pj <- stats::plogis(pmax(-12, pmin(12, ej)))
        G_sc[ok, j] <- wj * (yj - pj)
        H_fi[ok, j] <- wj * pmax(1e-6, pj * (1 - pj))
        tot_dev <- tot_dev - 2 * sum(wj * (yj * log(pmax(1e-12, pj)) + (1 - yj) * log(pmax(1e-12, 1 - pj))))
      } else if (ct == "ordinal") {
        cuts <- col_cuts[[j]]; L <- length(cuts) + 1L
        lv <- as.integer(round(yj))
        s_hi <- ifelse(lv == L, 1.0, stats::plogis(cuts[pmin(lv, L - 1L)] - ej))
        s_lo <- ifelse(lv == 1L, 0.0, stats::plogis(cuts[pmax(lv - 1L, 1L)] - ej))
        pr <- pmax(1e-10, s_hi - s_lo)
        d1 <- -(s_hi * (1 - s_hi) - s_lo * (1 - s_lo))
        r <- d1 / pr
        G_sc[ok, j] <- wj * r
        H_fi[ok, j] <- wj * pmax(1e-5, r * r)
        tot_dev <- tot_dev - 2 * sum(wj * log(pr))
      }
    }
    list(G = G_sc, H = H_fi, dev = tot_dev)
  }

  eta_base <- off_mat + matrix(col_alpha, n, p, byrow = TRUE)
  ev0 <- mixed_eval(eta_base)
  price_k <- .ext_rank_price(n, p, ic, alpha)
  best_fit <- make_fit(matrix(0, n, 0), matrix(0, p, 0), eta_base, eta_base,
                       ev0$dev, 0, col_phi, fam_list,
                       extra = list(col_types = col_type, col_intercepts = col_alpha))
  U <- matrix(0, n, 0); V <- matrix(0, p, 0); eta <- eta_base

  for (k_cand in seq_len(max_rank)) {
    ev <- mixed_eval(eta)
    # Normalised score residual SVD
    Z_sc <- ev$G / sqrt(pmax(ev$H, 1e-4))
    sv1 <- svd(Z_sc, nu = 1L, nv = 1L)
    u_new <- sv1$u[, 1L] * sqrt(sv1$d[1L]) * 0.25
    v_new <- sv1$v[, 1L] * sqrt(sv1$d[1L]) * 0.25
    U_try <- cbind(U, u_new); V_try <- cbind(V, v_new)
    eta_try <- eta + tcrossprod(u_new, v_new)

    for (it in seq_len(max(8L, 2L * sweeps))) {
      ev_t <- mixed_eval(eta_try)
      # Update U (per-row ridge-stabilised Fisher scoring)
      for (i in seq_len(n)) {
        hi <- ev_t$H[i, ]; gi <- ev_t$G[i, ]
        A_u <- crossprod(V_try, V_try * hi) + diag(1e-4, k_cand)
        step_u <- solve(A_u, crossprod(V_try, gi))
        U_try[i, ] <- U_try[i, ] + 0.6 * step_u
      }
      eta_try <- eta_base + tcrossprod(U_try, V_try)
      ev_t <- mixed_eval(eta_try)
      # Update V (per-column ridge-stabilised Fisher scoring)
      for (j in seq_len(p)) {
        hj <- ev_t$H[, j]; gj <- ev_t$G[, j]
        A_v <- crossprod(U_try, U_try * hj) + diag(1e-4, k_cand)
        step_v <- solve(A_v, crossprod(U_try, gj))
        V_try[j, ] <- V_try[j, ] + 0.6 * step_v
      }
      eta_try <- eta_base + tcrossprod(U_try, V_try)
    }
    ev_fin <- mixed_eval(eta_try)
    pen_k <- k_cand * price_k
    if (ev_fin$dev + pen_k < best_fit$gic) {
      U <- U_try; V <- V_try; eta <- eta_try
      best_fit <- make_fit(U, V, eta, eta, ev_fin$dev, pen_k, col_phi, fam_list,
                           extra = list(col_types = col_type, col_intercepts = col_alpha))
    } else {
      break
    }
  }
  best_fit
}

#' Single-Matrix Poisson Count Thinning Confirmation for autoGMF
#'
#' Splits a single nonnegative integer Poisson count matrix \code{y} into two
#' strictly independent Poisson copies \eqn{Y_{\mathrm{tr}} \sim \mathrm{Binomial}(Y, \rho)}
#' and \eqn{Y_{\mathrm{val}} = Y - Y_{\mathrm{tr}}} (Neufeld et al. 2024), fits
#' \code{\link{gmf}} on \eqn{Y_{\mathrm{tr}}}, and runs exact universal
#' component validation (\code{\link{validate_terms}}) on \eqn{Y_{\mathrm{val}}}
#' with exact FWER or FDR control.
#'
#' @param y Nonnegative integer count matrix (\code{NA}s allowed).
#' @param train_frac Thinning fraction \eqn{\rho \in (0, 1)} (default \code{0.5}).
#' @param family Poisson family (default \code{poisson("log")}).
#' @param control \code{"FWER"} or \code{"FDR"}.
#' @param alpha Nominal error level in \code{(0, 1)}.
#' @param seed Random seed.
#' @param ... Additional arguments passed to \code{\link{gmf}}.
#' @return A list with \code{fit} (training fit on \eqn{Y_{\mathrm{tr}}}),
#'   \code{validation} (output of \code{validate_terms()}), and
#'   \code{confirmed_terms}.
#' @examples
#' set.seed(42)
#' eta <- outer(rnorm(40), rnorm(20))
#' Y <- matrix(rpois(800, exp(1.5 + 0.6 * eta)), 40, 20)
#' res <- confirm_thinning(Y, train_frac = 0.5, max_rank = 3, control = "FWER", ncores = 1)
#' res$confirmed_terms
#' @export
confirm_thinning <- function(y, train_frac = 0.5, family = stats::poisson("log"),
                             control = c("FWER", "FDR"), alpha = 0.05,
                             seed = 1L, ...) {
  control <- match.arg(control)
  Ym <- as.matrix(y); n <- nrow(Ym); p <- ncol(Ym)
  obs <- is.finite(Ym)
  if (any(Ym[obs] < 0) || any(Ym[obs] != floor(Ym[obs]))) {
    stop("confirm_thinning() requires nonnegative integer Poisson counts.")
  }
  stopifnot(train_frac > 0, train_frac < 1)
  set.seed(seed)
  Y_tr <- matrix(NA_real_, n, p, dimnames = dimnames(Ym))
  Y_tr[obs] <- stats::rbinom(sum(obs), as.integer(Ym[obs]), train_frac)
  Y_val <- Ym - Y_tr
  ratio <- (1 - train_frac) / train_frac
  fit_tr <- gmf(Y_tr, family = family, ...)
  off_val <- if (family$link == "log") log(ratio) else NULL
  fit_sc <- fit_tr
  if (family$link == "identity") fit_sc$U <- fit_tr$U * ratio
  val <- if (fit_tr$k > 0L) {
    validate_terms(fit_sc, Y_val, offset = off_val, control = control, alpha = alpha, null = "fixed")
  } else data.frame(term = integer(0), confirmed = logical(0))
  list(fit = fit_tr, validation = val, confirmed_terms = val$term[isTRUE_vec(val$confirmed)])
}

isTRUE_vec <- function(x) !is.na(x) & as.logical(x)

#' Single-Matrix Gaussian Data Fission Confirmation for autoGMF
#'
#' Splits a single Gaussian matrix \code{y} with known variance \code{dispersion}
#' into two independent copies \eqn{Y_{\mathrm{tr}} = Y + \gamma Z} and
#' \eqn{Y_{\mathrm{val}} = Y - \gamma^{-1} Z}, fits \code{\link{gmf}} on
#' \eqn{Y_{\mathrm{tr}}}, and runs exact universal component validation on
#' \eqn{Y_{\mathrm{val}}}.
#'
#' @param y Numeric matrix (\code{NA}s allowed).
#' @param dispersion Known positive noise variance.
#' @param gamma Fission parameter (\code{1} = 50/50 information split).
#' @param control \code{"FWER"} or \code{"FDR"}.
#' @param alpha Nominal error level in \code{(0, 1)}.
#' @param seed Random seed.
#' @param ... Additional arguments passed to \code{\link{gmf}}.
#' @return A list with \code{fit}, \code{validation}, and \code{confirmed_terms}.
#' @examples
#' set.seed(42)
#' eta <- 2.2 * outer(rnorm(40), rnorm(20))
#' Y <- eta + matrix(rnorm(800, sd = 1.0), 40, 20)
#' res <- gmf_fission(Y, dispersion = 1.0, max_rank = 3, control = "FWER", ncores = 1)
#' res$confirmed_terms
#' @export
gmf_fission <- function(y, dispersion, gamma = 1.0, control = c("FWER", "FDR"),
                        alpha = 0.05, seed = 1L, ...) {
  control <- match.arg(control)
  Ym <- as.matrix(y); n <- nrow(Ym); p <- ncol(Ym)
  stopifnot(dispersion > 0, gamma > 0)
  set.seed(seed)
  Z <- matrix(stats::rnorm(n * p, sd = sqrt(dispersion)), n, p)
  Y_tr <- Ym + gamma * Z
  Y_val <- Ym - (1 / gamma) * Z
  fit_tr <- gmf(Y_tr, family = stats::gaussian(), dispersion = dispersion * (1 + gamma^2), ...)
  fit_proxy <- fit_tr
  fit_proxy$dispersion <- dispersion * (1 + 1 / gamma^2)
  val <- if (fit_tr$k > 0L) {
    validate_terms(fit_proxy, Y_val, control = control, alpha = alpha, null = "subspace")
  } else data.frame(term = integer(0), confirmed = logical(0))
  list(fit = fit_tr, validation = val, confirmed_terms = val$term[isTRUE_vec(val$confirmed)])
}
