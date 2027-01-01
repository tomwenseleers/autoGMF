gmf_spectral_variance <- function(values, n, p) {
  m <- max(n,p)
  beta <- min(n,p)/m
  # With x = (1-sqrt(beta))^2 + 4 sqrt(beta) sin(theta/2)^2 the
  # Marchenko-Pastur density times dx is 2 sin(theta)^2 / (pi*x) dtheta.
  x <- function(theta) (1-sqrt(beta))^2 + 4*sqrt(beta)*sin(theta/2)^2
  density <- function(theta) {
    if (beta == 1) return(2*cos(theta/2)^2/pi)
    2*sin(theta)^2/(pi*x(theta))
  }
  med <- uniroot(function(t) integrate(density,0,t)$value-.5, c(0,pi), tol=1e-11)$root
  median(values)^2 / (m*x(med))
}

gmf_gd_penalty <- function(n,p) {
  M <- max(n,p)
  beta <- min(n,p)/M
  M*(2*(1+beta)+8*beta/(1+beta+sqrt(beta^2+14*beta+1)))
}

# Partial SVD. The rank criterion has a constant cutoff and
# singular values are sorted. Stop when the first squared value below that cutoff is seen.
# On sparse dgCMatrix inputs, column centring, variable standardisation (scale=TRUE),
# and X/Z nuisance projections are applied via matrix-free linear operators without
# densifying the response matrix.
spectral <- function(y,cap,phi,ic,materialize,center,scale,alpha,dx,dz,off,null_draws,ncores=1L,use_gpu=FALSE) {
  n <- nrow(y); p <- ncol(y); a0 <- n-ncol(dx$Q)-as.integer(center)
  b0 <- p-ncol(dz$Q)
  m <- min(a0,b0)
  sparse <- inherits(y,"sparseMatrix")
  A <- matrix(0,p,0)
  B <- matrix(0,n,0)
  shift <- 0
  sc <- 1
  inv_sc <- NULL
  has_x <- ncol(dx$Q) > 0L
  has_z <- ncol(dz$Q) > 0L

  if (sparse) {
    if (has_x) A <- as.matrix(Matrix::crossprod(y, dx$Q))
    if (has_z) {
      B <- as.matrix(y %*% dz$Q)
      if (has_x) B <- B - dx$Q %*% crossprod(dx$Q, B)
    }
    if (center) shift <- as.numeric(Matrix::colMeans(y))
    if (scale) {
      ssq <- sparse_col_ssq(y@x, y@p, n, if (center) shift else numeric(0), ncores)
      sc_raw <- sqrt(ssq / (n - 1))
      active <- is.finite(sc_raw) & sc_raw > 0
      sc <- ifelse(active, sc_raw, 1)
      inv_sc <- ifelse(active, 1 / sc, 0)
      energy <- (n - 1) * sum(active)
    } else if (center) {
      energy <- sum(sparse_col_ssq(y@x, y@p, n, shift, ncores))
    } else if (has_x || has_z) {
      energy <- max(0, sum(y@x^2) - sum(A * A) - sum(B * B))
    } else {
      energy <- sum(y@x^2)
    }
    z <- y
    implicit <- center || scale || has_x || has_z
  } else {
    z <- if(length(off)==1L && off==0) y else y-off
    if (has_x) {
      A <- t(crossprod(dx$Q, z))
      z <- z - tcrossprod(dx$Q, A)
    }
    if (has_z) {
      B <- z %*% dz$Q
      z <- z - tcrossprod(B, dz$Q)
    }
    if (center) {
      shift <- colMeans(z)
      z <- sweep(z, 2, shift, "-")
    }
    if (scale) {
      ssq <- colSums(z * z)
      sc_raw <- sqrt(ssq / (n - 1))
      active <- is.finite(sc_raw) & sc_raw > 0
      sc <- ifelse(active, sc_raw, 1)
      inv_sc <- ifelse(active, 1 / sc, 0)
      z <- sweep(z, 2, inv_sc, "*")
    }
    energy <- sum(z * z)
    implicit <- FALSE
  }

  cap <- min(cap, m)
  if (is.null(phi)) {
    take_idx <- function(len) unique(round(seq(1, len, length.out = min(384L, len))))
    ri <- take_idx(n); ci <- take_idx(p)
    if (sparse) {
      a <- as.matrix(y[ri, ci, drop = FALSE])
      if (has_x) a <- a - tcrossprod(dx$Q[ri, , drop = FALSE], A[ci, , drop = FALSE])
      if (has_z) a <- a - tcrossprod(B[ri, , drop = FALSE], dz$Q[ci, , drop = FALSE])
      if (center) a <- sweep(a, 2, shift[ci], "-")
      if (scale) a <- sweep(a, 2, inv_sc[ci], "*")
    } else {
      a <- z[ri, ci, drop = FALSE]
    }
    d <- svd(a, nu = 0, nv = 0)$d
    # Even sparse matrices can have more than 2^31 - 1 possible entries.
    size <- as.double(n) * p
    avg <- energy / size
    phi <- gmf_spectral_variance(d, nrow(a), ncol(a)) * size / (as.double(a0) * b0)
    if (sparse && phi < .Machine$double.eps^.5 * avg) phi <- avg
    phi <- if (energy == 0) 1 else max(phi, .Machine$double.eps^.5 * avg)
  }

  price <- switch(ic, prediction=, fgd=gmf_gd_penalty(a0,b0),
        support=(sqrt(a0)+sqrt(b0)+sqrt(-2*log(alpha)))^2,
        chen_li=max(a0,b0)*log(m))
  if (null_draws > 0) {
    j <- min(null_draws, ceiling((1 - alpha) * (1 + null_draws)))
    price <- sort(white_edges(a0, b0, null_draws, ncores), partial = j)[j]
  }

  if (implicit) {
    op_args <- list(Y = y, shift = shift, inv_sc = inv_sc,
                    center = center, scale = scale,
                    Qx = if (has_x) dx$Q else NULL,
                    Qz = if (has_z) dz$Q else NULL)
    op_A <- function(x, args) {
      v <- if (args$scale) x * args$inv_sc else x
      if (!is.null(args$Qz)) v <- v - drop(args$Qz %*% crossprod(args$Qz, v))
      w <- as.numeric(args$Y %*% v)
      if (args$center) w <- w - sum(args$shift * v)
      if (!is.null(args$Qx)) w <- w - drop(args$Qx %*% crossprod(args$Qx, w))
      w
    }
    op_At <- function(u, args) {
      w <- if (!is.null(args$Qx)) u - drop(args$Qx %*% crossprod(args$Qx, u)) else u
      v <- as.numeric(Matrix::crossprod(args$Y, w))
      if (args$center) v <- v - sum(w) * args$shift
      if (!is.null(args$Qz)) v <- v - drop(args$Qz %*% crossprod(args$Qz, v))
      if (args$scale) v <- v * args$inv_sc
      v
    }
  }

  take <- min(8L, cap)
  backend <- "null"
  X <- list(u = matrix(0, n, 0), v = matrix(0, p, 0), d = numeric())
  if (energy > 0 && take > 0) repeat {
    if (take < min(n, p) - 1 && (sparse || (m >= 90L && take < .4 * m)) &&
        requireNamespace("RSpectra", quietly = TRUE)) {
      if (isTRUE(use_gpu) && !sparse && !implicit) {
        gpu_A  <- function(x, args) gmf_gpu_matvec_cpp(args$Z, x, FALSE)
        gpu_At <- function(u, args) gmf_gpu_matvec_cpp(args$Z, u, TRUE)
        X <- tryCatch(
          RSpectra::svds(gpu_A, take, Atrans = gpu_At, dim = c(n, p),
                         args = list(Z = z), opts = list(tol = 1e-6)),
          error = function(e) NULL
        )
        if (!is.null(X)) backend <- "RSpectra (OpenCL GPU)"
      } else X <- NULL
      if (is.null(X)) {
        X <- tryCatch(
          if (implicit) {
            RSpectra::svds(op_A, take, Atrans = op_At, dim = c(n, p),
                           args = op_args, opts = list(tol = 1e-9))
          } else {
            RSpectra::svds(z, take, opts = list(tol = 1e-9))
          },
          error = function(e) NULL
        )
        backend <- "RSpectra"
      }
    } else X <- NULL
    if (is.null(X) || length(X$d) < take) {
      if (sparse && n * as.double(p) > 1e7)
        stop("Install RSpectra and choose a smaller rank cap for this large sparse input.")
      zd <- if (sparse) {
        dm <- as.matrix(y)
        if (has_x) dm <- dm - tcrossprod(dx$Q, A)
        if (has_z) dm <- dm - tcrossprod(B, dz$Q)
        if (center) dm <- sweep(dm, 2, shift, "-")
        if (scale) dm <- sweep(dm, 2, inv_sc, "*")
        dm
      } else z
      X <- svd(zd, nu = cap, nv = cap)
      take <- cap
      backend <- "SVD"
    }
    if (take == cap || X$d[take]^2 <= phi * price) break
    take <- min(cap, 2L * take)
  }

  d <- head(X$d, cap)
  k <- sum(d^2 > phi * price)
  U <- X$u[, seq_len(k), drop = FALSE]; V <- X$v[, seq_len(k), drop = FALSE]
  if (k) U <- sweep(U, 2, d[seq_len(k)], "*")
  tr <- data.frame(k = 0:length(d), loss = pmax(0, energy - c(0, cumsum(d * d))) / phi)
  cal <- NULL
  if (length(d) && ic %in% c("prediction", "support")) {
    tab <- component_price(a0, b0, d^2 / phi, ic, alpha = alpha)
    if (null_draws > 0L) tab$component <- price
    cal <- tab[seq_len(k), , drop = FALSE]
    tr$penalty <- c(0, cumsum(tab$component))
  } else tr$penalty <- price * tr$k
  tr$Q <- tr$loss + tr$penalty
  ans <- list(k = k, U = U, V = V, d = d, a = 0, offset = off, A = A, B = B,
              calibration = cal, center = shift, scale = sc, solver = backend,
              loss = tr$loss[k + 1], penalty = tr$penalty[k + 1], gic = tr$Q[k + 1],
              trace = tr, dispersion = phi,
              cap_reached = k == cap && cap < m, constrained = FALSE)
  ans <- .coefs(ans, dx, dz)
  ans$threshold <- sqrt(price * phi)
  if (ic == "prediction" && k > 0L) {
    w <- .weights_sv(d[seq_len(k)]^2 / phi, a0, b0)
    ans$shrunken <- list(U = sweep(U, 2, w, "*"), V = V, weights = w, step = 1)
  }
  ans$null_draws <- null_draws
  if (materialize) ans$mu <- ans$eta <- predict.autoGMF(ans, type = "link")
  ans
}

# Stagewise Regularized EM-SVD for incomplete dense signed Gaussian matrices.
# Screens each new rank strictly on the observed-entry residual P_Omega(Y - Yhat)
# (eliminating self-reinforcing EM phantom components at high missingness) and
# applies Gavish-Donoho optimal singular-value shrinkage during fixed-rank EM
# completion so block-missing components cannot amplify collinear noise.
spectral_masked <- function(y, cap, phi, ic, materialize, center, scale, alpha,
                            dx, dz, off, null_draws, ncores = 1L,
                            max_iter = 40L, tol = 1e-4) {
  n <- nrow(y); p <- ncol(y)
  a0 <- n - ncol(dx$Q) - as.integer(center)
  b0 <- p - ncol(dz$Q)
  m <- min(a0, b0)
  cap <- min(cap, m)
  obs <- !is.na(y)
  n_obs <- sum(obs)
  if (n_obs == 0L) stop("Matrix y has no observed entries.")
  rho <- n_obs / (as.double(n) * p)

  has_x <- ncol(dx$Q) > 0L
  has_z <- ncol(dz$Q) > 0L
  z <- if (length(off) == 1L && off == 0) y else y - off

  shift <- 0; sc <- 1
  if (scale) {
    n_col <- colSums(obs)
    if (center) {
      shift <- ifelse(n_col > 0L, colSums(ifelse(obs, z, 0)) / pmax(1L, n_col), 0)
      z <- sweep(z, 2L, shift, "-")
    }
    ssq <- colSums(ifelse(obs, z * z, 0))
    sc_raw <- sqrt(ssq / pmax(1, n_col - 1))
    active <- is.finite(sc_raw) & sc_raw > 0 & n_col >= 2L
    sc <- ifelse(active, sc_raw, 1)
    z <- sweep(z, 2L, ifelse(active, 1 / sc, 0), "*")
    center_em <- center
  } else {
    center_em <- center
  }

  n_col <- colSums(obs)
  mu0 <- if (center_em) ifelse(n_col > 0L, colSums(ifelse(obs, z, 0)) / pmax(1L, n_col), 0) else rep(0, p)
  Yc_init <- z
  Yc_init[!obs] <- matrix(rep(mu0, each = n), n, p)[!obs]

  project_nuis <- function(M) {
    A_loc <- matrix(0, p, ncol(dx$Q))
    B_loc <- matrix(0, n, ncol(dz$Q))
    mu_loc <- if (center_em) rep(0, p) else 0
    R <- M
    if (has_x) {
      A_loc <- t(crossprod(dx$Q, R))
      R <- R - tcrossprod(dx$Q, A_loc)
    }
    if (has_z) {
      B_loc <- R %*% dz$Q
      R <- R - tcrossprod(B_loc, dz$Q)
    }
    if (center_em) {
      mu_loc <- colMeans(R)
      R <- sweep(R, 2L, mu_loc, "-")
    }
    list(R = R, A = A_loc, B = B_loc, mu = mu_loc)
  }
  recon_nuis <- function(pr) {
    M <- matrix(0, n, p)
    if (has_x) M <- M + tcrossprod(dx$Q, pr$A)
    if (has_z) M <- M + tcrossprod(pr$B, dz$Q)
    if (center_em) M <- sweep(M, 2L, pr$mu, "+")
    M
  }
  fast_svd_k <- function(M, k_req) {
    if (k_req < min(n, p) - 1L && min(n, p) >= 60L && k_req <= 0.25 * min(n, p) &&
        requireNamespace("RSpectra", quietly = TRUE)) {
      res <- tryCatch(RSpectra::svds(M, k_req, opts = list(tol = 1e-7)), error = function(e) NULL)
      if (!is.null(res) && length(res$d) == k_req) return(res)
    }
    svd(M, nu = k_req, nv = k_req)
  }
  fast_d1 <- function(M) {
    if (!any(M != 0)) return(0)
    if (min(n, p) >= 24L && requireNamespace("RSpectra", quietly = TRUE)) {
      d1 <- tryCatch(RSpectra::svds(M, 1L, nu = 0L, nv = 0L, opts = list(tol = 1e-6))$d[1], error = function(e) NULL)
      if (length(d1) == 1L && is.finite(d1)) return(d1)
    }
    svd(M, nu = 0L, nv = 0L)$d[1]
  }

  fit_em_fixed_k <- function(Yc_start, k_fix, eff_phi_sh = NULL, max_it = max_iter, tol_it = tol) {
    Yc <- Yc_start
    pr <- project_nuis(Yc)
    u <- matrix(0, n, 0); v <- matrix(0, p, 0); d <- numeric(0); w <- numeric(0)
    Ynew <- recon_nuis(pr)
    scale_ref <- max(1, sqrt(if (is.null(eff_phi_sh)) 1 else eff_phi_sh / max(0.05, rho)))
    for (it in seq_len(max_it)) {
      pr <- project_nuis(Yc)
      nu <- recon_nuis(pr)
      if (k_fix > 0L && sum(pr$R * pr$R) > 0) {
        sv <- fast_svd_k(pr$R, k_fix)
        d <- head(sv$d, k_fix)
        u <- sv$u[, seq_len(k_fix), drop = FALSE]
        v <- sv$v[, seq_len(k_fix), drop = FALSE]
        if (!is.null(eff_phi_sh)) {
          w <- .weights_sv(d^2 / eff_phi_sh, a0, b0)
          w <- pmax(w, 0.05)
        } else {
          w <- rep(1, k_fix)
        }
        Ynew <- nu + tcrossprod(sweep(u, 2L, d * w, "*"), v)
      } else {
        u <- matrix(0, n, 0); v <- matrix(0, p, 0); d <- numeric(0); w <- numeric(0)
        Ynew <- nu
      }
      chg <- sqrt(mean((Ynew[!obs] - Yc[!obs])^2))
      Yc[!obs] <- Ynew[!obs]
      if (it >= 3L && chg <= tol_it * scale_ref) break
    }
    list(Yc = Yc, Yhat = Ynew, pr = pr, u = u, v = v, d = d, w = w)
  }

  # Dispersion estimation via conservative pilot observed-residual RSS & MP median.
  phi_in <- phi
  if (is.null(phi)) {
    df_nuis <- n * p - a0 * b0
    k_pil <- min(cap, 6L, max(1L, floor(m / 12)))
    while (k_pil > 0L && (n_obs - df_nuis - k_pil * (a0 + b0 - k_pil)) < max(10, 0.65 * n_obs)) {
      k_pil <- k_pil - 1L
    }
    pil <- fit_em_fixed_k(Yc_init, k_pil, eff_phi_sh = NULL, max_it = 12L, tol_it = 1e-3)
    R_obs_pil <- matrix(0, n, p)
    R_obs_pil[obs] <- z[obs] - pil$Yhat[obs]
    df_obs <- max(1, n_obs - df_nuis - k_pil * (a0 + b0 - k_pil))
    phi_rss <- sum(R_obs_pil[obs]^2) / df_obs
    take_idx <- function(len) unique(round(seq(1, len, length.out = min(384L, len))))
    ri <- take_idx(n); ci <- take_idx(p)
    sub_r <- R_obs_pil[ri, ci, drop = FALSE]
    d_pil_res <- svd(sub_r, nu = 0L, nv = 0L)$d
    rho_sub <- max(0.05, mean(obs[ri, ci, drop = FALSE]))
    phi_mp <- gmf_spectral_variance(d_pil_res, nrow(sub_r), ncol(sub_r)) *
      (as.double(n) * p) / (as.double(a0) * b0 * rho_sub)
    z_var <- sum((z[obs] - mean(z[obs]))^2) / max(1, n_obs)
    phi <- if (z_var == 0) 1 else max(phi_rss, phi_mp, sqrt(.Machine$double.eps) * z_var)
  }

  price <- switch(ic, prediction = , fgd = gmf_gd_penalty(a0, b0),
                  support = (sqrt(a0) + sqrt(b0) + sqrt(-2 * log(alpha)))^2,
                  chen_li = max(a0, b0) * log(m))
  if (null_draws > 0L) {
    j <- min(null_draws, ceiling((1 - alpha) * (1 + null_draws)))
    price <- sort(white_edges(a0, b0, null_draws, ncores), partial = j)[j]
  }
  eff_phi <- rho * phi

  # Stagewise forward rank discovery screened strictly on observed-entry residuals.
  cur <- fit_em_fixed_k(Yc_init, 0L, eff_phi_sh = eff_phi, max_it = 12L, tol_it = tol)
  k <- 0L
  R_obs <- matrix(0, n, p)
  while (k < cap) {
    R_obs[] <- 0
    R_obs[obs] <- z[obs] - cur$Yhat[obs]
    d1 <- fast_d1(R_obs)
    if (d1^2 <= eff_phi * price) break
    cur <- fit_em_fixed_k(cur$Yc, k + 1L, eff_phi_sh = eff_phi, max_it = max_iter, tol_it = tol)
    k <- k + 1L
  }

  pr <- cur$pr
  d <- cur$d
  w_sh <- cur$w
  if (k > 0L) {
    U <- sweep(cur$u, 2L, d, "*")
    V <- cur$v
  } else {
    U <- matrix(0, n, 0); V <- matrix(0, p, 0)
  }

  if (scale) {
    if (center_em) shift <- shift + sc * pr$mu
  } else if (center_em) {
    shift <- pr$mu
  }

  nu_final <- recon_nuis(pr)
  pred_unsh <- if (k > 0L) nu_final + tcrossprod(U, V) else nu_final
  loss_obs <- sum((z[obs] - pred_unsh[obs])^2) / phi

  energy_c <- sum(pr$R * pr$R)
  tr <- data.frame(k = 0:length(d), loss = pmax(0, energy_c - c(0, cumsum(d * d))) / eff_phi)
  cal <- NULL
  if (length(d) && ic %in% c("prediction", "support")) {
    tab <- component_price(a0, b0, d^2 / eff_phi, ic, alpha = alpha)
    if (null_draws > 0L) tab$component <- price
    cal <- tab[seq_len(k), , drop = FALSE]
    tr$penalty <- c(0, cumsum(tab$component))
  } else {
    tr$penalty <- price * tr$k
  }
  tr$Q <- tr$loss + tr$penalty
  pen_val <- if (k > 0L && !is.null(cal)) sum(cal$component) else price * k

  ans <- list(k = k, U = U, V = V, d = d, a = 0, offset = off, A = pr$A, B = pr$B,
              calibration = cal, center = shift, scale = sc, solver = "EM-SVD",
              loss = loss_obs, penalty = pen_val, gic = loss_obs + pen_val,
              trace = tr, dispersion = phi,
              dispersion_method = if (is.null(phi_in)) "pilot EM" else "fixed",
              cap_reached = k == cap && cap < m, constrained = FALSE,
              has_na = TRUE, missing_fraction = 1 - rho)
  ans <- .coefs(ans, dx, dz)
  ans$threshold <- sqrt(price * eff_phi)
  if (ic == "prediction" && k > 0L) {
    ans$shrunken <- list(U = sweep(U, 2L, w_sh, "*"), V = V, weights = w_sh, step = 1)
  }
  ans$null_draws <- null_draws
  if (materialize) ans$mu <- ans$eta <- predict.autoGMF(ans, type = "link")
  ans
}
