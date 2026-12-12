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
spectral <- function(y,cap,phi,ic,materialize,center,scale,alpha,dx,dz,off,null_draws,ncores=1L) {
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
  if (materialize) ans$mu <- ans$eta <- predict.bestrankGMF(ans, type = "link")
  ans
}
