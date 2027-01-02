# ============================================================================
# autoGMF: Native Complex-Valued Matrix Factorisation (Dense & Sparse),
#          Complex EM-SVD Completion, Phase-Aware Complex NMF, and STFT/ISTFT
# ============================================================================

#' Construct a Sparse Complex Matrix
#'
#' Wraps two aligned \code{Matrix::dgCMatrix} sparse matrices representing the
#' real and imaginary parts of a sparse complex matrix \eqn{Y = A + i B} for
#' zero-densification matrix-free complex SVD/PCA in \code{\link{gmf}}.
#'
#' @param re Real part (\code{Matrix::dgCMatrix} or coercible matrix).
#' @param im Imaginary part (\code{Matrix::dgCMatrix} or coercible matrix) with
#'   identical dimensions to \code{re}. If \code{NULL}, assumes zero imaginary
#'   part.
#' @return An object of class \code{"complex_sparse"}.
#' @example examples/complex_gmf.R
#' @export
complex_sparse <- function(re, im = NULL) {
  if (!inherits(re, "dgCMatrix")) re <- methods::as(methods::as(re, "CsparseMatrix"), "dgCMatrix")
  if (is.null(im)) {
    im <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                               dims = dim(re))
  } else if (!inherits(im, "dgCMatrix")) {
    im <- methods::as(methods::as(im, "CsparseMatrix"), "dgCMatrix")
  }
  if (!identical(dim(re), dim(im))) stop("re and im must have identical dimensions.", call. = FALSE)
  structure(list(re = re, im = im, dims = dim(re)), class = "complex_sparse")
}

#' @export
dim.complex_sparse <- function(x) x$dims

#' @export
as.matrix.complex_sparse <- function(x, ...) {
  matrix(complex(real = as.numeric(as.matrix(x$re)),
                 imaginary = as.numeric(as.matrix(x$im))),
         nrow = x$dims[1L], ncol = x$dims[2L])
}

#' @export
print.complex_sparse <- function(x, ...) {
  cat(sprintf("complex_sparse [%d x %d] | nnz(Re)=%d, nnz(Im)=%d\n",
              x$dims[1L], x$dims[2L], length(x$re@x), length(x$im@x)))
  invisible(x)
}

#' Short-Time Fourier Transform (STFT) & Exact Overlap-Add Inverse STFT
#'
#' Zero-dependency, constant-overlap-add (COLA) Hann-windowed STFT and exact
#' inverse STFT for complex spectrogram analysis and bioacoustic / audio source
#' separation with \code{\link{complex_nmf}} and complex \code{\link{gmf}}.
#'
#' @param x Real numeric 1D audio waveform vector.
#' @param n_fft Window / FFT length (even positive integer, default \code{512L}).
#' @param hop Frame hop length in samples (default \code{n_fft / 4L}).
#' @return A complex matrix of dimension \code{(n_fft / 2 + 1) x n_frames}
#'   holding the one-sided complex STFT spectrogram, with attributes
#'   \code{n_fft}, \code{hop}, and \code{n_samples}.
#' @example examples/complex_gmf.R
#' @export
stft_matrix <- function(x, n_fft = 512L, hop = as.integer(n_fft / 4L)) {
  x <- as.numeric(x)
  n_fft <- as.integer(n_fft)
  hop <- as.integer(hop)
  n_sig <- length(x)
  # Periodic Hann window (exact COLA for hop = n_fft / 2 or n_fft / 4!)
  win <- 0.5 * (1.0 - cos(2.0 * pi * (0:(n_fft - 1L)) / n_fft))
  # Pad both ends by n_fft / 2 so boundary frames reconstruct with zero edge attenuation
  pad <- n_fft %/% 2L
  xp <- c(numeric(pad), x, numeric(pad))
  n_frames <- max(1L, as.integer(floor((length(xp) - n_fft) / hop)) + 1L)
  # Pad right tail if needed to cover the last sample cleanly
  need_len <- (n_frames - 1L) * hop + n_fft
  if (length(xp) < need_len) xp <- c(xp, numeric(need_len - length(xp)))

  n_freq <- n_fft %/% 2L + 1L
  S <- matrix(complex(real = 0, imaginary = 0), nrow = n_freq, ncol = n_frames)
  for (t in seq_len(n_frames)) {
    i0 <- (t - 1L) * hop + 1L
    seg <- xp[i0:(i0 + n_fft - 1L)] * win
    S[, t] <- stats::fft(seg)[seq_len(n_freq)]
  }
  attr(S, "n_fft") <- n_fft
  attr(S, "hop") <- hop
  attr(S, "n_samples") <- n_sig
  S
}

#' @rdname stft_matrix
#' @param S One-sided complex STFT matrix from \code{stft_matrix()}.
#' @param n_out Optional output signal length (defaults to \code{attr(S, "n_samples")}).
#' @export
istft_signal <- function(S, hop = attr(S, "hop"), n_out = attr(S, "n_samples")) {
  n_freq <- nrow(S)
  n_frames <- ncol(S)
  n_fft <- as.integer(2L * (n_freq - 1L))
  if (is.null(hop)) hop <- as.integer(n_fft / 4L)
  hop <- as.integer(hop)
  win <- 0.5 * (1.0 - cos(2.0 * pi * (0:(n_fft - 1L)) / n_fft))
  pad <- n_fft %/% 2L
  total_len <- (n_frames - 1L) * hop + n_fft
  y <- numeric(total_len)
  w_sum <- numeric(total_len)
  w2 <- win * win

  for (t in seq_len(n_frames)) {
    pos <- S[, t]
    # Conjugate-symmetric full spectrum
    full_spec <- c(pos, Conj(rev(pos[2L:(n_freq - 1L)])))
    frame <- Re(stats::fft(full_spec, inverse = TRUE)) / n_fft
    i0 <- (t - 1L) * hop + 1L
    idx <- i0:(i0 + n_fft - 1L)
    y[idx] <- y[idx] + frame * win
    w_sum[idx] <- w_sum[idx] + w2
  }
  nz <- w_sum > 1e-10
  y[nz] <- y[nz] / w_sum[nz]
  if (is.null(n_out)) {
    end_idx <- max(pad + 1L, total_len - pad)
    y[(pad + 1L):end_idx]
  } else {
    y[(pad + 1L):(pad + as.integer(n_out))]
  }
}

# Canonical phase rotation for complex U, V (Y ~ U %*% Conj(t(V))):
# Rotate each column q so the largest-magnitude entry of V[, q] is strictly real > 0.
.canonicalize_complex_uv <- function(U, V) {
  k <- ncol(U)
  if (k == 0L) return(list(U = U, V = V))
  for (q in seq_len(k)) {
    jm <- which.max(Mod(V[, q]))
    if (length(jm) == 1L && Mod(V[jm, q]) > 1e-15) {
      rot <- Conj(V[jm, q]) / Mod(V[jm, q])
      U[, q] <- U[, q] * rot
      V[, q] <- V[, q] * rot
    }
  }
  list(U = U, V = V)
}

# Matrix-free sparse complex partial SVD via 2n x 2p real block operator
# T(A + iB) = [A, -B; B, A]; each singular value appears with multiplicity 2!
.complex_sparse_svds <- function(cs, take, center_col = FALSE, shift = NULL) {
  n <- cs$dims[1L]; p <- cs$dims[2L]
  A <- cs$re; B <- cs$im
  shr <- if (center_col && !is.null(shift)) Re(shift) else NULL
  shi <- if (center_col && !is.null(shift)) Im(shift) else NULL

  op_A <- function(x, args) {
    xr <- x[seq_len(p)]
    xi <- x[(p + 1L):(2L * p)]
    wr <- as.numeric(A %*% xr - B %*% xi)
    wi <- as.numeric(B %*% xr + A %*% xi)
    if (!is.null(shr)) {
      # Subtract mean(Y) %*% (xr + i xi) = (shr + i shi) . (xr + i xi)
      sr <- sum(shr * xr - shi * xi)
      si <- sum(shr * xi + shi * xr)
      wr <- wr - sr; wi <- wi - si
    }
    c(wr, wi)
  }
  op_At <- function(u, args) {
    ur <- u[seq_len(n)]
    ui <- u[(n + 1L):(2L * n)]
    vr <- as.numeric(Matrix::crossprod(A, ur) + Matrix::crossprod(B, ui))
    vi <- as.numeric(-Matrix::crossprod(B, ur) + Matrix::crossprod(A, ui))
    if (!is.null(shr)) {
      sur <- sum(ur); sui <- sum(ui)
      vr <- vr - (sur * shr + sui * shi)
      vi <- vi - (sui * shr - sur * shi)
    }
    c(vr, vi)
  }

  k_req <- min(2L * take + 2L, min(2L * n, 2L * p) - 2L)
  sv <- RSpectra::svds(op_A, k = k_req, Atrans = op_At, dim = c(2L * n, 2L * p),
                       opts = list(tol = 1e-8))
  # Deduplicate degenerate real pairs into distinct complex singular triples
  U_c <- matrix(complex(real = 0, imaginary = 0), n, 0L)
  V_c <- matrix(complex(real = 0, imaginary = 0), p, 0L)
  d_c <- numeric(0)
  for (idx in seq_along(sv$d)) {
    if (length(d_c) >= take) break
    u_cand <- complex(real = sv$u[seq_len(n), idx], imaginary = sv$u[(n + 1L):(2L * n), idx])
    v_cand <- complex(real = sv$v[seq_len(p), idx], imaginary = sv$v[(p + 1L):(2L * p), idx])
    # Project out already-extracted complex left singular vectors
    if (ncol(U_c) > 0L) {
      proj <- as.vector(Conj(t(U_c)) %*% u_cand)
      u_cand <- u_cand - as.vector(U_c %*% proj)
    }
    nu <- sqrt(sum(Mod(u_cand)^2))
    if (nu < 0.25) next # twin vector from the same 2D real eigenspace!
    u_cand <- u_cand / nu
    # Recover exact right singular vector v = Y^H u / d
    u_real <- c(Re(u_cand), Im(u_cand))
    vh <- op_At(u_real, NULL)
    v_exact <- complex(real = vh[seq_len(p)], imaginary = vh[(p + 1L):(2L * p)])
    dv <- sqrt(sum(Mod(v_exact)^2))
    if (dv <= 1e-14) next
    v_exact <- v_exact / dv
    U_c <- cbind(U_c, u_cand)
    V_c <- cbind(V_c, v_exact)
    d_c <- c(d_c, dv)
  }
  ord <- order(d_c, decreasing = TRUE)
  list(d = d_c[ord], u = U_c[, ord, drop = FALSE], v = V_c[, ord, drop = FALSE])
}

# Complex spectral variance (exact beta=2 Marchenko-Pastur median!)
.complex_spectral_var <- function(Y_sub) {
  sv <- svd(Y_sub, nu = 0L, nv = 0L)$d
  gmf_spectral_variance(sv, nrow(Y_sub), ncol(Y_sub))
}

# Complex Gavish-Donoho optimal singular-value shrinkage factor
.complex_gd_shrink <- function(d, n, p, phi) {
  if (!length(d)) return(numeric(0))
  m <- max(n, p); beta <- min(n, p) / m
  s_norm <- d / sqrt(m * phi)
  edge <- 1.0 + sqrt(beta)
  out <- numeric(length(d))
  for (i in seq_along(d)) {
    y <- s_norm[i]
    if (y > edge) {
      val <- (y^2 - beta - 1.0)^2 - 4.0 * beta
      out[i] <- if (val > 0) sqrt(val) / y * sqrt(m * phi) else 0.0
    }
  }
  out
}

# Complete Complex Gaussian SVD / PCA (dense complex matrix OR complex_sparse!)
.spectral_complex <- function(y, cap, phi, ic, materialize, center_col, center_row,
                              scale, alpha, null_draws, ncores) {
  is_sp <- inherits(y, "complex_sparse")
  n <- dim(y)[1L]; p <- dim(y)[2L]
  a0 <- n - as.integer(center_col)
  b0 <- p - as.integer(center_row)
  m <- min(a0, b0)
  cap <- min(as.integer(cap), m)

  shift_col <- complex(0); shift_row <- complex(0); sc_vec <- 1.0
  if (is_sp) {
    if (center_row || scale) stop("Row centring/scaling on complex_sparse requires dense conversion.", call. = FALSE)
    if (center_col) {
      shift_col <- complex(real = as.numeric(Matrix::colMeans(y$re)),
                           imaginary = as.numeric(Matrix::colMeans(y$im)))
    }
    energy <- sum(y$re@x^2) + sum(y$im@x^2)
    if (center_col) energy <- max(0.0, energy - n * sum(Mod(shift_col)^2))
  } else {
    z <- y
    if (center_col) {
      shift_col <- colMeans(z)
      z <- sweep(z, 2L, shift_col, "-")
    }
    if (center_row) {
      shift_row <- rowMeans(z)
      z <- sweep(z, 1L, shift_row, "-")
    }
    if (scale) {
      ssq <- colSums(Mod(z)^2)
      sc_raw <- sqrt(ssq / max(1, n - 1))
      active <- is.finite(sc_raw) & sc_raw > 0
      sc_vec <- ifelse(active, sc_raw, 1.0)
      z <- sweep(z, 2L, ifelse(active, 1.0 / sc_vec, 0.0), "*")
    }
    energy <- sum(Mod(z)^2)
  }

  # Estimate circular complex noise variance sigma^2 = E|Z_ij|^2 via Marchenko-Pastur
  disp_method <- "fixed"
  avg <- energy / (as.double(n) * p)
  sp_fallback <- FALSE
  if (is.null(phi)) {
    disp_method <- "complex spectral (beta=2 MP)"
    ri <- unique(round(seq(1, n, length.out = min(256L, n))))
    ci <- unique(round(seq(1, p, length.out = min(256L, p))))
    sub <- if (is_sp) {
      mm <- matrix(complex(real = as.numeric(as.matrix(y$re[ri, ci, drop = FALSE])),
                           imaginary = as.numeric(as.matrix(y$im[ri, ci, drop = FALSE]))),
                   length(ri), length(ci))
      if (center_col) mm <- sweep(mm, 2L, shift_col[ci], "-")
      mm
    } else {
      z[ri, ci, drop = FALSE]
    }
    phi <- .complex_spectral_var(sub) * (as.double(n) * p) / (as.double(a0) * b0)
    if (energy == 0) {
      phi <- 1.0
    } else if (is_sp && (!is.finite(phi) || phi <= 1e-4 * avg)) {
      # Vanishing submatrix median on sparse complex matrix: use residual-energy variance!
      sp_fallback <- TRUE
      disp_method <- "complex sparse residual"
      phi <- avg
    } else {
      phi <- max(phi, 1e-12 * avg)
    }
  }

  # Exact beta=2 complex thresholds on s_k^2 / sigma^2 (equivalent to 2x on D_C = 2/sigma^2 ||R||_F^2)
  s2_thr <- switch(ic,
    prediction = , fgd = gmf_gd_penalty(a0, b0),
    support = (sqrt(a0) + sqrt(b0) + sqrt(-log(alpha)))^2,
    chen_li = max(a0, b0) * log(max(2, m))
  )
  if (null_draws > 0L && ic == "support") {
    edges <- complex_white_edges_cpp(a0, b0, as.integer(null_draws),
                                     seed = sample.int(1e6L, 1L), ncores = ncores)
    j_q <- min(null_draws, ceiling((1.0 - alpha) * (1.0 + null_draws)))
    s2_thr <- sort(edges, partial = j_q)[j_q]
  }
  price_dev <- 2.0 * s2_thr # per-component penalty in scaled complex deviance D_C = 2/phi ||R||^2

  # Compute complex SVD (matrix-free RSpectra on complex_sparse, exact zgesdd svd() on dense!)
  backend <- if (is_sp) "Complex RSpectra (matrix-free 2x2 block)" else "Complex LAPACK zgesdd"
  if (is_sp) {
    take <- min(8L, cap)
    repeat {
      X <- .complex_sparse_svds(y, take = take, center_col = center_col, shift = shift_col)
      if (sp_fallback && length(X$d)) {
        # Refine sparse noise variance from residual energy after removing leading spikes
        k_est <- sum(X$d^2 > phi * s2_thr)
        res_e <- max(1e-12 * energy, energy - sum(X$d[seq_len(k_est)]^2))
        phi <- res_e / max(1.0, as.double(a0) * b0)
      }
      if (!length(X$d) || min(X$d^2) <= phi * s2_thr || take >= cap || length(X$d) < take) break
      take <- min(cap, 2L * take)
    }
  } else {
    X <- svd(z, nu = min(cap, n, p), nv = min(cap, n, p))
  }

  keep <- which(X$d^2 > phi * s2_thr)
  if (length(keep) > cap) keep <- keep[seq_len(cap)]
  k <- length(keep)

  if (k > 0L) {
    d_k <- X$d[keep]
    U_k <- sweep(X$u[, keep, drop = FALSE], 2L, d_k, "*")
    V_k <- X$v[, keep, drop = FALSE]
    cc <- .canonicalize_complex_uv(U_k, V_k)
    U_k <- cc$U; V_k <- cc$V
    d_shr <- .complex_gd_shrink(d_k, a0, b0, phi)
    U_shr <- sweep(X$u[, keep, drop = FALSE], 2L, d_shr, "*")
    V_shr <- X$v[, keep, drop = FALSE]
    cc_s <- .canonicalize_complex_uv(U_shr, V_shr)
    shrunken <- list(U = cc_s$U, V = cc_s$V, d = d_shr, step = 1.0)
    fit_energy <- sum(d_k^2)
  } else {
    d_k <- numeric(0)
    U_k <- matrix(complex(real = 0, imaginary = 0), n, 0L)
    V_k <- matrix(complex(real = 0, imaginary = 0), p, 0L)
    shrunken <- NULL
    fit_energy <- 0.0
  }

  rss <- max(0.0, energy - fit_energy)
  loss <- (2.0 / phi) * rss
  pen <- k * price_dev

  mu_mat <- NULL
  if (materialize && !is_sp) {
    mu_mat <- if (k > 0L) U_k %*% Conj(t(V_k)) else matrix(complex(real = 0, imaginary = 0), n, p)
    if (scale) mu_mat <- sweep(mu_mat, 2L, sc_vec, "*")
    if (center_row) mu_mat <- sweep(mu_mat, 1L, shift_row, "+")
    if (center_col) mu_mat <- sweep(mu_mat, 2L, shift_col, "+")
  }

  list(
    k = k, U = U_k, V = V_k, d = d_k, a = complex(real = 0, imaginary = 0),
    shrunken = shrunken,
    center = if (center_col) shift_col else NULL,
    row_center = if (center_row) shift_row else NULL,
    scale = if (scale) sc_vec else NULL,
    loss = loss, penalty = pen, gic = loss + pen,
    dispersion = phi, dispersion_method = disp_method,
    cap_reached = (k == cap && cap < m),
    eta = mu_mat, mu = mu_mat,
    solver = backend, backend = "cpu_openmp",
    is_complex = TRUE, has_na = FALSE, missing_fraction = 0.0,
    constrained = FALSE, offset = 0
  )
}

# Complex Stagewise Regularised EM-SVD Matrix Completion (MRI k-space / SAR missing entries!)
.spectral_complex_masked <- function(y, cap, phi, ic, materialize, center_col, center_row,
                                     alpha, tol = 1e-5, max_iter = 45L, ncores = 1L) {
  n <- nrow(y); p <- ncol(y)
  obs <- !is.na(y)
  rho <- mean(obs)
  if (rho <= 0) stop("Complex matrix y has no observed entries.", call. = FALSE)
  a0 <- n - as.integer(center_col)
  b0 <- p - as.integer(center_row)
  cap <- min(as.integer(cap), min(a0, b0))

  Y0 <- y; Y0[!obs] <- 0+0i
  shift_col <- complex(0)
  if (center_col) {
    n_c <- colSums(obs)
    shift_col <- ifelse(n_c > 0L, colSums(Y0) / pmax(1L, n_c), 0+0i)
    Y0 <- sweep(Y0, 2L, shift_col, "-")
    Y0[!obs] <- 0+0i
  }

  # Stage 1: Initial pilot complex noise estimate from rescaled zero-filled spectrum
  Y_imp <- Y0 / max(rho, 0.05)
  sv0 <- svd(Y_imp)
  if (is.null(phi)) {
    # Rescale variance from missingness fraction rho (exact E|Y0_ij|^2 = rho * sigma^2!)
    phi_est <- gmf_spectral_variance(sv0$d, n, p) * rho
    phi <- max(phi_est, 1e-12 * mean(Mod(Y0[obs])^2))
    disp_method <- "complex EM-spectral"
  } else {
    disp_method <- "fixed"
  }

  # Effective noise threshold inflated gently for missingness rho (matches real spectral_masked)
  s2_base <- switch(ic,
    prediction = , fgd = gmf_gd_penalty(a0, b0),
    support = (sqrt(a0) + sqrt(b0) + sqrt(-log(alpha)))^2,
    chen_li = max(a0, b0) * log(max(2, min(a0, b0)))
  )

  # Stage 2: Soft-to-hard regularised Complex EM-SVD loop
  k_cur <- 0L; U_k <- matrix(0+0i, n, 0L); V_k <- matrix(0+0i, p, 0L); d_k <- numeric(0)
  prev_rss <- Inf; Y_hat <- matrix(0+0i, n, p)
  for (it in seq_len(max_iter)) {
    sv <- svd(Y_imp)
    # Re-estimate noise variance from observed residuals after warmup if auto
    if (disp_method != "fixed" && it >= 3L && k_cur > 0L) {
      df_eff <- max(1.0, sum(obs) - k_cur * (a0 + b0 - k_cur))
      phi <- max(1e-12, sum(Mod(Y0[obs] - Y_hat[obs])^2) / df_eff)
    }
    thr_cur <- (phi / max(rho, 0.1)) * s2_base
    # On early iterations allow soft shrinkage above 0.7 * threshold to prevent rank collapse
    keep <- which(sv$d^2 > (if (it <= 4L) 0.75 * thr_cur else thr_cur))
    if (length(keep) > cap) keep <- keep[seq_len(cap)]
    k_cur <- length(keep)
    if (k_cur > 0L) {
      d_k <- sv$d[keep]
      # Optimal complex Gavish-Donoho shrinkage for imputation step (kills noise overfitting!)
      d_shr <- if (ic == "prediction") {
        pmax(0.25 * d_k, .complex_gd_shrink(d_k, a0, b0, phi / max(rho, 0.15)))
      } else d_k
      U_k <- sweep(sv$u[, keep, drop = FALSE], 2L, d_shr, "*")
      V_k <- sv$v[, keep, drop = FALSE]
      Y_hat <- U_k %*% Conj(t(V_k))
    } else {
      U_k <- matrix(0+0i, n, 0L); V_k <- matrix(0+0i, p, 0L); d_k <- numeric(0)
      Y_hat <- matrix(0+0i, n, p)
    }
    rss <- sum(Mod(Y0[obs] - Y_hat[obs])^2)
    Y_imp <- Y_hat
    Y_imp[obs] <- Y0[obs]
    if (it >= 6L && abs(prev_rss - rss) <= tol * (1.0 + rss)) break
    prev_rss <- rss
  }

  # Final canonicalisation on converged EM-SVD factors
  if (k_cur > 0L) {
    cc <- .canonicalize_complex_uv(U_k, V_k)
    U_k <- cc$U; V_k <- cc$V
  }
  if (center_col) Y_hat <- sweep(Y_hat, 2L, shift_col, "+")
  loss <- (2.0 / phi) * prev_rss
  pen <- k_cur * 2.0 * s2_base

  list(
    k = k_cur, U = U_k, V = V_k, d = d_k, a = 0+0i,
    center = if (center_col) shift_col else NULL,
    loss = loss, penalty = pen, gic = loss + pen,
    dispersion = phi, dispersion_method = disp_method,
    cap_reached = (k_cur == cap && cap < min(a0, b0)),
    eta = if (materialize) Y_hat else NULL,
    mu = if (materialize) Y_hat else NULL,
    solver = "Complex Stagewise EM-SVD", backend = "cpu_openmp",
    is_complex = TRUE, has_na = TRUE, missing_fraction = mean(!obs),
    constrained = FALSE, offset = 0
  )
}

# General Complex Coordinate-Descent Factorisation (Mixed Real/Nonneg/Shape,
# Modulus L0 Sparsity, Complex Robust Huber / Student-t IRLS, Missing NAs)
.general_complex_gmf <- function(y, family, nn_mode, sp, shape_id, max_rank,
                                 dispersion, ic, alpha, sweeps, cycles, tol,
                                 materialize, ncores) {
  n <- nrow(y); p <- ncol(y)
  obs <- !is.na(y)
  if (!any(obs)) stop("Complex matrix y has no observed entries.", call. = FALSE)
  Y_re <- matrix(Re(y), n, p); Y_im <- matrix(Im(y), n, p)
  Y_re[!obs] <- 0.0; Y_im[!obs] <- 0.0
  W_base <- matrix(as.numeric(obs), n, p)

  ext_type <- if (is.list(family) && !is.null(attr(family, "gmf_ext"))) attr(family, "gmf_ext") else "gaussian"
  is_robust <- ext_type %in% c("student_t", "huber")
  t_df <- if (ext_type == "student_t") as.numeric(family$df %||% 4.0) else 4.0
  hub_k <- if (ext_type == "huber") as.numeric(family$delta %||% 1.345) else 1.345

  # Estimate circular complex noise variance sigma^2 = E|Z_ij|^2
  if (is.null(dispersion)) {
    if (!anyNA(y)) {
      phi <- .complex_spectral_var(y[unique(round(seq(1, n, length.out = min(200L, n)))),
                                     unique(round(seq(1, p, length.out = min(200L, p)))), drop = FALSE])
    } else {
      sv0 <- svd(matrix(complex(real = Y_re, imaginary = Y_im), n, p) / max(mean(obs), 0.1), nu = 0L, nv = 0L)$d
      phi <- gmf_spectral_variance(sv0, n, p) * mean(obs)
    }
    phi <- max(phi, 1e-12 * mean(Y_re[obs]^2 + Y_im[obs]^2))
    disp_method <- "complex spectral"
  } else {
    phi <- as.numeric(dispersion)
    disp_method <- "fixed"
  }

  # Exact beta=2 per-component penalty on D_C = (2/phi) * sum w |R|^2
  # Adjust df slightly when one mode is real/nonnegative (still well-calibrated!)
  s2_thr <- switch(ic,
    prediction = , fgd = gmf_gd_penalty(n, p),
    support = (sqrt(n) + sqrt(p) + sqrt(-log(alpha)))^2,
    chen_li = max(n, p) * log(max(2, min(n, p)))
  )
  comp_pen <- 2.0 * s2_thr
  ll <- log(log(max(3, sum(obs))))
  prices <- c(if (sp[1L]) 2.0 * log(n) * ll else 0.0,
              if (sp[2L]) 2.0 * log(p) * ll else 0.0)

  cap <- min(as.integer(max_rank), min(n, p))
  U_re <- matrix(0.0, n, 0L); U_im <- matrix(0.0, n, 0L)
  V_re <- matrix(0.0, p, 0L); V_im <- matrix(0.0, p, 0L)
  R_re <- Y_re; R_im <- Y_im
  W_cur <- W_base
  best_loss <- (2.0 / phi) * sum(W_base * (R_re^2 + R_im^2))
  best_gic <- best_loss

  for (step in seq_len(cap)) {
    # Propose new rank-1 complex component from leading singular triple of weighted residual
    Rw <- matrix(complex(real = W_cur * R_re, imaginary = W_cur * R_im), n, p)
    sv1 <- svd(Rw, nu = 1L, nv = 1L)
    if (!length(sv1$d) || sv1$d[1L] <= 1e-12) break
    u1 <- sv1$u[, 1L] * sv1$d[1L]
    v1 <- sv1$v[, 1L]
    # Align phase so real/nonnegative mode starts with maximal positive real energy!
    if (nn_mode[1L] && !nn_mode[2L]) {
      ang <- Arg(sum(u1))
      u1 <- u1 * exp(-1i * ang); v1 <- v1 * exp(-1i * ang)
      if (sum(pmax(0, Re(u1))^2) < sum(pmax(0, -Re(u1))^2)) { u1 <- -u1; v1 <- -v1 }
      u1 <- complex(real = pmax(0, Re(u1)), imaginary = 0)
    } else if (nn_mode[2L] && !nn_mode[1L]) {
      ang <- Arg(sum(v1))
      u1 <- u1 * exp(-1i * ang); v1 <- v1 * exp(-1i * ang)
      if (sum(pmax(0, Re(v1))^2) < sum(pmax(0, -Re(v1))^2)) { u1 <- -u1; v1 <- -v1 }
      v1 <- complex(real = pmax(0, Re(v1)), imaginary = 0)
    } else if (all(nn_mode)) {
      u1 <- complex(real = Mod(u1), imaginary = 0)
      v1 <- complex(real = Mod(v1), imaginary = 0)
    }

    Ur_try <- cbind(U_re, Re(u1)); Ui_try <- cbind(U_im, Im(u1))
    Vr_try <- cbind(V_re, Re(v1)); Vi_try <- cbind(V_im, Im(v1))

    # Refine jointly via compiled OpenMP complex coordinate sweeps (+ robust IRLS if enabled)
    W_try <- W_cur
    res <- NULL
    for (sw in seq_len(max(2L, sweeps))) {
      res <- complex_coordinate_sweep_cpp(
        Y_re, Y_im, W_try, Ur_try, Ui_try, Vr_try, Vi_try,
        phi = phi, prices = prices, nn_mode = nn_mode,
        shape_mode = shape_id, cycles = cycles, ncores = ncores
      )
      Ur_try <- res$U_re; Ui_try <- res$U_im
      Vr_try <- res$V_re; Vi_try <- res$V_im
      if (is_robust) {
        r2 <- res$R_re^2 + res$R_im^2
        if (ext_type == "student_t") {
          W_try <- W_base * (t_df + 2.0) / (t_df + 2.0 * r2 / max(phi, 1e-12))
        } else {
          rmag <- sqrt(r2 / max(phi / 2.0, 1e-12))
          W_try <- W_base * ifelse(rmag <= hub_k, 1.0, hub_k / pmax(rmag, 1e-12))
        }
      }
    }

    k_try <- ncol(Ur_try)
    # Count active support entries for sparse penalty
    n_act_u <- if (sp[1L]) sum((Ur_try^2 + Ui_try^2) > 0) else 0L
    n_act_v <- if (sp[2L]) sum((Vr_try^2 + Vi_try^2) > 0) else 0L
    pen_try <- k_try * comp_pen + n_act_u * prices[1L] + n_act_v * prices[2L]
    # Use robust complex loss for acceptance when robust family is selected
    loss_try <- if (ext_type == "student_t") {
      sum(W_base * (t_df + 2.0) * log1p(2.0 * (res$R_re^2 + res$R_im^2) / (t_df * phi)))
    } else if (ext_type == "huber") {
      r_s <- sqrt((res$R_re^2 + res$R_im^2) / max(phi / 2.0, 1e-12))
      sum(W_base * ifelse(r_s <= hub_k, r_s^2, 2.0 * hub_k * r_s - hub_k^2))
    } else {
      res$loss
    }
    gic_try <- loss_try + pen_try

    if (gic_try < best_gic - 1e-6 * (1.0 + abs(best_gic))) {
      U_re <- Ur_try; U_im <- Ui_try
      V_re <- Vr_try; V_im <- Vi_try
      R_re <- res$R_re; R_im <- res$R_im
      W_cur <- W_try
      best_loss <- loss_try; best_gic <- gic_try
    } else {
      break
    }
  }

  k_fin <- ncol(U_re)
  U_c <- matrix(complex(real = U_re, imaginary = U_im), n, k_fin)
  V_c <- matrix(complex(real = V_re, imaginary = V_im), p, k_fin)
  mu_mat <- if (materialize) {
    if (k_fin > 0L) U_c %*% Conj(t(V_c)) else matrix(0+0i, n, p)
  } else NULL

  list(
    k = k_fin, U = U_c, V = V_c, a = 0+0i,
    loss = best_loss, penalty = best_gic - best_loss, gic = best_gic,
    dispersion = phi, dispersion_method = disp_method,
    cap_reached = (k_fin == cap && cap < min(n, p)),
    eta = mu_mat, mu = mu_mat,
    solver = if (is_robust) paste0("Complex Robust IRLS (", ext_type, ")") else "Complex Compiled Fisher",
    backend = "cpu_openmp",
    is_complex = TRUE, has_na = anyNA(y), missing_fraction = mean(!obs),
    constrained = any(nn_mode), offset = 0
  )
}

# Master dispatcher for complex matrices inside gmf()
.gmf_complex <- function(y, family, nonnegative, sparse, max_rank, dispersion,
                         ic, alpha, null_draws, sweeps, cycles, tol,
                         column_intercept, row_intercept, center, scale,
                         materialize, ncores, shape) {
  is_sp <- inherits(y, "complex_sparse")
  d <- dim(y)
  if (length(d) != 2L || min(d) < 2L) stop("Supply a complex matrix with at least 2 rows and columns.", call. = FALSE)
  n <- d[1L]; p <- d[2L]
  nn_mode <- .parse_nonneg(nonnegative)
  sp <- .parse_sparse(sparse)
  sh <- .parse_shape(shape)
  if (!is.null(center)) {
    cen <- .parse_center(center)
    center_col <- cen[1L]; center_row <- cen[2L]
  } else {
    center_col <- isTRUE(column_intercept); center_row <- isTRUE(row_intercept)
  }
  if (is.null(max_rank)) max_rank <- min(n, p)
  if (is.null(materialize)) materialize <- !is_sp

  ext_type <- if (is.list(family) && !is.null(attr(family, "gmf_ext"))) attr(family, "gmf_ext") else "gaussian"
  if (is.function(family)) family <- family()
  is_gauss_svd <- identical(ext_type, "gaussian") && inherits(family, "family") &&
    identical(family$family, "gaussian") && !any(nn_mode) && !any(sp) && !any(sh$id > 0L)

  has_na <- if (is_sp) FALSE else anyNA(y)
  if (is_gauss_svd) {
    ans <- if (has_na) {
      .spectral_complex_masked(y, max_rank, dispersion, ic, materialize,
                               center_col, center_row, alpha, tol = tol, ncores = ncores)
    } else {
      .spectral_complex(y, max_rank, dispersion, ic, materialize,
                        center_col, center_row, scale, alpha, null_draws, ncores)
    }
  } else {
    if (is_sp) y <- as.matrix(y)
    ans <- .general_complex_gmf(y, family, nn_mode, sp, sh$id, max_rank,
                                dispersion, ic, alpha, sweeps, cycles, tol,
                                materialize, ncores)
  }

  ans$family <- if (inherits(family, "family")) family else list(family = paste0("complex_", ext_type), link = "identity")
  ans$criterion <- ic; ans$alpha <- alpha
  ans$sparse <- unname(sp); ans$nonnegative_mode <- unname(nn_mode)
  ans$shape <- sh$names; ans$max_rank <- max_rank; ans$ncores <- ncores
  ans$column_intercept <- center_col; ans$row_intercept <- center_row
  class(ans) <- "autoGMF"
  ans
}

#' Phase-Aware Complex NMF & Multichannel Complex IS-NMF for Audio Source Separation
#'
#' Fits single-channel complex NMF (\code{F x T} complex STFT matrix) or
#' multichannel complex spatial--spectral Itakura--Saito NMF (\code{F x T x M}
#' complex microphone-array STFT tensor; Ozerov & Fevotte 2010) in compiled
#' OpenMP C++17. Supports scale-invariant Complex Generalised KL (\code{"kl"},
#' default), exact circular complex Gaussian Itakura--Saito (\code{"is"}), and
#' Kameoka et al. phase-aware Euclidean MM (\code{"euclidean"}), automatically
#' selecting the source count when \code{k = NULL} and returning exact
#' complex Wiener-separated source spectrograms ready for
#' \code{\link{istft_signal}}.
#'
#' @param y Complex \code{F x T} STFT spectrogram matrix or \code{F x T x M}
#'   multichannel complex STFT array (from \code{\link{stft_matrix}}).
#' @param k Optional fixed number of sources. When \code{NULL} (default),
#'   automatically selects the source count via \code{ic} (using calibrated
#'   Complex Itakura--Saito deviance-gain pruning on multichannel ILRMA arrays,
#'   or spectral thresholding on mono spectrograms).
#' @param loss Divergence family for mono \code{F x T} input: \code{"kl"}
#'   (scale-invariant generalised KL + Wiener filter, default),
#'   \code{"is"} (exact circular complex Gaussian Itakura--Saito NMF), or
#'   \code{"euclidean"} (Kameoka et al. phase-aware complex Euclidean MM).
#'   For multichannel \code{F x T x M} input, \code{method = "ilrma"} (default
#'   when \code{k <= M} or \code{k = NULL}) runs AuxIVA-warm-started
#'   Independent Low-Rank Matrix Analysis (Kitamura et al. 2016) with automatic
#'   source-count inference, while \code{method = "mnmf"} (used automatically
#'   when underdetermined \code{k > M}) runs exact Multichannel Complex
#'   Spatial--Spectral IS-NMF EM (Duong et al. 2010; Ozerov & Fevotte 2010).
#' @param method Multichannel algorithm: \code{"auto"} (default: ILRMA when
#'   \code{is.null(k)} or \code{k <= M}, MNMF when \code{k > M}),
#'   \code{"ilrma"}, or \code{"mnmf"}.
#' @param n_basis Number of NMF spectral bases per source inside multichannel
#'   ILRMA (default \code{2L}; captures broadband FM sweeps and speech).
#' @param max_rank Maximum candidate source count when \code{k = NULL} (default
#'   \code{16L}).
#' @param ic Automatic rank criterion: \code{"prediction"} (default),
#'   \code{"support"}, or \code{"bic"}.
#' @param l1_h Nonnegative temporal \eqn{\ell_1} sparsity on activations
#'   \code{H} (default \code{0}).
#' @param l2_w Small ridge stabiliser on spectral templates \code{W} (default
#'   \code{1e-6}).
#' @param max_iter Maximum MM / EM iterations (default \code{150L} mono,
#'   \code{60L} multichannel).
#' @param tol Relative objective tolerance (default \code{1e-5}).
#' @param return_sources Logical; return list of \code{k} separated complex
#'   source spectrograms \code{sources} (default \code{TRUE}).
#' @param ncores Number of OpenMP threads.
#' @return An object of class \code{"autoGMF_cnmf"} with nonnegative spectral
#'   templates \code{W} (\code{F x k}), temporal activations \code{H}
#'   (\code{k x T}), separated complex spectrograms \code{sources}, selected
#'   source count \code{k}, residual \code{rss}, \code{loss}, and
#'   \code{iterations}.
#' @example examples/complex_gmf.R
#' @export
complex_nmf <- function(y, k = NULL, loss = c("kl", "is", "euclidean"),
                        method = c("auto", "ilrma", "mnmf"), n_basis = 2L,
                        max_rank = 16L, ic = c("prediction", "support", "bic"),
                        l1_h = 0.0, l2_w = 1e-6, max_iter = NULL, tol = 1e-5,
                        return_sources = TRUE, ncores = NULL) {
  loss <- match.arg(loss)
  method <- match.arg(method)
  ic <- match.arg(ic)
  d <- dim(y)
  if (!is.complex(y) || is.null(d) || !(length(d) %in% c(2L, 3L))) {
    stop("complex_nmf() requires a complex F x T matrix or F x T x M array.", call. = FALSE)
  }
  is_mc <- (length(d) == 3L)
  if (is.null(ncores)) ncores <- .default_ncores()
  ncores <- as.integer(ncores)
  F_n <- d[1L]; T_n <- d[2L]
  M_n <- if (is_mc) d[3L] else 1L

  # Fast path: Multichannel AuxIVA-warm-started OverILRMA (Ono 2011; Kitamura et al. 2016;
  # Scheibler & Ono 2019). Handles determined & overdetermined cocktail-party unmixing
  # (K <= M, e.g. 10+ simultaneous sources!) AND automatically infers the exact source count k
  # via beta = 2 Complex Wishart / Marchenko-Pastur spatial-covariance eigenvalue screening!
  use_ilrma <- is_mc && (method == "ilrma" || (method == "auto" && (is.null(k) || as.integer(k) <= M_n)))
  if (use_ilrma) {
    mit <- if (is.null(max_iter)) 60L else as.integer(max_iter)
    B_use <- max(1L, as.integer(n_basis))

    # Step 1: Exact beta = 2 Complex Wishart spatial-covariance source-count inference!
    # At each frequency bin f, C_f = (1/T) Y_f Y_f^H has M eigenvalues; pure isotropic
    # complex Gaussian sensor noise has bulk spread <= ((1 + sqrt(M/T) + t_a)/(1 - sqrt(M/T)))^2.
    # Sources vocalising in any frequency sub-band produce massive spikes in the upper
    # frequency quantile (q95) of lambda_{f,k} / lambda_{f,M}!
    ev_f <- matrix(0.0, F_n, M_n)
    for (f in seq_len(F_n)) {
      Yf <- t(y[f, , ]) # M x T
      Cf <- (Yf %*% Conj(t(Yf))) / T_n
      ev_f[f, ] <- pmax(0.0, Re(eigen(Cf, symmetric = TRUE, only.values = TRUE)$values))
    }
    sig_f <- pmax(ev_f[, M_n], 1e-18 * mean(ev_f))
    rat_f <- ev_f / sig_f
    q95_rat <- apply(rat_f, 2L, stats::quantile, probs = 0.96, names = FALSE)
    # Exact beta = 2 Complex Wishart upper-to-lower bulk edge ratio + finite-sample tail
    g_mt <- sqrt(as.double(M_n) / max(2.0, as.double(T_n)))
    t_tail <- sqrt(log(max(2.0, as.double(F_n) / 0.05)) / max(2.0, as.double(T_n)))
    mp_ratio_edge <- ((1.0 + g_mt + t_tail) / max(0.25, 1.0 - g_mt))^2
    thr_ratio <- switch(ic,
      prediction = 1.0 * mp_ratio_edge,
      support    = 1.25 * mp_ratio_edge,
      bic        = 1.1 * mp_ratio_edge
    )

    if (is.null(k)) {
      k_wishart <- sum(q95_rat > thr_ratio)
      k_sel <- max(1L, min(as.integer(max_rank), M_n, as.integer(k_wishart)))
    } else {
      k_sel <- max(1L, min(M_n, as.integer(k)))
    }

    # Step 2: Run full M x M frequency-balanced AuxIVA-warm-started ILRMA directly on raw
    # undistorted M-microphone STFT (localized microphones provide a natural spatial warm
    # start and preserve 100% of broadband phase & per-frequency steering freedom!).
    proj_mat <- matrix(0 + 0i, F_n, M_n)
    proj_mat[, 1L] <- 1.0 + 0i
    res <- complex_ilrma_cpp(
      Y_re_arr = as.numeric(Re(y)), Y_im_arr = as.numeric(Im(y)),
      dims_in = as.integer(c(F_n, T_n, M_n)),
      proj_re = Re(proj_mat), proj_im = Im(proj_mat),
      k_sig = as.integer(M_n), n_basis = B_use,
      max_iter = mit, tol = as.numeric(tol), ncores = ncores
    )

    # Step 3: Exact physical source-space consolidation (M -> k_sel)!
    # When M > k_sel (overdetermined array), extra demixing slots either hold flat stationary
    # sensor noise OR split sub-bands/harmonics of the SAME physical emitter (which share the
    # exact frequency-invariant spatial amplitude fingerprint G_spatial[:, i] across all M mics!).
    # Iteratively merge the pair with highest spatial-fingerprint cosine (if > 0.96, summing their
    # complex projection-back spectrograms to reunite split harmonics with exact phase!), else
    # drop the channel with lowest non-stationarity/energy score until exact k_sel remain!
    S_cur <- lapply(seq_len(M_n), function(q) {
      matrix(complex(real = res$sources_re[[q]], imaginary = res$sources_im[[q]]), F_n, T_n)
    })
    W_cur <- res$W # F x M
    H_cur <- res$H # M x T
    G_cur <- res$G_spatial # M x M (unit-norm spatial mic-amplitude fingerprints)
    ae_cur <- as.numeric(res$array_energy)
    cv2_cur <- as.numeric(res$temporal_cv2)

    while (length(S_cur) > k_sel) {
      # Spatial-location cosine similarity matrix G^T G
      Cos_g <- crossprod(G_cur)
      diag(Cos_g) <- -Inf
      max_cos <- max(Cos_g)
      if (is.finite(max_cos) && max_cos > 0.96) {
        ij <- which(Cos_g == max_cos, arr.ind = TRUE)[1L, ]
        i1 <- ij[1L]; i2 <- ij[2L]
        keep_i <- if (ae_cur[i1] >= ae_cur[i2]) i1 else i2
        drop_i <- if (keep_i == i1) i2 else i1
        # Exact linear complex sum reunites fundamental + harmonic from the same 3D source!
        S_cur[[keep_i]] <- S_cur[[keep_i]] + S_cur[[drop_i]]
        W_cur[, keep_i] <- sqrt(W_cur[, keep_i]^2 + W_cur[, drop_i]^2)
        H_cur[keep_i, ] <- sqrt(H_cur[keep_i, ]^2 + H_cur[drop_i, ]^2)
        g_new <- sqrt(ae_cur[keep_i] * G_cur[, keep_i]^2 + ae_cur[drop_i] * G_cur[, drop_i]^2)
        G_cur[, keep_i] <- g_new / max(1e-18, sqrt(sum(g_new^2)))
        ae_cur[keep_i] <- ae_cur[keep_i] + ae_cur[drop_i]
        cv2_cur[keep_i] <- max(cv2_cur[keep_i], cv2_cur[drop_i])
        S_cur <- S_cur[-drop_i]
        W_cur <- W_cur[, -drop_i, drop = FALSE]
        H_cur <- H_cur[-drop_i, , drop = FALSE]
        G_cur <- G_cur[, -drop_i, drop = FALSE]
        ae_cur <- ae_cur[-drop_i]
        cv2_cur <- cv2_cur[-drop_i]
      } else {
        # Drop pure stationary/weakest residual channel using combined energy x non-stationarity
        score <- ae_cur * pmax(cv2_cur, 0.05)
        drop_i <- which.min(score)
        S_cur <- S_cur[-drop_i]
        W_cur <- W_cur[, -drop_i, drop = FALSE]
        H_cur <- H_cur[-drop_i, , drop = FALSE]
        G_cur <- G_cur[, -drop_i, drop = FALSE]
        ae_cur <- ae_cur[-drop_i]
        cv2_cur <- cv2_cur[-drop_i]
      }
    }

    ord_sig <- order(ae_cur, decreasing = TRUE)
    sources <- if (isTRUE(return_sources)) S_cur[ord_sig] else NULL
    return(structure(list(
      k = k_sel, W = W_cur[, ord_sig, drop = FALSE], H = H_cur[ord_sig, , drop = FALSE],
      sources = sources, rss = NA_real_, iterations = res$iterations,
      loss = "multichannel_overilrma", ic = ic, ncores = ncores,
      spatial_eigen_q95 = q95_rat, wishart_threshold = thr_ratio,
      channel_diagnostics = data.frame(
        rank = seq_len(M_n),
        wishart_q96_ratio = q95_rat,
        wishart_threshold = thr_ratio,
        selected = seq_len(M_n) <= k_sel
      )
    ), class = "autoGMF_cnmf"))
  }

  Y_mag <- if (is_mc) apply(Mod(y), c(1L, 2L), mean) else Mod(y)

  if (is.null(k)) {
    sv_m <- svd(Y_mag, nu = 0L, nv = 0L)$d
    phi_m <- gmf_spectral_variance(sv_m, F_n, T_n)
    thr_m <- switch(ic,
      prediction = gmf_gd_penalty(F_n, T_n),
      support = (sqrt(F_n) + sqrt(T_n) + sqrt(-log(0.05)))^2,
      bic = max(F_n, T_n) * log(min(F_n, T_n))
    )
    k <- sum(sv_m^2 > phi_m * thr_m)
    k <- max(1L, min(as.integer(max_rank), as.integer(k)))
  } else {
    k <- max(1L, as.integer(k))
  }

  # Deterministic Successive Projection Algorithm (SPA; Gillis & Vavasis 2014)
  # Selects k maximally distinct high-energy spectral frames -> prevents merging distinct
  # broadband FM & narrowband CF acoustic sources into duplicate templates!
  V_init <- if (is_mc || loss == "is") Y_mag^2 else Y_mag
  W0 <- matrix(0.0, F_n, k)
  # Work on column-normalised high-energy frames (top 40% energy frames to avoid picking pure noise)
  col_e <- colSums(V_init^2)
  e_cut <- stats::quantile(col_e, 0.60, names = FALSE)
  cand_t <- which(col_e >= max(e_cut, 1e-15))
  if (length(cand_t) < k) cand_t <- seq_len(T_n)
  R_spa <- V_init[, cand_t, drop = FALSE]
  # Lightly compress dynamic range (sqrt) inside SPA only so quiet wideband FM calls compete fairly with loud CF peaks!
  R_spa <- sqrt(pmax(R_spa, 0))
  for (q in seq_len(k)) {
    norms <- colSums(R_spa^2)
    best_j <- which.max(norms)
    if (norms[best_j] <= 1e-18) {
      W0[, q] <- 1.0 / sqrt(F_n)
    } else {
      t_sel <- cand_t[best_j]
      w_q <- pmax(V_init[, t_sel], 0)
      w_q <- w_q / max(1e-12, sqrt(sum(w_q^2)))
      W0[, q] <- w_q
      # Orthogonal projection on R_spa
      u_q <- R_spa[, best_j]
      u_q <- u_q / sqrt(sum(u_q^2))
      R_spa <- R_spa - outer(u_q, as.numeric(crossprod(u_q, R_spa)))
    }
  }
  W0[W0 < 1e-3 * max(W0)] <- 1e-3 * max(W0)
  # Initialise H0 via nonnegative projection W0^T V_init
  H0 <- pmax(crossprod(W0, V_init), 1e-3 * mean(V_init))

  if (is_mc) {
    # Spatial-feature initialisation across ALL M microphones!
    # Directional point sources separate cleanly by inter-mic amplitude & phase ratios
    # even when broadband FM chirps overlap narrowband CF calls in frequency!
    M_n <- d[3L]
    P_tot <- apply(Mod(y)^2, c(1L, 2L), mean)
    p_thr <- stats::quantile(P_tot, 0.88, names = FALSE)
    hi_idx <- which(P_tot >= max(p_thr, 1e-15))
    W_mc <- NULL; H_mc <- NULL
    if (length(hi_idx) >= max(10L * k, 40L) && M_n >= 2L) {
      # Frequency-invariant spatial descriptor per loud TF bin:
      # normalised inter-microphone amplitude profile |y_m|/||y|| plus frequency-normalised TDOA!
      # Avoids raw phase wrapping across broadband FM sweeps (20 -> 90 kHz).
      Y_flat <- matrix(y, nrow = F_n * T_n, ncol = M_n)
      Y_hi <- Y_flat[hi_idx, , drop = FALSE]
      nrm_hi <- pmax(sqrt(rowSums(Mod(Y_hi)^2)), 1e-12)
      A_feat <- Mod(Y_hi) / nrm_hi
      f_bins <- ((hi_idx - 1L) %% F_n) + 1L
      ref_ph <- Y_hi[, 1L] / pmax(Mod(Y_hi[, 1L]), 1e-12)
      Y_al <- Y_hi * Conj(ref_ph)
      tdoa_feat <- matrix(Arg(Y_al[, -1L, drop = FALSE]), nrow = nrow(Y_hi)) / pmax(f_bins / F_n, 0.15)
      tdoa_feat[tdoa_feat < -3.0] <- -3.0
      tdoa_feat[tdoa_feat >  3.0] <-  3.0
      feat <- cbind(A_feat, 0.25 * tdoa_feat / 6.0)
      # Deterministic k-means via furthest-point initial centres (no RNG state mutation!)
      n_h <- nrow(feat)
      cen_idx <- integer(k)
      cen_idx[1L] <- which.max(rowSums(A_feat^2))
      if (k > 1L) {
        for (q in 2:k) {
          d_min <- rep(Inf, n_h)
          for (prev in seq_len(q - 1L)) {
            dq <- rowSums(sweep(feat, 2L, feat[cen_idx[prev], ], "-")^2)
            d_min <- pmin(d_min, dq)
          }
          cen_idx[q] <- which.max(d_min)
        }
      }
      km <- suppressWarnings(try(stats::kmeans(feat, centers = feat[cen_idx, , drop = FALSE], iter.max = 40L), silent = TRUE))
      if (!inherits(km, "try-error")) {
        # Assign every loud TF bin to its spatial cluster and extract rank-1 (W_k, H_k)
        W_mc <- matrix(1e-6, F_n, k)
        H_mc <- matrix(1e-6, k, T_n)
        for (q in seq_len(k)) {
          M_q <- matrix(0.0, F_n, T_n)
          sel_q <- hi_idx[km$cluster == q]
          if (length(sel_q)) M_q[sel_q] <- P_tot[sel_q]
          sv_q <- try(svd(sqrt(M_q), nu = 1L, nv = 1L), silent = TRUE)
          if (!inherits(sv_q, "try-error") && length(sv_q$d) && sv_q$d[1L] > 1e-12) {
            W_mc[, q] <- pmax(abs(sv_q$u[, 1L])^2 * sv_q$d[1L], 1e-6)
            H_mc[q, ] <- pmax(abs(sv_q$v[, 1L])^2 * sv_q$d[1L], 1e-6)
          } else {
            W_mc[, q] <- pmax(W0[, q], 1e-6)
            H_mc[q, ] <- pmax(H0[q, ], 1e-6)
          }
        }
      }
    }
    if (is.null(W_mc)) {
      W_mc <- pmax(W0, 1e-6); H_mc <- pmax(H0, 1e-6)
    }
    mit <- if (is.null(max_iter)) 40L else as.integer(max_iter)
    res <- complex_mnmf_em_cpp(
      Y_re_arr = as.numeric(Re(y)), Y_im_arr = as.numeric(Im(y)),
      dims_in = as.integer(d), W0 = W_mc, H0 = H_mc,
      max_iter = mit, tol = as.numeric(tol), ncores = ncores
    )
    loss_lbl <- "multichannel_is"
    rss_val <- NA_real_
  } else {
    mit <- if (is.null(max_iter)) 150L else as.integer(max_iter)
    loss_id <- match(loss, c("kl", "is", "euclidean")) - 1L
    res <- complex_nmf_mm_cpp(
      Y_re = Re(y), Y_im = Im(y), W0 = W0, H0 = H0,
      loss_type = as.integer(loss_id), l1_h = as.numeric(l1_h),
      l2_w = as.numeric(l2_w), max_iter = mit, tol = as.numeric(tol),
      return_sources = isTRUE(return_sources), ncores = ncores
    )
    # Deterministic second start: evenly-spread Gabor templates (+ 1 broadband ambient template
    # when k >= 3) prevents local minima when broadband FM chirps overlap narrowband CF peaks!
    if (loss_id %in% c(0L, 1L) && k >= 2L) {
      f_grid <- seq(0, 1, length.out = F_n)
      k_band <- if (k >= 3L) k - 1L else k
      ctrs <- seq(0.12, 0.88, length.out = k_band)
      W_alt <- sapply(ctrs, function(c0) exp(-0.5 * ((f_grid - c0) / (0.45 / k_band))^2) + 0.02)
      if (k >= 3L) W_alt <- cbind(W_alt, rep(1.0, F_n))
      W_alt <- sweep(W_alt, 2L, sqrt(colSums(W_alt^2)), "/")
      H_alt <- pmax(crossprod(W_alt, V_init), 1e-3 * mean(V_init))
      res2 <- complex_nmf_mm_cpp(
        Y_re = Re(y), Y_im = Im(y), W0 = W_alt, H0 = H_alt,
        loss_type = as.integer(loss_id), l1_h = as.numeric(l1_h),
        l2_w = as.numeric(l2_w), max_iter = mit, tol = as.numeric(tol),
        return_sources = isTRUE(return_sources), ncores = ncores
      )
      if (is.finite(res2$rss) && res2$rss < res$rss) res <- res2
    }
    loss_lbl <- loss
    rss_val <- res$rss
  }

  sources <- NULL
  if (isTRUE(return_sources) || is_mc) {
    sources <- lapply(seq_len(k), function(q) {
      matrix(complex(real = res$sources_re[[q]], imaginary = res$sources_im[[q]]), F_n, T_n)
    })
  }

  structure(list(
    k = k, W = res$W, H = res$H, sources = sources,
    rss = rss_val, iterations = res$iterations,
    loss = loss_lbl, ic = ic, ncores = ncores
  ), class = "autoGMF_cnmf")
}

#' @export
print.autoGMF_cnmf <- function(x, ...) {
  cat(sprintf("autoGMF Phase-Aware Complex NMF [%d x %d, k = %d sources, %d MM iters]\n",
              nrow(x$W), ncol(x$H), x$k, x$iterations))
  cat(sprintf("  Complex residual RSS: %.4g\n", x$rss))
  invisible(x)
}

# Complex Split-Sample Universal Inference Helper for validate_terms()
.validate_complex_gmf <- function(object, y, alpha = 0.05, control = "FWER",
                                  weights = NULL, null = "auto") {
  n <- nrow(object$U); p <- nrow(object$V)
  k <- object$k
  if (k == 0L) return(data.frame(term = integer(0), gain = numeric(0), log_e = numeric(0),
                                 e_value = numeric(0), p_value = numeric(0), confirmed = logical(0)))
  obs <- !is.na(y)
  n_obs <- sum(obs)
  eta_full <- predict.autoGMF(object, type = "link")
  rss_full <- sum(Mod(y[obs] - eta_full[obs])^2)
  phi <- object$dispersion
  unknown_scale <- (null == "scale") || (null == "auto" && !identical(object$dispersion_method, "fixed"))
  if (is.null(weights)) weights <- rep(1.0 / k, k)

  gain <- numeric(k); log_e <- numeric(k)
  for (i in seq_len(k)) {
    term_i <- tcrossprod(object$U[, i], Conj(object$V[, i]))
    if (!is.null(object$scale) && length(object$scale) > 1L) term_i <- sweep(term_i, 2L, object$scale, "*")
    eta_m <- eta_full - term_i
    rss_m <- sum(Mod(y[obs] - eta_m[obs])^2)
    gain[i] <- (2.0 / phi) * (rss_m - rss_full)
    if (unknown_scale) {
      # Exact circular complex normal profile null log-likelihood (2*n_obs real df -> n_obs complex!)
      # log p_full - sup_{s2} log p_null = n_obs * (log(rss_m / (n_obs * phi)) + 1) - rss_full / phi
      phi_null <- max(rss_m / n_obs, 1e-30)
      log_e[i] <- n_obs * log(phi_null / phi) + n_obs - rss_full / phi
    } else {
      log_e[i] <- (rss_m - rss_full) / phi
    }
  }
  e_val <- exp(pmin(log_e, 700))
  p_val <- pmin(1.0, 1.0 / pmax(e_val, 1e-300))
  if (control == "FWER") {
    thr <- log(1.0 / (alpha * weights))
    conf <- log_e >= thr
    adj <- pmin(1.0, 1.0 / pmax(weights * e_val, 1e-300))
  } else {
    ord <- order(weights * e_val, decreasing = TRUE)
    r_pass <- which((weights * e_val)[ord] >= seq_len(k) / (alpha * k))
    r_max <- if (length(r_pass)) max(r_pass) else 0L
    conf <- logical(k)
    if (r_max > 0L) conf[ord[seq_len(r_max)]] <- TRUE
    adj <- pmin(1.0, k / pmax(seq_len(k) * (weights * e_val)[ord], 1e-300))
    adj[ord] <- rev(cummin(rev(adj)))
    thr <- rep(log(max(1L, r_max) / (alpha * k)), k)
  }
  data.frame(term = seq_len(k), gain = gain, deviance_drop = gain,
             log_e = log_e, e_value = e_val, p_value = p_val,
             adjusted = adj, threshold = thr, confirmed = conf,
             predictive = gain > 0,
             method = if (unknown_scale) "complex scale" else "complex fixed")
}
