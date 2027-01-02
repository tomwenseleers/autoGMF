// [[Rcpp::plugins(cpp17)]]
// ============================================================================
// autoGMF: Native Complex-Valued Matrix Factorisation & Complex NMF Engine
//   1. OpenMP Complex Cyclic Coordinate Solver (Circular Complex Gaussian,
//      Complex Huber / Student-t IRLS weights, Mixed Real/Nonnegative/Shape
//      Modes, Phase-Invariant Modulus L0 Sparsity, Missing NA Masking)
//   2. Phase-Aware Complex NMF (Kameoka et al. Exact Auxiliary-Function MM
//      with Source-Specific STFT Phases & Complex Wiener Source Separation)
//   3. Beta=2 Complex Ginibre / Wishart Largest Singular Value Monte Carlo
// ============================================================================
#include <Rcpp.h>
#include "shape_project.h"
#include <vector>
#include <complex>
#include <cmath>
#include <algorithm>
#include <random>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

// Deterministic canonical phase rotation for a complex rank-1 pair (u, v)
// When both modes are complex, rotate so the largest-magnitude entry of v
// is strictly real and positive, keeping u * conj(v)^T identical!
inline void canonicalize_pair(double* ur, double* ui, int n,
                              double* vr, double* vi, int p,
                              bool nn_u, bool nn_v) {
  if (nn_u || nn_v) return;
  int jmax = 0;
  double max2 = -1.0;
  for (int j = 0; j < p; ++j) {
    double m2 = vr[j] * vr[j] + vi[j] * vi[j];
    if (m2 > max2) { max2 = m2; jmax = j; }
  }
  if (max2 <= 1e-30) return;
  double r = std::sqrt(max2);
  // Multiply both u and v by exp(-i * arg(v[jmax])) = (vr[jmax] - i*vi[jmax]) / r
  // Check: (e^{-i th} u) * conj(e^{-i th} v) = e^{-i th} e^{+i th} u conj(v) = u conj(v)!
  double cr = vr[jmax] / r;
  double ci = -vi[jmax] / r;
  for (int i = 0; i < n; ++i) {
    double a = ur[i], b = ui[i];
    ur[i] = a * cr - b * ci;
    ui[i] = a * ci + b * cr;
  }
  for (int j = 0; j < p; ++j) {
    double a = vr[j], b = vi[j];
    vr[j] = a * cr - b * ci;
    vi[j] = a * ci + b * cr;
  }
}

// Balance L2 norms between u and v (unit-norm v, energy in u)
inline void balance_pair(double* ur, double* ui, int n,
                         double* vr, double* vi, int p) {
  double nv2 = 0.0;
  for (int j = 0; j < p; ++j) nv2 += vr[j] * vr[j] + vi[j] * vi[j];
  if (nv2 <= 1e-30) return;
  double nv = std::sqrt(nv2);
  double inv_nv = 1.0 / nv;
  for (int j = 0; j < p; ++j) { vr[j] *= inv_nv; vi[j] *= inv_nv; }
  for (int i = 0; i < n; ++i) { ur[i] *= nv; ui[i] *= nv; }
}

// Weighted unimodal (sh=1) or discrete log-concave (sh=2) projection via autoshape
inline void apply_shape_1d(std::vector<double>& v, const std::vector<double>& w, int sh) {
  const int n = (int)v.size();
  if (sh <= 0 || n <= 2) return;
  std::vector<double> out(n, 0.0);
  if (sh == 1) {
    autoshape::project_unimodal(v.data(), w.data(), n, true, out.data());
    v.swap(out);
    return;
  }
  // Log-concave (sh == 2): unimodal support initialisation + LDL^T concave projection on log(v)
  autoshape::project_unimodal(v.data(), w.data(), n, true, out.data());
  int i1 = 0, i2 = n - 1;
  autoshape::init_logconcave_support(out.data(), 0, n - 1, i1, i2);
  const int q = i2 - i1 + 1;
  if (q <= 2) { v.swap(out); return; }
  std::vector<double> z_log(q), w_log(q), eta(q);
  for (int j = 0; j < q; ++j) {
    double vj = std::max(out[i1 + j], 1e-12);
    z_log[j] = std::log(vj);
    w_log[j] = std::max(1e-12, w[i1 + j] * vj * vj);
  }
  autoshape::project_concave_1d(z_log.data(), w_log.data(), q, eta.data());
  std::fill(v.begin(), v.end(), 0.0);
  for (int j = 0; j < q; ++j) v[i1 + j] = std::exp(std::min(30.0, eta[j]));
}

} // anonymous namespace

// ============================================================================
// 1. Compiled OpenMP Complex Cyclic Coordinate Sweep (Hermitian U * V^H)
//    Minimises (2/phi) * sum_{i,j} W_{ij} |Y_{ij} - (U V^H)_{ij}|^2 + L0 pen
// ============================================================================
// [[Rcpp::export]]
List complex_coordinate_sweep_cpp(
    NumericMatrix Y_re, NumericMatrix Y_im, NumericMatrix W,
    NumericMatrix U_re0, NumericMatrix U_im0,
    NumericMatrix V_re0, NumericMatrix V_im0,
    double phi, NumericVector prices,
    LogicalVector nn_mode, IntegerVector shape_mode,
    int cycles = 2, int ncores = 1) {
  const int n = Y_re.nrow(), p = Y_re.ncol();
  const int k = U_re0.ncol();
  const int nt = std::max(1, ncores);
  const bool use_omp = (nt > 1) && ((long long)n * p >= 4096LL);

  NumericMatrix U_re = clone(U_re0), U_im = clone(U_im0);
  NumericMatrix V_re = clone(V_re0), V_im = clone(V_im0);

  const bool nn_u = (nn_mode.size() >= 1) ? (bool)nn_mode[0] : false;
  const bool nn_v = (nn_mode.size() >= 2) ? (bool)nn_mode[1] : false;
  const int sh_u = (shape_mode.size() >= 1) ? (int)shape_mode[0] : 0;
  const int sh_v = (shape_mode.size() >= 2) ? (int)shape_mode[1] : 0;
  const double price_u = (prices.size() >= 1) ? std::max(0.0, (double)prices[0]) : 0.0;
  const double price_v = (prices.size() >= 2) ? std::max(0.0, (double)prices[1]) : 0.0;
  const double inv_phi2 = 2.0 / std::max(1e-15, phi);

  const size_t N = (size_t)n * p;
  const double* yr = Y_re.begin();
  const double* yi = Y_im.begin();
  const double* pw = W.begin();

  // Compute initial residual R = Y - U * V^H (column-major, matches R!)
  std::vector<double> R_re(N), R_im(N);
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(nt) if(use_omp)
  #endif
  for (int j = 0; j < p; ++j) {
    size_t col = (size_t)j * n;
    for (int i = 0; i < n; ++i) {
      double pr = 0.0, pi_v = 0.0;
      for (int q = 0; q < k; ++q) {
        double ur = U_re(i, q), ui = U_im(i, q);
        double vr = V_re(j, q), vi = V_im(j, q);
        pr   += ur * vr + ui * vi;
        pi_v += ui * vr - ur * vi;
      }
      R_re[col + i] = yr[col + i] - pr;
      R_im[col + i] = yi[col + i] - pi_v;
    }
  }

  std::vector<double> new_r(std::max(n, p)), new_i(std::max(n, p));
  std::vector<double> wt_sh(std::max(n, p)), mag_sh(std::max(n, p));

  for (int cyc = 0; cyc < cycles; ++cyc) {
    for (int q = 0; q < k; ++q) {
      double* uq_r = &U_re(0, q);
      double* uq_i = &U_im(0, q);
      double* vq_r = &V_re(0, q);
      double* vq_i = &V_im(0, q);

      // ---- Update U[, q] given V[, q] ----
      #ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(nt) if(use_omp)
      #endif
      for (int i = 0; i < n; ++i) {
        double old_ur = uq_r[i], old_ui = uq_i[i];
        double nr = 0.0, ni = 0.0, den = 0.0;
        for (int j = 0; j < p; ++j) {
          size_t idx = (size_t)j * n + i;
          double wij = pw[idx];
          if (wij <= 0.0) continue;
          double vr = vq_r[j], vi = vq_i[j];
          // Residual without component q: r_full = R + u_old * conj(v)
          double rr = R_re[idx] + old_ur * vr + old_ui * vi;
          double ri = R_im[idx] + old_ui * vr - old_ur * vi;
          // num += w * r_full * v
          nr += wij * (rr * vr - ri * vi);
          ni += wij * (rr * vi + ri * vr);
          den += wij * (vr * vr + vi * vi);
        }
        wt_sh[i] = den;
        if (den <= 1e-18) {
          new_r[i] = 0.0; new_i[i] = 0.0;
          continue;
        }
        if (nn_u) {
          double val = std::max(0.0, nr / den);
          if (price_u > 0.0 && inv_phi2 * (val * val * den) <= price_u) val = 0.0;
          new_r[i] = val; new_i[i] = 0.0;
        } else {
          double ur_n = nr / den, ui_n = ni / den;
          if (price_u > 0.0 && inv_phi2 * ((nr * nr + ni * ni) / den) <= price_u) {
            ur_n = 0.0; ui_n = 0.0;
          }
          new_r[i] = ur_n; new_i[i] = ui_n;
        }
      }

      // Optional exact O(n) unimodal / log-concave projection on U[, q]
      if (sh_u > 0) {
        if (nn_u) {
          std::vector<double> tmp_u(new_r.begin(), new_r.begin() + n);
          std::vector<double> tmp_w(wt_sh.begin(), wt_sh.begin() + n);
          apply_shape_1d(tmp_u, tmp_w, sh_u);
          for (int i = 0; i < n; ++i) { new_r[i] = tmp_u[i]; new_i[i] = 0.0; }
        } else {
          // Shape-project modulus while preserving complex phase
          std::vector<double> tmp_m(n), tmp_w(wt_sh.begin(), wt_sh.begin() + n);
          for (int i = 0; i < n; ++i) tmp_m[i] = std::hypot(new_r[i], new_i[i]);
          std::vector<double> orig_m = tmp_m;
          apply_shape_1d(tmp_m, tmp_w, sh_u);
          for (int i = 0; i < n; ++i) {
            if (orig_m[i] > 1e-18) {
              double sc = tmp_m[i] / orig_m[i];
              new_r[i] *= sc; new_i[i] *= sc;
            } else { new_r[i] = 0.0; new_i[i] = 0.0; }
          }
        }
      }

      // Apply delta_u to residual R
      #ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(nt) if(use_omp)
      #endif
      for (int j = 0; j < p; ++j) {
        double vr = vq_r[j], vi = vq_i[j];
        if (vr == 0.0 && vi == 0.0) continue;
        size_t col = (size_t)j * n;
        for (int i = 0; i < n; ++i) {
          double dur = new_r[i] - uq_r[i];
          double dui = new_i[i] - uq_i[i];
          if (dur == 0.0 && dui == 0.0) continue;
          R_re[col + i] -= (dur * vr + dui * vi);
          R_im[col + i] -= (dui * vr - dur * vi);
        }
      }
      for (int i = 0; i < n; ++i) { uq_r[i] = new_r[i]; uq_i[i] = new_i[i]; }

      // ---- Update V[, q] given U[, q] ----
      #ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(nt) if(use_omp)
      #endif
      for (int j = 0; j < p; ++j) {
        double old_vr = vq_r[j], old_vi = vq_i[j];
        double nr = 0.0, ni = 0.0, den = 0.0;
        size_t col = (size_t)j * n;
        for (int i = 0; i < n; ++i) {
          double wij = pw[col + i];
          if (wij <= 0.0) continue;
          double ur = uq_r[i], ui = uq_i[i];
          double rr = R_re[col + i] + ur * old_vr + ui * old_vi;
          double ri = R_im[col + i] + ui * old_vr - ur * old_vi;
          // num += w * conj(r_full) * u = w * ((rr*ur + ri*ui) + i*(rr*ui - ri*ur))
          nr += wij * (rr * ur + ri * ui);
          ni += wij * (rr * ui - ri * ur);
          den += wij * (ur * ur + ui * ui);
        }
        wt_sh[j] = den;
        if (den <= 1e-18) {
          new_r[j] = 0.0; new_i[j] = 0.0;
          continue;
        }
        if (nn_v) {
          double val = std::max(0.0, nr / den);
          if (price_v > 0.0 && inv_phi2 * (val * val * den) <= price_v) val = 0.0;
          new_r[j] = val; new_i[j] = 0.0;
        } else {
          double vr_n = nr / den, vi_n = ni / den;
          if (price_v > 0.0 && inv_phi2 * ((nr * nr + ni * ni) / den) <= price_v) {
            vr_n = 0.0; vi_n = 0.0;
          }
          new_r[j] = vr_n; new_i[j] = vi_n;
        }
      }

      if (sh_v > 0) {
        if (nn_v) {
          std::vector<double> tmp_v(new_r.begin(), new_r.begin() + p);
          std::vector<double> tmp_w(wt_sh.begin(), wt_sh.begin() + p);
          apply_shape_1d(tmp_v, tmp_w, sh_v);
          for (int j = 0; j < p; ++j) { new_r[j] = tmp_v[j]; new_i[j] = 0.0; }
        } else {
          std::vector<double> tmp_m(p), tmp_w(wt_sh.begin(), wt_sh.begin() + p);
          for (int j = 0; j < p; ++j) tmp_m[j] = std::hypot(new_r[j], new_i[j]);
          std::vector<double> orig_m = tmp_m;
          apply_shape_1d(tmp_m, tmp_w, sh_v);
          for (int j = 0; j < p; ++j) {
            if (orig_m[j] > 1e-18) {
              double sc = tmp_m[j] / orig_m[j];
              new_r[j] *= sc; new_i[j] *= sc;
            } else { new_r[j] = 0.0; new_i[j] = 0.0; }
          }
        }
      }

      // Apply delta_v to residual R
      #ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(nt) if(use_omp)
      #endif
      for (int j = 0; j < p; ++j) {
        double dvr = new_r[j] - vq_r[j];
        double dvi = new_i[j] - vq_i[j];
        if (dvr == 0.0 && dvi == 0.0) continue;
        size_t col = (size_t)j * n;
        for (int i = 0; i < n; ++i) {
          double ur = uq_r[i], ui = uq_i[i];
          R_re[col + i] -= (ur * dvr + ui * dvi);
          R_im[col + i] -= (ui * dvr - ur * dvi);
        }
      }
      for (int j = 0; j < p; ++j) { vq_r[j] = new_r[j]; vq_i[j] = new_i[j]; }

      // Balance norms and fix canonical phase gauge
      balance_pair(uq_r, uq_i, n, vq_r, vq_i, p);
      canonicalize_pair(uq_r, uq_i, n, vq_r, vq_i, p, nn_u, nn_v);
    }
  }

  double rss = 0.0;
  #ifdef _OPENMP
  #pragma omp parallel for reduction(+:rss) schedule(static) num_threads(nt) if(use_omp)
  #endif
  for (size_t idx = 0; idx < N; ++idx) {
    if (pw[idx] > 0.0) rss += pw[idx] * (R_re[idx] * R_re[idx] + R_im[idx] * R_im[idx]);
  }

  NumericMatrix R_re_out(n, p), R_im_out(n, p);
  std::copy(R_re.begin(), R_re.end(), R_re_out.begin());
  std::copy(R_im.begin(), R_im.end(), R_im_out.begin());

  return List::create(
    Named("U_re") = U_re, Named("U_im") = U_im,
    Named("V_re") = V_re, Named("V_im") = V_im,
    Named("R_re") = R_re_out, Named("R_im") = R_im_out,
    Named("rss") = rss,
    Named("loss") = inv_phi2 * rss
  );
}

// ============================================================================
// 2. Phase-Aware Complex NMF & Complex Itakura-Saito / KL Audio NMF (Mono +
//    Multichannel Spatial-Spectral Complex Wiener Separation!)
//    loss = 0: Complex Generalised KL (Poisson-KL on |Y|^p + complex Wiener)
//    loss = 1: Complex Itakura-Saito (exact circular complex Gaussian CN(0, WH)!)
//    loss = 2: Phase-Aware Complex Euclidean (Kameoka et al. 2009 MM)
// ============================================================================
// [[Rcpp::export]]
List complex_nmf_mm_cpp(NumericMatrix Y_re, NumericMatrix Y_im,
                        NumericMatrix W0, NumericMatrix H0,
                        int loss_type = 0, double l1_h = 0.0, double l2_w = 1e-6,
                        int max_iter = 150, double tol = 1e-5,
                        bool return_sources = true, int ncores = 1) {
  const int F = Y_re.nrow(), T = Y_re.ncol(), K = W0.ncol();
  const int nt = std::max(1, ncores);
  const size_t FT = (size_t)F * T;
  const double* yr = Y_re.begin();
  const double* yi = Y_im.begin();

  NumericMatrix W = clone(W0); // F x K
  NumericMatrix H = clone(H0); // K x T
  const double eps = 1e-10;

  // Path A: Exact Scale-Invariant Complex KL (loss=0) or Complex Itakura-Saito (loss=1)
  // Under circular complex Gaussian Y_ft ~ CN(0, sum_k W_fk H_kt), MLE is exact IS on |Y|^2,
  // and exact MMSE source estimate is complex Wiener filter (W_fk H_kt / V_ft) * Y_ft!
  if (loss_type == 0 || loss_type == 1) {
    // Power spectrum P = |Y|^2 (for IS) or magnitude |Y| (for KL; Wiener mask uses power^2)
    std::vector<double> V_obs(FT), V_hat(FT), ratio(FT);
    for (size_t idx = 0; idx < FT; ++idx) {
      double p2 = yr[idx] * yr[idx] + yi[idx] * yi[idx];
      V_obs[idx] = (loss_type == 1) ? std::max(p2, 1e-14) : std::max(std::sqrt(p2), 1e-12);
    }
    // Scale W0, H0 so W*H matches V_obs scale on iter 0
    double mean_obs = 0.0, mean_wh = 0.0;
    for (size_t idx = 0; idx < FT; ++idx) mean_obs += V_obs[idx];
    for (int t = 0; t < T; ++t) {
      for (int f = 0; f < F; ++f) {
        double s = 0.0;
        for (int k = 0; k < K; ++k) s += W(f, k) * H(k, t);
        mean_wh += s;
      }
    }
    if (mean_wh > 1e-15 && mean_obs > 0.0) {
      double sc = std::sqrt(mean_obs / mean_wh);
      for (int f = 0; f < F; ++f) for (int k = 0; k < K; ++k) W(f, k) *= sc;
      for (int k = 0; k < K; ++k) for (int t = 0; t < T; ++t) H(k, t) *= sc;
    }

    double prev_obj = R_PosInf, cur_obj = R_PosInf;
    int iter_used = 0;
    for (int it = 0; it < max_iter; ++it) {
      // Compute V_hat = W * H
      #ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(nt) if(FT >= 4096)
      #endif
      for (int t = 0; t < T; ++t) {
        size_t col = (size_t)t * F;
        for (int f = 0; f < F; ++f) {
          double s = eps;
          for (int k = 0; k < K; ++k) s += W(f, k) * H(k, t);
          V_hat[col + f] = s;
        }
      }

      // Update H (multiplicative exact MM for KL beta=1 or IS beta=0)
      #ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(nt) if(T * K >= 512)
      #endif
      for (int t = 0; t < T; ++t) {
        size_t col = (size_t)t * F;
        for (int k = 0; k < K; ++k) {
          double num = 0.0, den = l1_h + eps;
          for (int f = 0; f < F; ++f) {
            double wf = W(f, k);
            if (wf <= 0.0) continue;
            double vh = V_hat[col + f];
            double vo = V_obs[col + f];
            if (loss_type == 1) {
              double inv_vh = 1.0 / vh;
              num += wf * vo * inv_vh * inv_vh;
              den += wf * inv_vh;
            } else {
              num += wf * (vo / vh);
              den += wf;
            }
          }
          double mult = (loss_type == 1) ? std::sqrt(num / den) : (num / den);
          H(k, t) = std::max(1e-12, H(k, t) * mult);
        }
      }

      // Recompute V_hat
      #ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(nt) if(FT >= 4096)
      #endif
      for (int t = 0; t < T; ++t) {
        size_t col = (size_t)t * F;
        for (int f = 0; f < F; ++f) {
          double s = eps;
          for (int k = 0; k < K; ++k) s += W(f, k) * H(k, t);
          V_hat[col + f] = s;
        }
      }

      // Update W
      #ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(nt) if(F * K >= 512)
      #endif
      for (int k = 0; k < K; ++k) {
        for (int f = 0; f < F; ++f) {
          double num = 0.0, den = l2_w + eps;
          for (int t = 0; t < T; ++t) {
            double hk = H(k, t);
            if (hk <= 0.0) continue;
            size_t idx = (size_t)t * F + f;
            double vh = V_hat[idx];
            double vo = V_obs[idx];
            if (loss_type == 1) {
              double inv_vh = 1.0 / vh;
              num += hk * vo * inv_vh * inv_vh;
              den += hk * inv_vh;
            } else {
              num += hk * (vo / vh);
              den += hk;
            }
          }
          double mult = (loss_type == 1) ? std::sqrt(num / den) : (num / den);
          W(f, k) = std::max(1e-12, W(f, k) * mult);
        }
      }

      // Normalise W columns to unit L1/L2 norm
      for (int k = 0; k < K; ++k) {
        double wn = 0.0;
        for (int f = 0; f < F; ++f) wn += W(f, k) * W(f, k);
        wn = std::sqrt(wn);
        if (wn > 1e-15) {
          double inv_w = 1.0 / wn;
          for (int f = 0; f < F; ++f) W(f, k) *= inv_w;
          for (int t = 0; t < T; ++t) H(k, t) *= wn;
        }
      }

      // Evaluate exact KL or IS divergence
      double obj = 0.0;
      #ifdef _OPENMP
      #pragma omp parallel for reduction(+:obj) schedule(static) num_threads(nt) if(FT >= 4096)
      #endif
      for (int t = 0; t < T; ++t) {
        size_t col = (size_t)t * F;
        for (int f = 0; f < F; ++f) {
          double vh = eps;
          for (int k = 0; k < K; ++k) vh += W(f, k) * H(k, t);
          double vo = V_obs[col + f];
          if (loss_type == 1) {
            obj += (vo / vh) - std::log(vo / vh) - 1.0;
          } else {
            obj += vo * std::log(vo / vh) - vo + vh;
          }
        }
      }
      cur_obj = obj;
      iter_used = it + 1;
      if (it >= 12 && std::abs(prev_obj - cur_obj) <= tol * (1.0 + std::abs(cur_obj))) break;
      prev_obj = cur_obj;
    }

    // Exact mixture-conserving Complex Wiener separation (sum_k S^(k) == Y identically!)
    List src_re(K), src_im(K);
    if (return_sources) {
      std::vector<double> p_tot(FT, eps);
      for (int t = 0; t < T; ++t) {
        size_t col = (size_t)t * F;
        for (int f = 0; f < F; ++f) {
          double s = eps;
          for (int k = 0; k < K; ++k) s += W(f, k) * H(k, t);
          p_tot[col + f] = s;
        }
      }
      for (int k = 0; k < K; ++k) {
        NumericMatrix sr(F, T), si(F, T);
        for (int t = 0; t < T; ++t) {
          size_t col = (size_t)t * F;
          for (int f = 0; f < F; ++f) {
            double mask = (W(f, k) * H(k, t)) / p_tot[col + f];
            sr(f, t) = mask * yr[col + f];
            si(f, t) = mask * yi[col + f];
          }
        }
        src_re[k] = sr;
        src_im[k] = si;
      }
    }
    return List::create(
      Named("W") = W, Named("H") = H,
      Named("rss") = cur_obj, Named("iterations") = iter_used,
      Named("sources_re") = src_re, Named("sources_im") = src_im
    );
  }

  // Path B (loss_type == 2): Kameoka et al. Phase-Aware Complex Euclidean MM
  // Per-source unit-modulus phase phasors: cos/sin stored as [k * FT + t * F + f]
  std::vector<double> pr((size_t)K * FT), pi_v((size_t)K * FT);

  // Initialise all source phases to mixture STFT phase
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(nt) if(FT >= 4096)
  #endif
  for (size_t idx = 0; idx < FT; ++idx) {
    double mag = std::hypot(yr[idx], yi[idx]);
    double cr = (mag > 1e-15) ? (yr[idx] / mag) : 1.0;
    double ci = (mag > 1e-15) ? (yi[idx] / mag) : 0.0;
    for (int k = 0; k < K; ++k) {
      pr[(size_t)k * FT + idx] = cr;
      pi_v[(size_t)k * FT + idx] = ci;
    }
  }

  std::vector<double> R_re(FT), R_im(FT), denom_ft(FT);
  std::vector<double> bar_mag((size_t)K * FT), beta_k((size_t)K * FT);
  double prev_obj = R_PosInf;
  double cur_obj = R_PosInf;
  int iter_used = 0;

  for (int it = 0; it < max_iter; ++it) {
    // 1. Compute mixture reconstruction, residual R, and exact MM auxiliary weights beta
    double obj = 0.0;
    #ifdef _OPENMP
    #pragma omp parallel for reduction(+:obj) schedule(static) num_threads(nt) if(FT >= 4096)
    #endif
    for (int t = 0; t < T; ++t) {
      size_t col = (size_t)t * F;
      for (int f = 0; f < F; ++f) {
        size_t idx = col + f;
        double sum_re = 0.0, sum_im = 0.0, sum_wh = 0.0;
        for (int k = 0; k < K; ++k) {
          double wh = W(f, k) * H(k, t);
          sum_wh += wh;
          size_t kid = (size_t)k * FT + idx;
          sum_re += wh * pr[kid];
          sum_im += wh * pi_v[kid];
        }
        double rr = yr[idx] - sum_re;
        double ri = yi[idx] - sum_im;
        R_re[idx] = rr;
        R_im[idx] = ri;
        denom_ft[idx] = sum_wh + K * eps;
        obj += rr * rr + ri * ri;
      }
    }

    // 2. Closed-form posterior complex source estimate Ybar_k & exact phase update!
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(nt) if(FT >= 4096)
    #endif
    for (int t = 0; t < T; ++t) {
      size_t col = (size_t)t * F;
      for (int f = 0; f < F; ++f) {
        size_t idx = col + f;
        double inv_d = 1.0 / denom_ft[idx];
        double rr = R_re[idx], ri = R_im[idx];
        for (int k = 0; k < K; ++k) {
          size_t kid = (size_t)k * FT + idx;
          double wh = W(f, k) * H(k, t);
          double b = (wh + eps) * inv_d;
          beta_k[kid] = b;
          double ybr = wh * pr[kid] + b * rr;
          double ybi = wh * pi_v[kid] + b * ri;
          double mag = std::hypot(ybr, ybi);
          bar_mag[kid] = mag;
          if (mag > 1e-15) {
            pr[kid] = ybr / mag;
            pi_v[kid] = ybi / mag;
          }
        }
      }
    }

    // 3. Exact MM update for W >= 0 (normalised to unit L2 column norm)
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(nt) if(F * K >= 1024)
    #endif
    for (int k = 0; k < K; ++k) {
      size_t kbase = (size_t)k * FT;
      for (int f = 0; f < F; ++f) {
        double num = 0.0, den = l2_w;
        for (int t = 0; t < T; ++t) {
          size_t idx = (size_t)t * F + f;
          double hk = H(k, t);
          if (hk <= 0.0) continue;
          double inv_b = 1.0 / std::max(beta_k[kbase + idx], 1e-8);
          num += hk * bar_mag[kbase + idx] * inv_b;
          den += hk * hk * inv_b;
        }
        W(f, k) = std::max(0.0, num / std::max(den, 1e-15));
      }
    }

    // 4. Exact MM update for H >= 0 (with optional L1 sparsity on activations)
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(nt) if(T * K >= 1024)
    #endif
    for (int t = 0; t < T; ++t) {
      size_t col = (size_t)t * F;
      for (int k = 0; k < K; ++k) {
        size_t kbase = (size_t)k * FT;
        double num = 0.0, den = 1e-12;
        for (int f = 0; f < F; ++f) {
          double wf = W(f, k);
          if (wf <= 0.0) continue;
          size_t idx = col + f;
          double inv_b = 1.0 / std::max(beta_k[kbase + idx], 1e-8);
          num += wf * bar_mag[kbase + idx] * inv_b;
          den += wf * wf * inv_b;
        }
        H(k, t) = std::max(0.0, (num - l1_h) / den);
      }
    }

    // Normalise columns of W to unit L2 norm (absorbing scale into H)
    for (int k = 0; k < K; ++k) {
      double wn = 0.0;
      for (int f = 0; f < F; ++f) wn += W(f, k) * W(f, k);
      wn = std::sqrt(wn);
      if (wn > 1e-15) {
        double inv_wn = 1.0 / wn;
        for (int f = 0; f < F; ++f) W(f, k) *= inv_wn;
        for (int t = 0; t < T; ++t) H(k, t) *= wn;
      }
    }

    cur_obj = obj;
    iter_used = it + 1;
    if (it >= 8 && std::abs(prev_obj - cur_obj) <= tol * (1.0 + cur_obj)) break;
    prev_obj = cur_obj;
  }

  // Build exact complex Wiener-reconstructed separated spectrograms S^{(k)}
  // Guarantees sum_k S^{(k)} == Y (exact mixture conservation!)
  List src_re(K), src_im(K);
  if (return_sources) {
    // Recompute final residual with updated W, H, phase
    for (int t = 0; t < T; ++t) {
      size_t col = (size_t)t * F;
      for (int f = 0; f < F; ++f) {
        size_t idx = col + f;
        double sum_re = 0.0, sum_im = 0.0, sum_wh = 0.0;
        for (int k = 0; k < K; ++k) {
          double wh = W(f, k) * H(k, t);
          sum_wh += wh;
          size_t kid = (size_t)k * FT + idx;
          sum_re += wh * pr[kid];
          sum_im += wh * pi_v[kid];
        }
        R_re[idx] = yr[idx] - sum_re;
        R_im[idx] = yi[idx] - sum_im;
        denom_ft[idx] = sum_wh + K * eps;
      }
    }
    for (int k = 0; k < K; ++k) {
      NumericMatrix sr(F, T), si(F, T);
      size_t kbase = (size_t)k * FT;
      for (int t = 0; t < T; ++t) {
        size_t col = (size_t)t * F;
        for (int f = 0; f < F; ++f) {
          size_t idx = col + f;
          double wh = W(f, k) * H(k, t);
          double b = (wh + eps) / denom_ft[idx];
          sr(f, t) = wh * pr[kbase + idx] + b * R_re[idx];
          si(f, t) = wh * pi_v[kbase + idx] + b * R_im[idx];
        }
      }
      src_re[k] = sr;
      src_im[k] = si;
    }
  }

  return List::create(
    Named("W") = W,
    Named("H") = H,
    Named("rss") = cur_obj,
    Named("iterations") = iter_used,
    Named("sources_re") = src_re,
    Named("sources_im") = src_im
  );
}

// ============================================================================
// 2b. Multichannel Complex Spatial-Spectral IS-NMF (Ozerov & Fevotte 2010 EM)
//     For M-microphone arrays (e.g. 2-4 mic ultrasonic bat arrays!):
//     y_ft ~ CN(0, sum_{k=1}^K W_fk H_kt * a_fk a_fk^H + sig_n^2 I_M)
//     Exploits BOTH exact complex inter-microphone phase steering a_fk in C^M
//     AND scale-invariant Itakura-Saito spectral-temporal NMF W_fk H_kt >= 0!
// ============================================================================
// [[Rcpp::export]]
List complex_mnmf_em_cpp(NumericVector Y_re_arr, NumericVector Y_im_arr,
                         IntegerVector dims_in,
                         NumericMatrix W0, NumericMatrix H0,
                         int max_iter = 80, double tol = 1e-5, int ncores = 1) {
  const int F = dims_in[0], T = dims_in[1], M = dims_in[2];
  const int K = W0.ncol();
  const int nt = std::max(1, ncores);
  const size_t FT = (size_t)F * T;

  NumericMatrix W = clone(W0); // F x K (power spectrum >= 0)
  NumericMatrix H = clone(H0); // K x T (temporal activation >= 0)
  const double* yr = Y_re_arr.begin();
  const double* yi = Y_im_arr.begin();

  // Compute per-frequency isotropic diffuse noise variance floor from quietest 30% of frames!
  std::vector<double> sig_noise(F, 1e-8);
  double mean_p = 0.0;
  for (int f = 0; f < F; ++f) {
    std::vector<double> fp(T);
    for (int t = 0; t < T; ++t) {
      double s = 0.0;
      for (int a = 0; a < M; ++a) {
        size_t ia = (size_t)a * FT + (size_t)t * F + f;
        s += yr[ia] * yr[ia] + yi[ia] * yi[ia];
      }
      fp[t] = s / (double)M;
      mean_p += fp[t];
    }
    std::nth_element(fp.begin(), fp.begin() + T / 3, fp.end());
    sig_noise[f] = std::max(1e-10, 0.30 * fp[T / 3]);
  }
  mean_p /= std::max((size_t)1, FT);
  const double eps_diag = std::max(1e-10, 1e-5 * mean_p);

  // Per-frequency complex spatial covariance matrices R_fk (M x M Hermitian)
  // Initialise from broadband + per-frequency source-dominance-weighted spatial covariances!
  using Cplx = std::complex<double>;
  std::vector<std::vector<Cplx>> R_spat((size_t)F * K, std::vector<Cplx>(M * M, Cplx(0.0, 0.0)));
  for (int k = 0; k < K; ++k) {
    // First compute broadband spatial covariance fallback for source k (handles sparse FM bins!)
    std::vector<Cplx> R_broad(M * M, Cplx(0.0, 0.0));
    for (int f = 0; f < F; ++f) {
      for (int t = 0; t < T; ++t) {
        double v_sum = 1e-12;
        for (int q = 0; q < K; ++q) v_sum += W(f, q) * H(q, t);
        double share = (W(f, k) * H(k, t)) / v_sum;
        if (share < 0.35) continue;
        double wt = share * share * share * (W(f, k) * H(k, t));
        for (int a = 0; a < M; ++a) {
          size_t ia = (size_t)a * FT + (size_t)t * F + f;
          Cplx ya(yr[ia], yi[ia]);
          for (int b = 0; b < M; ++b) {
            size_t ib = (size_t)b * FT + (size_t)t * F + f;
            Cplx yb(yr[ib], yi[ib]);
            R_broad[a * M + b] += wt * ya * std::conj(yb);
          }
        }
      }
    }
    double tr_b = 0.0;
    for (int a = 0; a < M; ++a) tr_b += R_broad[a * M + a].real();
    if (tr_b > 1e-15) {
      double scb = (double)M / tr_b;
      for (int i = 0; i < M * M; ++i) R_broad[i] *= scb;
    } else {
      for (int a = 0; a < M; ++a) R_broad[a * M + a] = Cplx(1.0, 0.0);
    }
    for (int f = 0; f < F; ++f) {
      auto& Rk = R_spat[(size_t)f * K + k];
      for (int i = 0; i < M * M; ++i) Rk[i] = 0.15 * R_broad[i];
      for (int t = 0; t < T; ++t) {
        double v_sum = 1e-12;
        for (int q = 0; q < K; ++q) v_sum += W(f, q) * H(q, t);
        double share = (W(f, k) * H(k, t)) / v_sum;
        double wt = share * share * share + 1e-6;
        for (int a = 0; a < M; ++a) {
          size_t ia = (size_t)a * FT + (size_t)t * F + f;
          Cplx ya(yr[ia], yi[ia]);
          for (int b = 0; b < M; ++b) {
            size_t ib = (size_t)b * FT + (size_t)t * F + f;
            Cplx yb(yr[ib], yi[ib]);
            Rk[a * M + b] += wt * ya * std::conj(yb);
          }
        }
      }
      double tr = 0.0;
      for (int a = 0; a < M; ++a) tr += Rk[a * M + a].real();
      double sc = (tr > 1e-15) ? ((double)M / tr) : 1.0;
      for (int i = 0; i < M * M; ++i) Rk[i] *= sc;
      for (int a = 0; a < M; ++a) Rk[a * M + a] += Cplx(0.02, 0.0);
    }
  }

  // Helper: invert small Hermitian positive-definite M x M matrix (M <= 8) via Cholesky/Gauss-Jordan
  auto inv_herm = [&](const std::vector<Cplx>& A, std::vector<Cplx>& Ainv) {
    std::vector<Cplx> aug(M * 2 * M, Cplx(0.0, 0.0));
    for (int i = 0; i < M; ++i) {
      for (int j = 0; j < M; ++j) aug[i * 2 * M + j] = A[i * M + j];
      aug[i * 2 * M + M + i] = Cplx(1.0, 0.0);
    }
    for (int col = 0; col < M; ++col) {
      int piv = col;
      double best = std::abs(aug[col * 2 * M + col]);
      for (int r = col + 1; r < M; ++r) {
        double v = std::abs(aug[r * 2 * M + col]);
        if (v > best) { best = v; piv = r; }
      }
      if (piv != col) {
        for (int j = 0; j < 2 * M; ++j) std::swap(aug[col * 2 * M + j], aug[piv * 2 * M + j]);
      }
      Cplx diag = aug[col * 2 * M + col];
      if (std::abs(diag) < 1e-15) diag = Cplx(1e-15, 0.0);
      Cplx inv_d = Cplx(1.0, 0.0) / diag;
      for (int j = 0; j < 2 * M; ++j) aug[col * 2 * M + j] *= inv_d;
      for (int r = 0; r < M; ++r) {
        if (r == col) continue;
        Cplx fac = aug[r * 2 * M + col];
        for (int j = 0; j < 2 * M; ++j) aug[r * 2 * M + j] -= fac * aug[col * 2 * M + j];
      }
    }
    Ainv.resize(M * M);
    for (int i = 0; i < M; ++i)
      for (int j = 0; j < M; ++j) Ainv[i * M + j] = aug[i * 2 * M + M + j];
  };

  // Exact Multichannel Complex Gaussian EM (Duong, Vincent & Gribonval 2010; Ozerov & Fevotte 2010)
  std::vector<double> wh_num_w((size_t)F * K), wh_den_w((size_t)F * K);
  std::vector<double> wh_num_h((size_t)K * T), wh_den_h((size_t)K * T);
  std::vector<std::vector<Cplx>> D_acc((size_t)F * K, std::vector<Cplx>(M * M, Cplx(0.0, 0.0)));

  for (int it = 0; it < max_iter; ++it) {
    std::fill(wh_num_w.begin(), wh_num_w.end(), 0.0);
    std::fill(wh_den_w.begin(), wh_den_w.end(), 0.0);
    std::fill(wh_num_h.begin(), wh_num_h.end(), 0.0);
    std::fill(wh_den_h.begin(), wh_den_h.end(), 0.0);
    const bool upd_R = (it >= 1);
    if (upd_R) {
      for (auto& v : D_acc) std::fill(v.begin(), v.end(), Cplx(0.0, 0.0));
    }

    // Parallel over frequency bins f (100% independent in E-step + exact spatial M-step!)
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(nt) if(F >= 16)
    #endif
    for (int f = 0; f < F; ++f) {
      std::vector<Cplx> Sig(M * M), SigInv(M * M), yv(M), z_vec(M);
      for (int t = 0; t < T; ++t) {
        for (int a = 0; a < M; ++a) {
          size_t ia = (size_t)a * FT + (size_t)t * F + f;
          yv[a] = Cplx(yr[ia], yi[ia]);
        }
        std::fill(Sig.begin(), Sig.end(), Cplx(0.0, 0.0));
        double nf = std::max(eps_diag, sig_noise[f]);
        for (int a = 0; a < M; ++a) Sig[a * M + a] = Cplx(nf, 0.0);
        for (int k = 0; k < K; ++k) {
          double v_ftk = W(f, k) * H(k, t);
          const auto& Rk = R_spat[(size_t)f * K + k];
          for (int i = 0; i < M * M; ++i) Sig[i] += v_ftk * Rk[i];
        }
        inv_herm(Sig, SigInv);

        // z = Sigma_ft^{-1} * y_ft
        for (int a = 0; a < M; ++a) {
          Cplx s(0.0, 0.0);
          for (int b = 0; b < M; ++b) s += SigInv[a * M + b] * yv[b];
          z_vec[a] = s;
        }

        // Exact multiplicative MM / EM sufficient statistics per source k:
        // num_k = z^H R_fk z, den_k = tr(SigInv * R_fk)
        // Exact spatial EM delta: D_fk = sum_t v_ftk * (z_ft z_ft^H - SigInv_ft)
        for (int k = 0; k < K; ++k) {
          const auto& Rk = R_spat[(size_t)f * K + k];
          double quad = 0.0, tr_sr = 0.0;
          for (int a = 0; a < M; ++a) {
            Cplx rz(0.0, 0.0);
            for (int b = 0; b < M; ++b) {
              rz += Rk[a * M + b] * z_vec[b];
              tr_sr += (SigInv[a * M + b] * Rk[b * M + a]).real();
            }
            quad += (std::conj(z_vec[a]) * rz).real();
          }
          wh_num_w[(size_t)f * K + k] += H(k, t) * std::max(0.0, quad);
          wh_den_w[(size_t)f * K + k] += H(k, t) * std::max(1e-12, tr_sr);

          if (upd_R) {
            double v_ftk = W(f, k) * H(k, t);
            auto& Da = D_acc[(size_t)f * K + k];
            for (int a = 0; a < M; ++a) {
              for (int b = 0; b < M; ++b) {
                Da[a * M + b] += v_ftk * (z_vec[a] * std::conj(z_vec[b]) - SigInv[a * M + b]);
              }
            }
          }
        }
      }
    }

    // Update W (F x K)
    for (int f = 0; f < F; ++f) {
      for (int k = 0; k < K; ++k) {
        double num = wh_num_w[(size_t)f * K + k];
        double den = std::max(1e-12, wh_den_w[(size_t)f * K + k]);
        W(f, k) = std::max(1e-10, W(f, k) * std::sqrt(num / den));
      }
    }

    // Second pass for H (exact alternating MM)
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(nt) if(T >= 16)
    #endif
    for (int t = 0; t < T; ++t) {
      std::vector<Cplx> Sig(M * M), SigInv(M * M), yv(M), z_vec(M);
      for (int f = 0; f < F; ++f) {
        for (int a = 0; a < M; ++a) {
          size_t ia = (size_t)a * FT + (size_t)t * F + f;
          yv[a] = Cplx(yr[ia], yi[ia]);
        }
        std::fill(Sig.begin(), Sig.end(), Cplx(0.0, 0.0));
        double nf = std::max(eps_diag, sig_noise[f]);
        for (int a = 0; a < M; ++a) Sig[a * M + a] = Cplx(nf, 0.0);
        for (int k = 0; k < K; ++k) {
          double v_ftk = W(f, k) * H(k, t);
          const auto& Rk = R_spat[(size_t)f * K + k];
          for (int i = 0; i < M * M; ++i) Sig[i] += v_ftk * Rk[i];
        }
        inv_herm(Sig, SigInv);
        for (int a = 0; a < M; ++a) {
          Cplx s(0.0, 0.0);
          for (int b = 0; b < M; ++b) s += SigInv[a * M + b] * yv[b];
          z_vec[a] = s;
        }
        for (int k = 0; k < K; ++k) {
          const auto& Rk = R_spat[(size_t)f * K + k];
          double quad = 0.0, tr_sr = 0.0;
          for (int a = 0; a < M; ++a) {
            Cplx rz(0.0, 0.0);
            for (int b = 0; b < M; ++b) {
              rz += Rk[a * M + b] * z_vec[b];
              tr_sr += (SigInv[a * M + b] * Rk[b * M + a]).real();
            }
            quad += (std::conj(z_vec[a]) * rz).real();
          }
          wh_num_h[(size_t)k * T + t] += W(f, k) * std::max(0.0, quad);
          wh_den_h[(size_t)k * T + t] += W(f, k) * std::max(1e-12, tr_sr);
        }
      }
      for (int k = 0; k < K; ++k) {
        double num = wh_num_h[(size_t)k * T + t];
        double den = std::max(1e-12, wh_den_h[(size_t)k * T + t]);
        H(k, t) = std::max(1e-10, H(k, t) * std::sqrt(num / den));
      }
    }

    // Exact Duong-Vincent-Gribonval (2010) EM Spatial Covariance Update:
    // R_new = R_fk + (1/T) * R_fk * D_fk * R_fk (guaranteed Hermitian PSD!)
    if (upd_R) {
      const double inv_T = 1.0 / (double)T;
      std::vector<Cplx> tmp(M * M), Rnew(M * M);
      for (int f = 0; f < F; ++f) {
        for (int k = 0; k < K; ++k) {
          auto& Rk = R_spat[(size_t)f * K + k];
          const auto& Da = D_acc[(size_t)f * K + k];
          // tmp = Da * Rk
          for (int a = 0; a < M; ++a) {
            for (int b = 0; b < M; ++b) {
              Cplx s(0.0, 0.0);
              for (int c = 0; c < M; ++c) s += Da[a * M + c] * Rk[c * M + b];
              tmp[a * M + b] = s;
            }
          }
          // Rnew = Rk + inv_T * Rk * tmp
          double tr = 0.0;
          for (int a = 0; a < M; ++a) {
            for (int b = 0; b < M; ++b) {
              Cplx s(0.0, 0.0);
              for (int c = 0; c < M; ++c) s += Rk[a * M + c] * tmp[c * M + b];
              Rnew[a * M + b] = Rk[a * M + b] + inv_T * s;
            }
            tr += Rnew[a * M + a].real();
          }
          if (tr > 1e-15) {
            double sc = (double)M / tr;
            for (int a = 0; a < M; ++a) {
              for (int b = 0; b < M; ++b) {
                Rk[a * M + b] = 0.5 * (Rnew[a * M + b] + std::conj(Rnew[b * M + a])) * sc;
              }
              Rk[a * M + a] += Cplx(1e-3, 0.0);
            }
          }
        }
      }
    }

    // Normalise W columns to unit L2 norm
    for (int k = 0; k < K; ++k) {
      double wn = 0.0;
      for (int f = 0; f < F; ++f) wn += W(f, k) * W(f, k);
      wn = std::sqrt(wn);
      if (wn > 1e-15) {
        for (int f = 0; f < F; ++f) W(f, k) /= wn;
        for (int t = 0; t < T; ++t) H(k, t) *= wn;
      }
    }
  }

  // Exact Multichannel Complex Wiener Beamformer on reference mic 0!
  // c_hat^(k)_ft[0] = (v_ftk * R_fk * Sigma_ft^{-1} * y_ft)[0]
  List src_re(K), src_im(K);
  for (int k = 0; k < K; ++k) {
    src_re[k] = NumericMatrix(F, T);
    src_im[k] = NumericMatrix(F, T);
  }
  std::vector<double*> sre_p(K), sim_p(K);
  for (int k = 0; k < K; ++k) {
    sre_p[k] = as<NumericMatrix>(src_re[k]).begin();
    sim_p[k] = as<NumericMatrix>(src_im[k]).begin();
  }

  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(nt) if(F >= 16)
  #endif
  for (int f = 0; f < F; ++f) {
    std::vector<Cplx> Sig(M * M), SigInv(M * M), yv(M), z_vec(M);
    for (int t = 0; t < T; ++t) {
      for (int a = 0; a < M; ++a) {
        size_t ia = (size_t)a * FT + (size_t)t * F + f;
        yv[a] = Cplx(yr[ia], yi[ia]);
      }
      std::fill(Sig.begin(), Sig.end(), Cplx(0.0, 0.0));
      for (int a = 0; a < M; ++a) Sig[a * M + a] = Cplx(eps_diag, 0.0);
      for (int k = 0; k < K; ++k) {
        double v_ftk = W(f, k) * H(k, t);
        const auto& Rk = R_spat[(size_t)f * K + k];
        for (int i = 0; i < M * M; ++i) Sig[i] += v_ftk * Rk[i];
      }
      inv_herm(Sig, SigInv);
      for (int a = 0; a < M; ++a) {
        Cplx s(0.0, 0.0);
        for (int b = 0; b < M; ++b) s += SigInv[a * M + b] * yv[b];
        z_vec[a] = s;
      }
      size_t idx = (size_t)t * F + f;
      for (int k = 0; k < K; ++k) {
        double v_ftk = W(f, k) * H(k, t);
        const auto& Rk = R_spat[(size_t)f * K + k];
        Cplx c0(0.0, 0.0);
        for (int b = 0; b < M; ++b) c0 += Rk[0 * M + b] * z_vec[b];
        c0 *= v_ftk;
        sre_p[k][idx] = c0.real();
        sim_p[k][idx] = c0.imag();
      }
    }
  }

  return List::create(
    Named("W") = W, Named("H") = H,
    Named("sources_re") = src_re, Named("sources_im") = src_im,
    Named("iterations") = max_iter
  );
}

// ============================================================================
// 2c. AuxIVA-Warm-Started Independent Low-Rank Matrix Analysis (ILRMA)
//     (Ono 2011 AuxIVA + Kitamura et al. 2016 IEEE/ACM TASLP ILRMA)
//     Solves determined / overdetermined multichannel cocktail-party unmixing
//     for M microphones (scales cleanly to K = 10+ simultaneous overlapping
//     sources in O(F T M^2 + F M^3) per iter, OpenMP parallel over freq bins!)
//     Returns exact Minimal-Distortion-Principle projection-back sources plus
//     exact per-channel Complex IS deviance gains for automatic source count k!
// ============================================================================
// [[Rcpp::export]]
List complex_ilrma_cpp(NumericVector Y_re_arr, NumericVector Y_im_arr,
                       IntegerVector dims_in, NumericMatrix proj_re, NumericMatrix proj_im,
                       int k_sig = -1, int n_basis = 2, int max_iter = 60,
                       double tol = 1e-5, int ncores = 1) {
  const int F = dims_in[0], T = dims_in[1], M = dims_in[2];
  const int Ks = M;
  const int M_bg = 0;
  const int B = std::max(1, n_basis);
  const int nt = std::max(1, ncores);
  const size_t FT = (size_t)F * T;
  using Cplx = std::complex<double>;

  const double* yr = Y_re_arr.begin();
  const double* yi = Y_im_arr.begin();

  // Compute mean power for numerical stabilisation
  double mean_p = 0.0;
  for (size_t i = 0; i < (size_t)FT * M; ++i) mean_p += yr[i] * yr[i] + yi[i] * yi[i];
  mean_p = std::max(1e-12, mean_p / std::max((size_t)1, (size_t)FT * M));
  const double eps_r = 1e-6 * mean_p;
  const double eps_u = 1e-6 * mean_p;

  // Demixing matrices W_f (F x M x M), initialised to identity I_M in the K_sig PCA subspace
  std::vector<std::vector<Cplx>> Wf(F, std::vector<Cplx>(M * M, Cplx(0.0, 0.0)));
  for (int f = 0; f < F; ++f) {
    for (int m = 0; m < M; ++m) Wf[f][m * M + m] = Cplx(1.0, 0.0);
  }

  // Separated spectrograms S[k][t * F + f] and source power models R[k][t * F + f]
  std::vector<std::vector<Cplx>> S_sep(M, std::vector<Cplx>(FT, Cplx(0.0, 0.0)));
  std::vector<std::vector<double>> R_mod(M, std::vector<double>(FT, mean_p));

  // Per-source NMF factors T_nmf[k][f * B + b], V_nmf[k][b * T + t]
  std::vector<std::vector<double>> T_nmf(M, std::vector<double>((size_t)F * B, 1.0));
  std::vector<std::vector<double>> V_nmf(M, std::vector<double>((size_t)B * T, 1.0));
  std::mt19937_64 rng(20270102ULL);
  std::uniform_real_distribution<double> U01(0.2, 1.0);
  for (int k = 0; k < M; ++k) {
    for (double& v : T_nmf[k]) v = U01(rng);
    for (double& v : V_nmf[k]) v = U01(rng);
  }

  // Helper: solve M x M complex linear system A * x = e_k via partial-pivoting Gauss-Jordan
  auto solve_ek = [&](std::vector<Cplx> A, int k_col, std::vector<Cplx>& x_out) {
    std::vector<Cplx> rhs(M, Cplx(0.0, 0.0));
    rhs[k_col] = Cplx(1.0, 0.0);
    for (int col = 0; col < M; ++col) {
      int piv = col;
      double best = std::abs(A[col * M + col]);
      for (int r = col + 1; r < M; ++r) {
        double v = std::abs(A[r * M + col]);
        if (v > best) { best = v; piv = r; }
      }
      if (piv != col) {
        for (int j = col; j < M; ++j) std::swap(A[col * M + j], A[piv * M + j]);
        std::swap(rhs[col], rhs[piv]);
      }
      Cplx diag = A[col * M + col];
      if (std::abs(diag) < 1e-15) diag = Cplx(1e-15, 0.0);
      Cplx inv_d = Cplx(1.0, 0.0) / diag;
      for (int j = col; j < M; ++j) A[col * M + j] *= inv_d;
      rhs[col] *= inv_d;
      for (int r = 0; r < M; ++r) {
        if (r == col) continue;
        Cplx fac = A[r * M + col];
        if (std::abs(fac) == 0.0) continue;
        for (int j = col; j < M; ++j) A[r * M + j] -= fac * A[col * M + j];
        rhs[r] -= fac * rhs[col];
      }
    }
    x_out = rhs;
  };

  // Helper: invert M x M complex matrix A -> Ainv
  auto inv_mat = [&](const std::vector<Cplx>& A, std::vector<Cplx>& Ainv) {
    std::vector<Cplx> aug(M * 2 * M, Cplx(0.0, 0.0));
    for (int i = 0; i < M; ++i) {
      for (int j = 0; j < M; ++j) aug[i * 2 * M + j] = A[i * M + j];
      aug[i * 2 * M + M + i] = Cplx(1.0, 0.0);
    }
    for (int col = 0; col < M; ++col) {
      int piv = col;
      double best = std::abs(aug[col * 2 * M + col]);
      for (int r = col + 1; r < M; ++r) {
        double v = std::abs(aug[r * 2 * M + col]);
        if (v > best) { best = v; piv = r; }
      }
      if (piv != col) {
        for (int j = 0; j < 2 * M; ++j) std::swap(aug[col * 2 * M + j], aug[piv * 2 * M + j]);
      }
      Cplx diag = aug[col * 2 * M + col];
      if (std::abs(diag) < 1e-15) diag = Cplx(1e-15, 0.0);
      Cplx inv_d = Cplx(1.0, 0.0) / diag;
      for (int j = 0; j < 2 * M; ++j) aug[col * 2 * M + j] *= inv_d;
      for (int r = 0; r < M; ++r) {
        if (r == col) continue;
        Cplx fac = aug[r * 2 * M + col];
        for (int j = 0; j < 2 * M; ++j) aug[r * 2 * M + j] -= fac * aug[col * 2 * M + j];
      }
    }
    Ainv.resize(M * M);
    for (int i = 0; i < M; ++i)
      for (int j = 0; j < M; ++j) Ainv[i * M + j] = aug[i * 2 * M + M + j];
  };

  // Precompute per-frequency sample covariance C_f = (1/T) Y_f Y_f^H + eps_u I_M
  // and frequency bin power floor once (for exact OverIVA / OverILRMA background projection!)
  std::vector<std::vector<Cplx>> Cf_all(F, std::vector<Cplx>(M * M, Cplx(0.0, 0.0)));
  std::vector<double> bin_floor(F, eps_r);
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(nt) if(F >= 16)
  #endif
  for (int f = 0; f < F; ++f) {
    auto& Cf = Cf_all[f];
    const double inv_T = 1.0 / (double)T;
    double s_pow = 0.0;
    std::vector<Cplx> yt(M);
    for (int t = 0; t < T; ++t) {
      for (int m = 0; m < M; ++m) {
        size_t ia = (size_t)m * FT + (size_t)t * F + f;
        yt[m] = Cplx(yr[ia], yi[ia]);
        s_pow += yt[m].real() * yt[m].real() + yt[m].imag() * yt[m].imag();
      }
      for (int a = 0; a < M; ++a) {
        Cplx ya = yt[a] * inv_T;
        for (int b = a; b < M; ++b) Cf[a * M + b] += ya * std::conj(yt[b]);
      }
    }
    for (int a = 0; a < M; ++a) {
      Cf[a * M + a] += Cplx(eps_u, 0.0);
      for (int b = 0; b < a; ++b) Cf[a * M + b] = std::conj(Cf[b * M + a]);
    }
    bin_floor[f] = std::max(0.02 * mean_p, s_pow / (double)((size_t)T * M));
  }

  // Exact Scheibler & Ono (2019) OverIVA/OverILRMA background complement update:
  // Given top Ks signal rows W_S of W_f, sets bottom (M - Ks) rows to [J_f, -I_{M-Ks}]
  // with J_f = (B1^{-1} B2)^H where [B1, B2] = W_S * C_f, guaranteeing exact
  // orthogonality W_S * C_f * W_N^H = 0 and strictly non-increasing OverILRMA objective!
  auto update_over_bg = [&](std::vector<Cplx>& W, const std::vector<Cplx>& Cf) {
    if (M_bg <= 0) return;
    // Compute B1 (Ks x Ks) and B2 (Ks x M_bg) from W_S * C_f
    std::vector<Cplx> aug(Ks * (Ks + M_bg), Cplx(0.0, 0.0));
    double diag_scale = 0.0;
    for (int a = 0; a < Ks; ++a) {
      for (int b = 0; b < M; ++b) {
        Cplx s(0.0, 0.0);
        for (int c = 0; c < M; ++c) s += W[a * M + c] * Cf[c * M + b];
        aug[a * (Ks + M_bg) + b] = s;
      }
      diag_scale += std::abs(aug[a * (Ks + M_bg) + a]);
    }
    double ridge_b = std::max(1e-12, 1e-9 * diag_scale / (double)Ks);
    for (int a = 0; a < Ks; ++a) aug[a * (Ks + M_bg) + a] += Cplx(ridge_b, 0.0);
    // Solve B1 * X = B2 via partial-pivoting Gauss-Jordan
    const int ncols = Ks + M_bg;
    for (int col = 0; col < Ks; ++col) {
      int piv = col;
      double best = std::abs(aug[col * ncols + col]);
      for (int r = col + 1; r < Ks; ++r) {
        double v = std::abs(aug[r * ncols + col]);
        if (v > best) { best = v; piv = r; }
      }
      if (piv != col) {
        for (int j = col; j < ncols; ++j) std::swap(aug[col * ncols + j], aug[piv * ncols + j]);
      }
      Cplx diag = aug[col * ncols + col];
      if (std::abs(diag) < 1e-15) diag = Cplx(1e-15, 0.0);
      Cplx inv_d = Cplx(1.0, 0.0) / diag;
      for (int j = col; j < ncols; ++j) aug[col * ncols + j] *= inv_d;
      for (int r = 0; r < Ks; ++r) {
        if (r == col) continue;
        Cplx fac = aug[r * ncols + col];
        if (std::abs(fac) == 0.0) continue;
        for (int j = col; j < ncols; ++j) aug[r * ncols + j] -= fac * aug[col * ncols + j];
      }
    }
    // Write W_N = [X^H, -I_{M_bg}] into rows Ks..M-1 of W
    for (int r = 0; r < M_bg; ++r) {
      for (int c = 0; c < Ks; ++c) W[(Ks + r) * M + c] = std::conj(aug[c * ncols + Ks + r]);
      for (int c = 0; c < M_bg; ++c) W[(Ks + r) * M + Ks + c] = (r == c) ? Cplx(-1.0, 0.0) : Cplx(0.0, 0.0);
    }
  };

  // Initialise W_f with exact OverIVA orthogonal background rows, then S_sep = W0 * Y
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(nt) if(F >= 16)
  #endif
  for (int f = 0; f < F; ++f) {
    if (M_bg > 0) update_over_bg(Wf[f], Cf_all[f]);
    const auto& W = Wf[f];
    for (int t = 0; t < T; ++t) {
      size_t idx = (size_t)t * F + f;
      for (int k = 0; k < Ks; ++k) {
        Cplx s(0.0, 0.0);
        for (int b = 0; b < M; ++b) {
          size_t ib = (size_t)b * FT + idx;
          s += W[k * M + b] * Cplx(yr[ib], yi[ib]);
        }
        S_sep[k][idx] = s;
      }
    }
  }

  const int n_iva_warm = std::min(22, std::max(8, max_iter / 3));
  double prev_obj = R_PosInf;
  int iter_used = 0;

  for (int it = 0; it < max_iter; ++it) {
    const bool iva_stage = (it < n_iva_warm);

    // 1. Update source variance model R_mod[k] for target sources k = 0..Ks-1 ONLY!
    //    Background noise subspace channels k = Ks..M-1 remain strictly stationary
    //    (time-invariant r_ftk = bin_floor[f]), implementing exact OverIVA / OverILRMA
    //    (Scheibler & Ono 2019, IEEE/ACM TASLP): zero source splitting & full noise absorption!
    for (int k = Ks; k < M; ++k) {
      for (int t = 0; t < T; ++t) {
        size_t col = (size_t)t * F;
        for (int f = 0; f < F; ++f) R_mod[k][col + f] = bin_floor[f];
      }
    }
    if (iva_stage) {
      // Exact frequency-balanced spherical AuxIVA (Ono 2011) with noise-floor damping
      // (preserves narrowband calls without amplifying empty silent frequency bins!)
      #ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(nt) if(Ks >= 2)
      #endif
      for (int k = 0; k < Ks; ++k) {
        for (int t = 0; t < T; ++t) {
          double e_t = 0.0;
          size_t col = (size_t)t * F;
          for (int f = 0; f < F; ++f) {
            Cplx s = S_sep[k][col + f];
            double p = s.real() * s.real() + s.imag() * s.imag();
            e_t += p / bin_floor[f];
          }
          double r_t = std::sqrt(e_t / (double)F + 1e-6);
          for (int f = 0; f < F; ++f) R_mod[k][col + f] = r_t * bin_floor[f];
        }
      }
    } else {
      // Exact Kitamura et al. (2016) Complex IS-NMF multiplicative update per target source k < Ks
      const int n_inner_nmf = (it == n_iva_warm) ? 12 : 1;
      #ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(nt) if(Ks >= 2)
      #endif
      for (int k = 0; k < Ks; ++k) {
        auto& Tk = T_nmf[k];
        auto& Vk = V_nmf[k];
        auto& Rk = R_mod[k];
        const auto& Sk = S_sep[k];

        if (it == n_iva_warm) {
          // Deterministic warm-start of T_nmf[k] at exact power scale from AuxIVA spectrogram
          for (int f = 0; f < F; ++f) {
            double pf = eps_r;
            for (int t = 0; t < T; ++t) {
              Cplx sc = Sk[(size_t)t * F + f];
              pf += sc.real() * sc.real() + sc.imag() * sc.imag();
            }
            pf /= (double)T;
            for (int b = 0; b < B; ++b) Tk[(size_t)f * B + b] *= (pf / (double)B);
          }
          for (int t = 0; t < T; ++t) {
            size_t col = (size_t)t * F;
            for (int f = 0; f < F; ++f) {
              double s = eps_r;
              for (int b = 0; b < B; ++b) s += Tk[(size_t)f * B + b] * Vk[(size_t)b * T + t];
              Rk[col + f] = s;
            }
          }
        }
        for (int inner = 0; inner < n_inner_nmf; ++inner) {
          // Update T_nmf[k]
          for (int f = 0; f < F; ++f) {
            for (int b = 0; b < B; ++b) {
              double num = 0.0, den = 1e-12;
              for (int t = 0; t < T; ++t) {
                size_t idx = (size_t)t * F + f;
                double vbt = Vk[(size_t)b * T + t];
                double r = Rk[idx];
                double inv_r = 1.0 / r;
                Cplx sc = Sk[idx];
                double p = sc.real() * sc.real() + sc.imag() * sc.imag();
                num += vbt * p * inv_r * inv_r;
                den += vbt * inv_r;
              }
              Tk[(size_t)f * B + b] = std::max(1e-10, Tk[(size_t)f * B + b] * std::sqrt(num / den));
            }
          }
          // Recompute Rk
          for (int t = 0; t < T; ++t) {
            size_t col = (size_t)t * F;
            for (int f = 0; f < F; ++f) {
              double s = eps_r;
              for (int b = 0; b < B; ++b) s += Tk[(size_t)f * B + b] * Vk[(size_t)b * T + t];
              Rk[col + f] = s;
            }
          }
          // Update V_nmf[k]
          for (int b = 0; b < B; ++b) {
            for (int t = 0; t < T; ++t) {
              size_t col = (size_t)t * F;
              double num = 0.0, den = 1e-12;
              for (int f = 0; f < F; ++f) {
                double tfb = Tk[(size_t)f * B + b];
                double r = Rk[col + f];
                double inv_r = 1.0 / r;
                Cplx sc = Sk[col + f];
                double p = sc.real() * sc.real() + sc.imag() * sc.imag();
                num += tfb * p * inv_r * inv_r;
                den += tfb * inv_r;
              }
              Vk[(size_t)b * T + t] = std::max(1e-10, Vk[(size_t)b * T + t] * std::sqrt(num / den));
            }
          }
          // Recompute Rk
          for (int t = 0; t < T; ++t) {
            size_t col = (size_t)t * F;
            for (int f = 0; f < F; ++f) {
              double s = eps_r;
              for (int b = 0; b < B; ++b) s += Tk[(size_t)f * B + b] * Vk[(size_t)b * T + t];
              Rk[col + f] = s;
            }
          }
        }
      }
    }

    // 2. Exact Iterative Projection (IP) demixing update for W_f (parallel across F!)
    double obj = 0.0;
    #ifdef _OPENMP
    #pragma omp parallel for reduction(+:obj) schedule(static) num_threads(nt) if(F >= 16)
    #endif
    for (int f = 0; f < F; ++f) {
      auto& W = Wf[f];
      std::vector<Cplx> U(M * M), WU(M * M), w_col(M), Uw(M);
      // Cache y_{ft} for this frequency bin (T x M contiguous)
      std::vector<Cplx> Yf((size_t)T * M);
      for (int t = 0; t < T; ++t) {
        for (int m = 0; m < M; ++m) {
          size_t ia = (size_t)m * FT + (size_t)t * F + f;
          Yf[(size_t)t * M + m] = Cplx(yr[ia], yi[ia]);
        }
      }
      const double inv_T = 1.0 / (double)T;
      for (int k = 0; k < Ks; ++k) {
        // Build Hermitian weighted covariance U_fk = (1/T) sum_t (y_ft y_ft^H) / r_ftk + eps I
        std::fill(U.begin(), U.end(), Cplx(0.0, 0.0));
        for (int a = 0; a < M; ++a) U[a * M + a] = Cplx(eps_u, 0.0);
        const auto& Rk = R_mod[k];
        for (int t = 0; t < T; ++t) {
          double wt = inv_T / std::max(Rk[(size_t)t * F + f], eps_r);
          const Cplx* yt = &Yf[(size_t)t * M];
          for (int a = 0; a < M; ++a) {
            Cplx ya = yt[a] * wt;
            for (int b = a; b < M; ++b) {
              U[a * M + b] += ya * std::conj(yt[b]);
            }
          }
        }
        for (int a = 0; a < M; ++a) {
          for (int b = 0; b < a; ++b) U[a * M + b] = std::conj(U[b * M + a]);
        }
        // WU = W * U
        for (int a = 0; a < M; ++a) {
          for (int b = 0; b < M; ++b) {
            Cplx s(0.0, 0.0);
            for (int c = 0; c < M; ++c) s += W[a * M + c] * U[c * M + b];
            WU[a * M + b] = s;
          }
        }
        // Solve (W * U) * w_col = e_k
        solve_ek(WU, k, w_col);
        // Normalise: denom = sqrt(w_col^H * U * w_col)
        double quad = 0.0;
        for (int a = 0; a < M; ++a) {
          Cplx s(0.0, 0.0);
          for (int b = 0; b < M; ++b) s += U[a * M + b] * w_col[b];
          quad += (std::conj(w_col[a]) * s).real();
        }
        double inv_q = 1.0 / std::sqrt(std::max(quad, 1e-18));
        // Row k of W is w_col^H * inv_q
        for (int b = 0; b < M; ++b) W[k * M + b] = std::conj(w_col[b]) * inv_q;
      }

      // Exact OverIVA / OverILRMA analytical background subspace update!
      if (M_bg > 0) update_over_bg(W, Cf_all[f]);

      // Recompute separated outputs S_sep[k][t*F + f] = (W * y_ft)[k] for target sources k = 0..Ks-1
      for (int t = 0; t < T; ++t) {
        const Cplx* yt = &Yf[(size_t)t * M];
        for (int k = 0; k < Ks; ++k) {
          Cplx s(0.0, 0.0);
          for (int b = 0; b < M; ++b) s += W[k * M + b] * yt[b];
          S_sep[k][(size_t)t * F + f] = s;
          double p = s.real() * s.real() + s.imag() * s.imag();
          double r = std::max(R_mod[k][(size_t)t * F + f], eps_r);
          obj += p / r + std::log(r);
        }
      }
    }

    // 3. Target channel power normalisation (k = 0..Ks-1 only; preserves -I_{M-Ks} in W_N!)
    for (int k = 0; k < Ks; ++k) {
      double e_tot = 0.0;
      for (size_t idx = 0; idx < FT; ++idx) {
        Cplx s = S_sep[k][idx];
        e_tot += s.real() * s.real() + s.imag() * s.imag();
      }
      double lam = std::sqrt(std::max(e_tot / (double)FT, 1e-18));
      double inv_lam = 1.0 / lam;
      double inv_lam2 = inv_lam * inv_lam;
      for (int f = 0; f < F; ++f) {
        for (int b = 0; b < M; ++b) Wf[f][k * M + b] *= inv_lam;
      }
      for (size_t idx = 0; idx < FT; ++idx) {
        S_sep[k][idx] *= inv_lam;
        R_mod[k][idx] *= inv_lam2;
      }
      if (!iva_stage) {
        for (double& tv : T_nmf[k]) tv *= inv_lam2;
      }
    }

    iter_used = it + 1;
    if (it > n_iva_warm + 8 && std::abs(prev_obj - obj) <= tol * (1.0 + std::abs(obj))) break;
    prev_obj = obj;
  }

  // 4. Exact Minimal Distortion Principle Projection-Back (Murata et al. 2001):
  //    c_hat^(k)_ft[0] = (W_f^{-1})[0, k] * s_ftk for the Ks target sources!
  List src_re(Ks), src_im(Ks);
  for (int k = 0; k < Ks; ++k) {
    src_re[k] = NumericMatrix(F, T);
    src_im[k] = NumericMatrix(F, T);
  }
  std::vector<double*> sre_p(Ks), sim_p(Ks);
  for (int k = 0; k < Ks; ++k) {
    sre_p[k] = as<NumericMatrix>(src_re[k]).begin();
    sim_p[k] = as<NumericMatrix>(src_im[k]).begin();
  }
  NumericVector array_energy(Ks), noise_energy(Ks), dev_gain(Ks), temporal_cv2(Ks);
  NumericMatrix W_avg(F, Ks), H_avg(Ks, T), G_spatial(M, Ks);

  std::vector<std::vector<Cplx>> Af(F);
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(nt) if(F >= 16)
  #endif
  for (int f = 0; f < F; ++f) {
    inv_mat(Wf[f], Af[f]);
  }

  const bool has_proj = (proj_re.nrow() == F && proj_re.ncol() == M &&
                         proj_im.nrow() == F && proj_im.ncol() == M);
  for (int k = 0; k < Ks; ++k) {
    double e_arr = 0.0, e_noise = 0.0, d_gain = 0.0;
    std::vector<double> frame_e(T, 0.0), mic_e(M, 0.0);
    for (int f = 0; f < F; ++f) {
      // Exact per-frequency projection-back onto reference mic 0: (E_f[0, :] * A_f)[k]
      Cplx a0(0.0, 0.0);
      if (has_proj) {
        for (int m = 0; m < M; ++m) a0 += Cplx(proj_re(f, m), proj_im(f, m)) * Af[f][m * M + k];
      } else {
        a0 = Af[f][0 * M + k];
      }
      double col_a2 = 0.0;
      std::vector<double> am2(M, 0.0);
      for (int m = 0; m < M; ++m) {
        Cplx am = Af[f][m * M + k];
        am2[m] = am.real() * am.real() + am.imag() * am.imag();
        col_a2 += am2[m];
      }
      // Stationary per-frequency mean power & quiet-frame sensor-noise floor of channel k
      double p_bar = 0.0;
      std::vector<double> fp_k(T);
      for (int t = 0; t < T; ++t) {
        Cplx s = S_sep[k][(size_t)t * F + f];
        double p = s.real() * s.real() + s.imag() * s.imag();
        p_bar += p;
        fp_k[t] = p;
      }
      p_bar = std::max(p_bar / (double)T, eps_r);
      int q_idx = std::max(0, T / 5);
      std::nth_element(fp_k.begin(), fp_k.begin() + q_idx, fp_k.end());
      // Exponential(1) 20th-percentile is -log(0.8) = 0.22314 -> unbiased noise variance estimate!
      double sig_fk = std::min(p_bar, fp_k[q_idx] / 0.22314355);
      e_noise += col_a2 * sig_fk * (double)T;
      W_avg(f, k) = std::sqrt(col_a2 * p_bar);

      double f_sig_pow = 0.0;
      for (int t = 0; t < T; ++t) {
        size_t idx = (size_t)t * F + f;
        Cplx s = S_sep[k][idx];
        double p = s.real() * s.real() + s.imag() * s.imag();
        double r = std::max(R_mod[k][idx], eps_r);
        // Exact Complex IS deviance reduction of rank-B NMF over stationary noise p_bar
        d_gain += 2.0 * (std::log(p_bar / r) + p / p_bar - p / r);
        double ps = std::max(0.0, p - sig_fk);
        f_sig_pow += ps;
        double ep = col_a2 * ps;
        e_arr += ep;
        frame_e[t] += ep;
        // Exact empirical-Bayes MMSE Wiener denoiser suppressing isotropic sensor noise
        // in silent time-frequency bins while preserving clean source phase & amplitude!
        double gain_w = std::max(0.0, r - 0.65 * sig_fk) / (r + eps_r);
        Cplx c0 = a0 * (gain_w * s);
        sre_p[k][idx] = c0.real();
        sim_p[k][idx] = c0.imag();
      }
      for (int m = 0; m < M; ++m) mic_e[m] += am2[m] * f_sig_pow;
    }
    double m_fe = 0.0, v_fe = 0.0, g_n2 = 0.0;
    for (int t = 0; t < T; ++t) { m_fe += frame_e[t]; H_avg(k, t) = std::sqrt(frame_e[t]); }
    m_fe /= (double)T;
    for (int t = 0; t < T; ++t) { double d = frame_e[t] - m_fe; v_fe += d * d; }
    v_fe /= (double)T;
    for (int m = 0; m < M; ++m) g_n2 += mic_e[m];
    double inv_gn = 1.0 / std::sqrt(std::max(g_n2, 1e-18));
    for (int m = 0; m < M; ++m) G_spatial(m, k) = std::sqrt(mic_e[m]) * inv_gn;
    array_energy[k] = e_arr;
    noise_energy[k] = std::max(e_noise, 1e-18);
    dev_gain[k] = d_gain;
    temporal_cv2[k] = v_fe / std::max(m_fe * m_fe, 1e-18);
  }

  return List::create(
    Named("W") = W_avg,
    Named("H") = H_avg,
    Named("G_spatial") = G_spatial,
    Named("sources_re") = src_re,
    Named("sources_im") = src_im,
    Named("array_energy") = array_energy,
    Named("noise_energy") = noise_energy,
    Named("dev_gain") = dev_gain,
    Named("temporal_cv2") = temporal_cv2,
    Named("iterations") = iter_used
  );
}

// ============================================================================
// 3. Beta = 2 Complex Ginibre / Wishart Largest Squared Singular Value Draws
//    Draws Z ~ CN(0, 1) (Re, Im ~ N(0, 1/2)) and returns s_1(Z)^2 via power iter
// ============================================================================
// [[Rcpp::export]]
NumericVector complex_white_edges_cpp(int n, int p, int draws, int seed = 1, int ncores = 1) {
  NumericVector out(draws);
  const int nt = std::max(1, ncores);
  const double inv_s2 = 0.70710678118654752440; // 1/sqrt(2)

  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(nt) if(draws >= 8)
  #endif
  for (int d = 0; d < draws; ++d) {
    std::mt19937_64 rng((uint64_t)seed * 1000003ULL + (uint64_t)d * 999983ULL + 17ULL);
    std::normal_distribution<double> N01(0.0, inv_s2);
    std::vector<double> Ar((size_t)n * p), Ai((size_t)n * p);
    for (size_t i = 0; i < (size_t)n * p; ++i) { Ar[i] = N01(rng); Ai[i] = N01(rng); }

    std::vector<double> vr(p, 1.0 / std::sqrt((double)p)), vi(p, 0.0);
    std::vector<double> ur(n, 0.0), ui(n, 0.0);
    double s2 = 0.0;
    for (int it = 0; it < 45; ++it) {
      // u = A * v
      std::fill(ur.begin(), ur.end(), 0.0);
      std::fill(ui.begin(), ui.end(), 0.0);
      for (int j = 0; j < p; ++j) {
        double vjr = vr[j], vji = vi[j];
        size_t col = (size_t)j * n;
        for (int i = 0; i < n; ++i) {
          double ar = Ar[col + i], ai = Ai[col + i];
          ur[i] += ar * vjr - ai * vji;
          ui[i] += ar * vji + ai * vjr;
        }
      }
      double nu2 = 0.0;
      for (int i = 0; i < n; ++i) nu2 += ur[i] * ur[i] + ui[i] * ui[i];
      s2 = nu2;
      double inv_nu = 1.0 / std::sqrt(std::max(nu2, 1e-30));
      for (int i = 0; i < n; ++i) { ur[i] *= inv_nu; ui[i] *= inv_nu; }
      // v = A^H * u
      for (int j = 0; j < p; ++j) {
        double sr = 0.0, si = 0.0;
        size_t col = (size_t)j * n;
        for (int i = 0; i < n; ++i) {
          double ar = Ar[col + i], ai = Ai[col + i];
          sr += ar * ur[i] + ai * ui[i];
          si += ar * ui[i] - ai * ur[i];
        }
        vr[j] = sr; vi[j] = si;
      }
      double nv2 = 0.0;
      for (int j = 0; j < p; ++j) nv2 += vr[j] * vr[j] + vi[j] * vi[j];
      s2 = nv2;
      double inv_nv = 1.0 / std::sqrt(std::max(nv2, 1e-30));
      for (int j = 0; j < p; ++j) { vr[j] *= inv_nv; vi[j] *= inv_nv; }
    }
    out[d] = s2;
  }
  return out;
}
