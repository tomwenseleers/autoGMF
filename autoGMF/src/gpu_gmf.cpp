// [[Rcpp::plugins(cpp17)]]
// ============================================================================
// gpu_gmf.cpp — Cross-Platform Zero-Dependency OpenCL GPU Backend for autoGMF
// ============================================================================
// Accelerates dense exponential-family cyclic Fisher sweeps (Gaussian, Poisson
// log/identity, Binomial logit, Gamma log/identity, NB2 log, Tweedie log) AND
// large dense/sparse matrix-vector products for Krylov partial SVD (RSpectra)
// with persistent GPU caching of (Y, W) across sweeps inside a single gmf()
// call to eliminate redundant PCIe H2D transfers.
// ============================================================================
#include <Rcpp.h>
#include "opencl_tiny.h"
#include <vector>
#include <cmath>
#include <algorithm>
#include <string>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

static const char* kGmfGpuKernelSrc = R"OCL(
inline float gmf_mean_d(float e, int link, float* d_out) {
  if (link == 0) { *d_out = 1.0f; return e; }
  if (link == 1) { float m = exp(clamp(e, -30.0f, 30.0f)); *d_out = m; return m; }
  if (link == 4) {
    float a = exp(-fabs(e));
    float m = (e >= 0.0f) ? (1.0f / (1.0f + a)) : (a / (1.0f + a));
    *d_out = a / ((1.0f + a) * (1.0f + a));
    return m;
  }
  *d_out = 1.0f;
  return e;
}

inline float gmf_var(float m, int family, float theta) {
  if (family == 0) return 1.0f;
  if (family == 1) return fmax(m, 1e-10f);
  if (family == 2) return fmax(m * (1.0f - m), 1e-10f);
  if (family == 3) return fmax(m * m, 1e-10f);
  if (family == 4) return fmax(m * m * m, 1e-10f);
  if (family == 5) return fmax(m * (1.0f + m / fmax(theta, 1e-6f)), 1e-10f);
  // family == 6: Tweedie V(mu) = mu^p (theta stores p)
  return fmax(pow(fmax(m, 1e-10f), theta), 1e-10f);
}

inline float gmf_dev(float y, float m, int family, float theta) {
  float z = y - m;
  if (family == 0) return z * z;
  if (family == 1) {
    float mp = fmax(m, 1e-10f);
    return 2.0f * ((y > 0.0f ? y * log(y / mp) : 0.0f) - (y - mp));
  }
  if (family == 2) {
    float mp = clamp(m, 1e-7f, 1.0f - 1e-7f);
    return -2.0f * ((y > 0.0f ? y * log(mp) : 0.0f) + (y < 1.0f ? (1.0f - y) * log(1.0f - mp) : 0.0f));
  }
  if (family == 3) {
    float mp = fmax(m, 1e-10f);
    float yp = fmax(y, 1e-10f);
    return 2.0f * ((yp - mp) / mp - log(yp / mp));
  }
  if (family == 5) {
    float mp = fmax(m, 1e-10f);
    float th = fmax(theta, 1e-6f);
    return 2.0f * ((y > 0.0f ? y * log(y / mp) : 0.0f) - (y + th) * log((y + th) / (mp + th)));
  }
  if (family == 6) {
    // Tweedie unit deviance: 2 * (y^(2-p)/((1-p)(2-p)) - y*m^(1-p)/(1-p) + m^(2-p)/(2-p))
    float p = theta;
    float mp = fmax(m, 1e-10f);
    float t1 = (y > 0.0f) ? (pow(y, 2.0f - p) / ((1.0f - p) * (2.0f - p))) : 0.0f;
    float t2 = (y > 0.0f) ? (y * pow(mp, 1.0f - p) / (1.0f - p)) : 0.0f;
    float t3 = pow(mp, 2.0f - p) / (2.0f - p);
    return fmax(0.0f, 2.0f * (t1 - t2 + t3));
  }
  return z * z;
}

// ----------------------------------------------------------------------------
// 1. Update U(:, q) (1 thread per row i = 0..n-1; 100% coalesced across warps!)
// ----------------------------------------------------------------------------
__kernel void update_u_col(
    __global const float* Y,
    __global const float* W,
    __global float* eta,
    __global float* b,              // U(:, q) length n
    __global const float* x,        // V(:, q) length p
    __global const float* reg_g,    // optional additive linear penalty gradient (length n)
    __global const float* reg_h,    // optional additive diagonal curvature (length n)
    const int n, const int p,
    const int family, const int link,
    const float theta, const float lo_eta, const float hi_eta,
    const float price, const float lb, const float ub,
    const float maxx, const float h_full, const int has_reg)
{
  int i = get_global_id(0);
  if (i >= n) return;
  float old = b[i];
  float g = 0.0f, h = 0.0f;
  float low_e = 1e30f, high_e = -1e30f;
  float lower = lb, upper = ub;
  int gauss_exact = (family == 0 && link == 0 && lo_eta < -1e20f && hi_eta > 1e20f);
  int logcurv = ((family == 1 && link == 1) || (family == 2 && link == 4) ||
                 (family == 5 && link == 1) || (family == 3 && link == 1) ||
                 (family == 6 && link == 1));

  for (int j = 0; j < p; ++j) {
    float xj = x[j];
    if (xj == 0.0f) continue;
    ulong idx = (ulong)i + (ulong)j * (ulong)n;
    float wj = W[idx];
    float e  = eta[idx];
    if (!gauss_exact) {
      float base = e - old * xj;
      float l1 = (lo_eta - base) / xj;
      float l2 = (hi_eta - base) / xj;
      lower = fmax(lower, fmin(l1, l2));
      upper = fmin(upper, fmax(l1, l2));
      if (e < low_e) low_e = e;
      if (e > high_e) high_e = e;
    }
    if (wj <= 0.0f) continue;
    float yj = Y[idx];
    if (gauss_exact) {
      g += wj * xj * (yj - e);
      h += wj * xj * xj;
    } else if (family == 1 && link == 1) {
      float m = exp(clamp(e, -30.0f, 30.0f));
      float wx = xj * wj;
      g += wx * (yj - m);
      h += wx * xj * m;
    } else if (family == 2 && link == 4) {
      float a = exp(-fabs(e));
      float m = (e >= 0.0f) ? (1.0f / (1.0f + a)) : (a / (1.0f + a));
      float wx = xj * wj;
      g += wx * (yj - m);
      h += wx * xj * m * (1.0f - m);
    } else if (family == 5 && link == 1) {
      float m = exp(clamp(e, -30.0f, 30.0f));
      float inv = 1.0f / (theta + m);
      float t = theta * inv, pr = m * inv;
      float wx = xj * wj;
      g += wx * t * (yj - m);
      h += wx * xj * (yj + theta) * t * pr;
    } else if (family == 3 && link == 1) {
      float ye = yj * exp(-clamp(e, -30.0f, 30.0f));
      float wx = xj * wj;
      g += wx * (ye - 1.0f);
      h += wx * xj * ye;
    } else {
      float d;
      float m = gmf_mean_d(e, link, &d);
      float t = wj * d / gmf_var(m, family, theta);
      g += xj * t * (yj - m);
      h += xj * xj * t * d;
    }
  }

  if (has_reg) {
    g -= reg_g[i];
    h += reg_h[i];
  }
  if (!(h > 0.0f) || !isfinite(g) || lower > upper) return;

  float v;
  if (gauss_exact) {
    v = (h_full > 0.0f && h < 0.005f * h_full) ? ((old * h + g) / (h + 0.02f * h_full)) : (old + g / h);
    v = clamp(v, lower, upper);
    if (price > 0.0f && h * v * v <= price) v = 0.0f;
  } else {
    v = clamp(old + g / h, lower, upper);
    float st = v - old;
    float r  = maxx * fabs(st);
    int certified = (price == 0.0f && logcurv && !has_reg && r <= 1.5f &&
                     low_e - r >= lo_eta && high_e + r <= hi_eta);
    if (!certified) {
      // Exact backtracking deviance check on GPU
      float loss0 = 0.0f, zero_loss = 0.0f;
      for (int j = 0; j < p; ++j) {
        float xj = x[j]; if (xj == 0.0f) continue;
        ulong idx = (ulong)i + (ulong)j * (ulong)n;
        float wj = W[idx]; if (wj <= 0.0f) continue;
        float d;
        loss0 += wj * gmf_dev(Y[idx], gmf_mean_d(eta[idx], link, &d), family, theta);
        if (price > 0.0f && old != 0.0f) {
          float eb = eta[idx] - old * xj;
          zero_loss += (eb >= lo_eta && eb <= hi_eta)
            ? wj * gmf_dev(Y[idx], gmf_mean_d(eb, link, &d), family, theta) : 1e30f;
        }
      }
      if (old == 0.0f) zero_loss = loss0;
      float val_best = loss0;
      for (int bt = 0; bt < 16; ++bt) {
        float dv = v - old;
        float val = has_reg ? (reg_g[i] * dv + 0.5f * reg_h[i] * dv * dv) : 0.0f;
        int ok = 1;
        for (int j = 0; j < p; ++j) {
          float xj = x[j]; if (xj == 0.0f) continue;
          ulong idx = (ulong)i + (ulong)j * (ulong)n;
          float et = eta[idx] + xj * dv;
          if (et < lo_eta || et > hi_eta || !isfinite(et)) { ok = 0; break; }
          float wj = W[idx]; if (wj <= 0.0f) continue;
          float d;
          val += wj * gmf_dev(Y[idx], gmf_mean_d(et, link, &d), family, theta);
        }
        if (ok && isfinite(val) && val <= loss0 + 1e-6f * fmax(1.0f, loss0)) {
          val_best = val; break;
        }
        if (bt == 15) { v = old; val_best = loss0; break; }
        v = 0.5f * (old + v);
      }
      if (price > 0.0f && zero_loss - val_best <= price) v = 0.0f;
    }
  }

  float delta = v - old;
  if (delta != 0.0f) {
    b[i] = v;
    for (int j = 0; j < p; ++j) {
      float xj = x[j];
      if (xj != 0.0f) eta[(ulong)i + (ulong)j * (ulong)n] += xj * delta;
    }
  }
}

// ----------------------------------------------------------------------------
// 2. Update V(:, q) (1 work-group of 128 threads per column j = 0..p-1; 100% coalesced!)
// ----------------------------------------------------------------------------
__kernel void update_v_col(
    __global const float* Y,
    __global const float* W,
    __global float* eta,
    __global float* b,              // V(:, q) length p
    __global const float* x,        // U(:, q) length n
    __global const float* reg_g,
    __global const float* reg_h,
    const int n, const int p,
    const int family, const int link,
    const float theta, const float lo_eta, const float hi_eta,
    const float price, const float lb, const float ub,
    const float maxx, const float h_full, const int has_reg)
{
  int j = get_group_id(0);
  if (j >= p) return;
  int lid = get_local_id(0);
  int lsz = get_local_size(0);

  __local float sg[128];
  __local float sh[128];
  __local float slb[128];
  __local float sub[128];
  __local float slow[128];
  __local float shigh[128];
  __local float s_delta;
  __local float s_v;
  __local float s_loss0;
  __local float s_zloss;
  __local int   s_need_bt;

  float old = b[j];
  float g = 0.0f, h = 0.0f;
  float lower = lb, upper = ub;
  float low_e = 1e30f, high_e = -1e30f;
  int gauss_exact = (family == 0 && link == 0 && lo_eta < -1e20f && hi_eta > 1e20f);
  int logcurv = ((family == 1 && link == 1) || (family == 2 && link == 4) ||
                 (family == 5 && link == 1) || (family == 3 && link == 1) ||
                 (family == 6 && link == 1));
  ulong col_off = (ulong)j * (ulong)n;

  for (int i = lid; i < n; i += lsz) {
    float xi = x[i];
    if (xi == 0.0f) continue;
    ulong idx = col_off + (ulong)i;
    float wi = W[idx];
    float e  = eta[idx];
    if (!gauss_exact) {
      float base = e - old * xi;
      float l1 = (lo_eta - base) / xi;
      float l2 = (hi_eta - base) / xi;
      lower = fmax(lower, fmin(l1, l2));
      upper = fmin(upper, fmax(l1, l2));
      if (e < low_e) low_e = e;
      if (e > high_e) high_e = e;
    }
    if (wi <= 0.0f) continue;
    float yi = Y[idx];
    if (gauss_exact) {
      g += wi * xi * (yi - e);
      h += wi * xi * xi;
    } else if (family == 1 && link == 1) {
      float m = exp(clamp(e, -30.0f, 30.0f));
      float wx = xi * wi;
      g += wx * (yi - m);
      h += wx * xi * m;
    } else if (family == 2 && link == 4) {
      float a = exp(-fabs(e));
      float m = (e >= 0.0f) ? (1.0f / (1.0f + a)) : (a / (1.0f + a));
      float wx = xi * wi;
      g += wx * (yi - m);
      h += wx * xi * m * (1.0f - m);
    } else if (family == 5 && link == 1) {
      float m = exp(clamp(e, -30.0f, 30.0f));
      float inv = 1.0f / (theta + m);
      float t = theta * inv, pr = m * inv;
      float wx = xi * wi;
      g += wx * t * (yi - m);
      h += wx * xi * (yi + theta) * t * pr;
    } else if (family == 3 && link == 1) {
      float ye = yi * exp(-clamp(e, -30.0f, 30.0f));
      float wx = xi * wi;
      g += wx * (ye - 1.0f);
      h += wx * xi * ye;
    } else {
      float d;
      float m = gmf_mean_d(e, link, &d);
      float t = wi * d / gmf_var(m, family, theta);
      g += xi * t * (yi - m);
      h += xi * xi * t * d;
    }
  }

  sg[lid] = g; sh[lid] = h;
  slb[lid] = lower; sub[lid] = upper;
  slow[lid] = low_e; shigh[lid] = high_e;
  barrier(CLK_LOCAL_MEM_FENCE);

  for (int stride = lsz >> 1; stride > 0; stride >>= 1) {
    if (lid < stride) {
      sg[lid]   += sg[lid + stride];
      sh[lid]   += sh[lid + stride];
      slb[lid]   = fmax(slb[lid], slb[lid + stride]);
      sub[lid]   = fmin(sub[lid], sub[lid + stride]);
      slow[lid]  = fmin(slow[lid], slow[lid + stride]);
      shigh[lid] = fmax(shigh[lid], shigh[lid + stride]);
    }
    barrier(CLK_LOCAL_MEM_FENCE);
  }

  if (lid == 0) {
    float gt = sg[0] - (has_reg ? reg_g[j] : 0.0f);
    float ht = sh[0] + (has_reg ? reg_h[j] : 0.0f);
    float lo_b = slb[0], hi_b = sub[0];
    s_delta = 0.0f; s_v = old; s_need_bt = 0;
    if (ht > 0.0f && isfinite(gt) && lo_b <= hi_b) {
      if (gauss_exact) {
        float v = (h_full > 0.0f && ht < 0.005f * h_full) ? ((old * ht + gt) / (ht + 0.02f * h_full)) : (old + gt / ht);
        v = clamp(v, lo_b, hi_b);
        if (price > 0.0f && ht * v * v <= price) v = 0.0f;
        s_v = v; s_delta = v - old;
      } else {
        float v = clamp(old + gt / ht, lo_b, hi_b);
        float st = v - old;
        float r  = maxx * fabs(st);
        int certified = (price == 0.0f && logcurv && !has_reg && r <= 1.5f &&
                         slow[0] - r >= lo_eta && shigh[0] + r <= hi_eta);
        s_v = v; s_delta = st;
        if (!certified) s_need_bt = 1;
      }
    }
  }
  barrier(CLK_LOCAL_MEM_FENCE);

  if (s_need_bt) {
    // Cooperative backtracking deviance check across all 128 threads in work-group
    float l0 = 0.0f, lz = 0.0f;
    for (int i = lid; i < n; i += lsz) {
      float xi = x[i]; if (xi == 0.0f) continue;
      ulong idx = col_off + (ulong)i;
      float wi = W[idx]; if (wi <= 0.0f) continue;
      float d;
      l0 += wi * gmf_dev(Y[idx], gmf_mean_d(eta[idx], link, &d), family, theta);
      if (price > 0.0f && old != 0.0f) {
        float eb = eta[idx] - old * xi;
        lz += (eb >= lo_eta && eb <= hi_eta)
          ? wi * gmf_dev(Y[idx], gmf_mean_d(eb, link, &d), family, theta) : 1e30f;
      }
    }
    sg[lid] = l0; sh[lid] = lz;
    barrier(CLK_LOCAL_MEM_FENCE);
    for (int stride = lsz >> 1; stride > 0; stride >>= 1) {
      if (lid < stride) { sg[lid] += sg[lid + stride]; sh[lid] += sh[lid + stride]; }
      barrier(CLK_LOCAL_MEM_FENCE);
    }
    if (lid == 0) { s_loss0 = sg[0]; s_zloss = (old == 0.0f) ? sg[0] : sh[0]; }
    barrier(CLK_LOCAL_MEM_FENCE);

    float v_try = s_v;
    for (int bt = 0; bt < 16; ++bt) {
      float dv = v_try - old;
      float vl = 0.0f;
      int bad = 0;
      for (int i = lid; i < n; i += lsz) {
        float xi = x[i]; if (xi == 0.0f) continue;
        ulong idx = col_off + (ulong)i;
        float et = eta[idx] + xi * dv;
        if (et < lo_eta || et > hi_eta || !isfinite(et)) { bad = 1; break; }
        float wi = W[idx]; if (wi <= 0.0f) continue;
        float d;
        vl += wi * gmf_dev(Y[idx], gmf_mean_d(et, link, &d), family, theta);
      }
      sg[lid] = bad ? 1e30f : vl;
      barrier(CLK_LOCAL_MEM_FENCE);
      for (int stride = lsz >> 1; stride > 0; stride >>= 1) {
        if (lid < stride) sg[lid] += sg[lid + stride];
        barrier(CLK_LOCAL_MEM_FENCE);
      }
      if (lid == 0) {
        float tot = sg[0] + (has_reg ? (reg_g[j] * dv + 0.5f * reg_h[j] * dv * dv) : 0.0f);
        if (isfinite(tot) && tot <= s_loss0 + 1e-6f * fmax(1.0f, s_loss0)) {
          if (price > 0.0f && s_zloss - tot <= price) v_try = 0.0f;
          s_v = v_try; s_delta = v_try - old; s_need_bt = 0;
        } else if (bt == 15) {
          s_v = old; s_delta = 0.0f; s_need_bt = 0;
        } else {
          s_v = 0.5f * (old + v_try);
        }
      }
      barrier(CLK_LOCAL_MEM_FENCE);
      if (!s_need_bt) break;
      v_try = s_v;
    }
  }

  float delta = s_delta;
  if (delta != 0.0f) {
    if (lid == 0) b[j] = s_v;
    for (int i = lid; i < n; i += lsz) {
      float xi = x[i];
      if (xi != 0.0f) eta[col_off + (ulong)i] += xi * delta;
    }
  }
}

// ----------------------------------------------------------------------------
// 3. Dense column-major MatVec (y_out = Y * v and z_out = Y^T * u) for GPU SVD
// ----------------------------------------------------------------------------
__kernel void dense_mv_colmajor(__global const float* Y, __global const float* v,
                                __global float* out, const int n, const int p) {
  int i = get_global_id(0);
  if (i >= n) return;
  float acc = 0.0f;
  for (int j = 0; j < p; ++j) acc += Y[(ulong)i + (ulong)j * (ulong)n] * v[j];
  out[i] = acc;
}

__kernel void dense_tmv_colmajor(__global const float* Y, __global const float* u,
                                 __global float* out, const int n, const int p) {
  int j = get_group_id(0);
  if (j >= p) return;
  int lid = get_local_id(0);
  int lsz = get_local_size(0);
  __local float s[128];
  ulong off = (ulong)j * (ulong)n;
  float acc = 0.0f;
  for (int i = lid; i < n; i += lsz) acc += Y[off + (ulong)i] * u[i];
  s[lid] = acc;
  barrier(CLK_LOCAL_MEM_FENCE);
  for (int st = lsz >> 1; st > 0; st >>= 1) {
    if (lid < st) s[lid] += s[lid + st];
    barrier(CLK_LOCAL_MEM_FENCE);
  }
  if (lid == 0) out[j] = s[0];
}

// ----------------------------------------------------------------------------
// 4. GPU-Resident Fisher Score + Row/Col Scale & Power Iteration for .starts()
// ----------------------------------------------------------------------------
__kernel void compute_fisher_sw(__global const float* Y, __global const float* W,
                                __global const float* eta,
                                __global float* S_out, __global float* row_w,
                                __global float* col_w,
                                const int n, const int p,
                                const int family, const int link, const float theta) {
  int i = get_global_id(0);
  if (i >= n) return;
  float rw = 0.0f;
  for (int j = 0; j < p; ++j) {
    ulong idx = (ulong)i + (ulong)j * (ulong)n;
    float wj = W[idx];
    if (wj <= 0.0f) { S_out[idx] = 0.0f; continue; }
    float d;
    float m = gmf_mean_d(eta[idx], link, &d);
    float inv_v = 1.0f / gmf_var(m, family, theta);
    float t = wj * d * inv_v;
    S_out[idx] = t * (Y[idx] - m);
    rw += t * d;
  }
  row_w[i] = sqrt(fmax(rw / (float)p, 1e-14f));
}

__kernel void compute_fisher_colw(__global const float* W, __global const float* eta,
                                  __global float* col_w, const int n, const int p,
                                  const int family, const int link, const float theta) {
  int j = get_group_id(0);
  if (j >= p) return;
  int lid = get_local_id(0), lsz = get_local_size(0);
  __local float s[128];
  ulong off = (ulong)j * (ulong)n;
  float cw = 0.0f;
  for (int i = lid; i < n; i += lsz) {
    ulong idx = off + (ulong)i;
    float wi = W[idx];
    if (wi <= 0.0f) continue;
    float d;
    float m = gmf_mean_d(eta[idx], link, &d);
    cw += wi * d * d / gmf_var(m, family, theta);
  }
  s[lid] = cw;
  barrier(CLK_LOCAL_MEM_FENCE);
  for (int st = lsz >> 1; st > 0; st >>= 1) {
    if (lid < st) s[lid] += s[lid + st];
    barrier(CLK_LOCAL_MEM_FENCE);
  }
  if (lid == 0) col_w[j] = sqrt(fmax(s[0] / (float)n, 1e-14f));
}

__kernel void scale_score_b(__global float* S, __global const float* r,
                            __global const float* c, const int n, const int p) {
  int i = get_global_id(0);
  if (i >= n) return;
  float inv_ri = 1.0f / r[i];
  for (int j = 0; j < p; ++j) {
    ulong idx = (ulong)i + (ulong)j * (ulong)n;
    S[idx] = S[idx] * inv_ri / c[j];
  }
}
)OCL";

// Persistent GPU cache for (Y, W) so repeated sweeps inside gmf() avoid PCIe H2D copies!
struct GmfGpuCache {
  const double* y_ptr = nullptr;
  const double* w_ptr = nullptr;
  int n = 0, p = 0;
  double y_sig = 0.0, w_sig = 0.0;
  ocl::cl_mem d_y = nullptr;
  ocl::cl_mem d_w = nullptr;
  ocl::cl_mem d_eta = nullptr;
  size_t eta_cap = 0;
  ocl::cl_kernel k_u = nullptr, k_v = nullptr, k_mv = nullptr, k_tmv = nullptr;
  ocl::cl_kernel k_fsw = nullptr, k_fcw = nullptr, k_scb = nullptr;

  void release_data() {
    auto& rt = ocl::Runtime::instance();
    if (d_y) { rt.ReleaseMemObject(d_y); d_y = nullptr; }
    if (d_w) { rt.ReleaseMemObject(d_w); d_w = nullptr; }
    if (d_eta) { rt.ReleaseMemObject(d_eta); d_eta = nullptr; eta_cap = 0; }
    y_ptr = nullptr; w_ptr = nullptr; n = 0; p = 0;
  }

  bool ensure_kernels() {
    auto& rt = ocl::Runtime::instance();
    if (!rt.init()) return false;
    if (k_u && k_v && k_mv && k_tmv && k_fsw && k_fcw && k_scb) return true;
    ocl::cl_program prog = rt.get_or_build_program("gmf_gpu_v2", kGmfGpuKernelSrc);
    if (!prog) return false;
    ocl::cl_int err = 0;
    k_u   = rt.CreateKernel(prog, "update_u_col", &err);
    k_v   = rt.CreateKernel(prog, "update_v_col", &err);
    k_mv  = rt.CreateKernel(prog, "dense_mv_colmajor", &err);
    k_tmv = rt.CreateKernel(prog, "dense_tmv_colmajor", &err);
    k_fsw = rt.CreateKernel(prog, "compute_fisher_sw", &err);
    k_fcw = rt.CreateKernel(prog, "compute_fisher_colw", &err);
    k_scb = rt.CreateKernel(prog, "scale_score_b", &err);
    return (k_u && k_v && k_mv && k_tmv && k_fsw && k_fcw && k_scb);
  }

  static double quick_sig(const double* ptr, size_t len) {
    if (len == 0) return 0.0;
    return ptr[0] * 1.13 + ptr[len / 2] * 2.71 + ptr[len - 1] * 3.17 +
           ptr[len / 3] * 0.59 + ptr[(2 * len) / 3] * 1.91;
  }

  void ensure_yw(const double* py, const double* pw, int nrow, int ncol) {
    auto& rt = ocl::Runtime::instance();
    size_t N = (size_t)nrow * (size_t)ncol;
    double ys = quick_sig(py, N);
    double ws = pw ? quick_sig(pw, N) : 0.0;
    if (d_y && n == nrow && p == ncol && y_ptr == py && y_sig == ys &&
        (!pw || (d_w && w_ptr == pw && w_sig == ws))) {
      return; // Cache HIT: ZERO PCIe upload!
    }
    release_data();
    size_t est_bytes = N * 4 * (pw ? 3 : 2);
    if (est_bytes > (size_t)(0.80 * (double)rt.devices[rt.active_idx].global_mem)) {
      stop("Matrix exceeds 80% of GPU VRAM; falling back to CPU.");
    }
    std::vector<float> fy(N);
    for (size_t i = 0; i < N; ++i) fy[i] = (float)py[i];
    ocl::cl_int err = 0;
    d_y = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_ONLY | ocl::CL_MEM_COPY_HOST_PTR,
                          N * 4, fy.data(), &err);
    if (err != ocl::CL_SUCCESS || !d_y) stop("OpenCL d_y allocation failed.");
    if (pw) {
      std::vector<float> fw(N);
      for (size_t i = 0; i < N; ++i) fw[i] = (float)pw[i];
      d_w = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_ONLY | ocl::CL_MEM_COPY_HOST_PTR,
                            N * 4, fw.data(), &err);
      if (err != ocl::CL_SUCCESS || !d_w) { release_data(); stop("OpenCL d_w allocation failed."); }
    }
    y_ptr = py; w_ptr = pw; n = nrow; p = ncol; y_sig = ys; w_sig = ws;
  }

  static GmfGpuCache& instance() {
    static GmfGpuCache c;
    return c;
  }
};

} // anonymous namespace

// [[Rcpp::export]]
bool gmf_gpu_available_cpp() {
  return ocl::Runtime::instance().init();
}

// [[Rcpp::export]]
List gmf_gpu_info_cpp() {
  auto& rt = ocl::Runtime::instance();
  bool ok = rt.init();
  int nd = (int)rt.devices.size();
  CharacterVector name(nd), vendor(nd), platform(nd);
  IntegerVector cu(nd), max_wg(nd);
  NumericVector vram_mb(nd), local_kb(nd);
  LogicalVector fp64(nd), active(nd);
  for (int i = 0; i < nd; ++i) {
    const auto& d = rt.devices[i];
    name[i] = d.name; vendor[i] = d.vendor; platform[i] = d.platform_name;
    cu[i] = (int)d.compute_units; max_wg[i] = (int)d.max_wg;
    vram_mb[i] = (double)d.global_mem / (1024.0 * 1024.0);
    local_kb[i] = (double)d.local_mem / 1024.0;
    fp64[i] = d.has_fp64; active[i] = (i == rt.active_idx);
  }
  return List::create(
    Named("available") = ok,
    Named("reason") = ok ? std::string("ok") : rt.last_error,
    Named("devices") = DataFrame::create(
      Named("device") = seq_len(nd),
      Named("name") = name, Named("vendor") = vendor, Named("platform") = platform,
      Named("compute_units") = cu, Named("vram_mb") = vram_mb,
      Named("local_kb") = local_kb, Named("fp64") = fp64, Named("active") = active,
      Named("stringsAsFactors") = false
    )
  );
}

// [[Rcpp::export]]
void gmf_gpu_clear_cache_cpp() {
  GmfGpuCache::instance().release_data();
}

// GPU-accelerated matrix-vector product (for RSpectra::svds on large dense matrices)
// [[Rcpp::export]]
NumericVector gmf_gpu_matvec_cpp(NumericMatrix Y, NumericVector v, bool transpose = false) {
  auto& rt = ocl::Runtime::instance();
  auto& cache = GmfGpuCache::instance();
  if (!cache.ensure_kernels()) stop("OpenCL GPU unavailable: " + rt.last_error);
  int n = Y.nrow(), p = Y.ncol();
  cache.ensure_yw(Y.begin(), nullptr, n, p);

  int in_len = transpose ? n : p;
  int out_len = transpose ? p : n;
  std::vector<float> fv(in_len), fout(out_len);
  for (int i = 0; i < in_len; ++i) fv[i] = (float)v[i];

  ocl::cl_int err = 0;
  ocl::cl_mem d_in = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_ONLY | ocl::CL_MEM_COPY_HOST_PTR,
                                     (size_t)in_len * 4, fv.data(), &err);
  ocl::cl_mem d_out = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_WRITE_ONLY,
                                      (size_t)out_len * 4, nullptr, &err);
  if (!d_in || !d_out) {
    if (d_in) rt.ReleaseMemObject(d_in);
    if (d_out) rt.ReleaseMemObject(d_out);
    stop("OpenCL matvec buffer allocation failed.");
  }

  ocl::cl_kernel kern = transpose ? cache.k_tmv : cache.k_mv;
  rt.SetKernelArg(kern, 0, sizeof(cache.d_y), &cache.d_y);
  rt.SetKernelArg(kern, 1, sizeof(d_in), &d_in);
  rt.SetKernelArg(kern, 2, sizeof(d_out), &d_out);
  rt.SetKernelArg(kern, 3, sizeof(int), &n);
  rt.SetKernelArg(kern, 4, sizeof(int), &p);
  if (transpose) {
    size_t lsz = 128, gsz = (size_t)p * 128;
    rt.EnqueueNDRangeKernel(rt.queue, kern, 1, nullptr, &gsz, &lsz, 0, nullptr, nullptr);
  } else {
    size_t lsz = 128, gsz = ((size_t)n + 127) / 128 * 128;
    rt.EnqueueNDRangeKernel(rt.queue, kern, 1, nullptr, &gsz, &lsz, 0, nullptr, nullptr);
  }
  rt.EnqueueReadBuffer(rt.queue, d_out, ocl::CL_TRUE, 0, (size_t)out_len * 4, fout.data(), 0, nullptr, nullptr);
  rt.ReleaseMemObject(d_in);
  rt.ReleaseMemObject(d_out);

  NumericVector out(out_len);
  for (int i = 0; i < out_len; ++i) out[i] = (double)fout[i];
  return out;
}

// Helper for sparse Laplacian + angular majorisation gradient/curvature on host (O(nnz(L) + m*k), microseconds)
static void build_side_reg_f(const std::vector<float>& F_all, int m, int k, int q,
                             double ang_pen,
                             const int* lp, const int* li, const double* lx, int l_ncol, double g_lam,
                             std::vector<float>& rg, std::vector<float>& rh, int& has_reg) {
  has_reg = 0;
  rg.assign(m, 0.0f);
  rh.assign(m, 0.0f);
  const float* b = F_all.data() + (size_t)q * m;
  if (g_lam > 0.0 && l_ncol == m) {
    has_reg = 1;
    // Exact separable majoriser using L <= 2 * diag(L) for symmetric graph Laplacian L = D - W:
    //   grad_j = g_lam * (L b)_j,  curv_j = 2 * g_lam * L_jj  (strictly monotone!)
    for (int col = 0; col < m; ++col) {
      float bc = b[col];
      for (int idx = lp[col]; idx < lp[col + 1]; ++idx) {
        int row = li[idx];
        double val = lx[idx];
        rg[row] += (float)(g_lam * val * bc);
        if (row == col && val > 0.0) rh[row] += (float)(2.0 * g_lam * val);
      }
    }
  }
  if (ang_pen > 0.0 && k > 1) {
    has_reg = 1;
    for (int r = 0; r < k; ++r) {
      if (r == q) continue;
      const float* fr = F_all.data() + (size_t)r * m;
      double dot = 0.0;
      for (int j = 0; j < m; ++j) dot += (double)b[j] * (double)fr[j];
      double c = ang_pen * dot;
      for (int j = 0; j < m; ++j) {
        rg[j] += (float)(c * fr[j]);
        rh[j] += (float)(ang_pen * (double)fr[j] * (double)fr[j]);
      }
    }
  }
}

// [[Rcpp::export]]
List coordinate_sweep_gpu(NumericMatrix y, NumericMatrix w,
                          NumericMatrix eta0, NumericMatrix U0, NumericMatrix V0,
                          NumericVector cfg, NumericVector prices,
                          LogicalVector nn_mode, NumericVector ub_mode, NumericVector ang_mode,
                          int cycles, int side,
                          IntegerVector lu_p, IntegerVector lu_i, NumericVector lu_x,
                          IntegerVector lv_p, IntegerVector lv_i, NumericVector lv_x,
                          NumericVector graph_lam) {
  auto& rt = ocl::Runtime::instance();
  auto& cache = GmfGpuCache::instance();
  if (!cache.ensure_kernels()) stop("OpenCL GPU unavailable: " + rt.last_error);

  int n = y.nrow(), p = y.ncol(), k = U0.ncol();
  int fam = (int)cfg[0], link = (int)cfg[1];
  float theta = (float)cfg[2];
  float lo_eta = std::isfinite(cfg[3]) ? (float)cfg[3] : -1e30f;
  float hi_eta = std::isfinite(cfg[4]) ? (float)cfg[4] :  1e30f;
  double phi = cfg[5];

  // Ensure supported native GPU family/link combination (fallback to CPU otherwise)
  if (!(link == 0 || link == 1 || link == 4) || fam < 0 || fam > 6 || fam == 4) {
    stop("Unsupported family/link on GPU kernel; falling back to CPU.");
  }

  cache.ensure_yw(y.begin(), w.begin(), n, p);
  size_t N = (size_t)n * (size_t)p;
  ocl::cl_int err = 0;
  if (!cache.d_eta || cache.eta_cap < N) {
    if (cache.d_eta) rt.ReleaseMemObject(cache.d_eta);
    cache.d_eta = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_WRITE, N * 4, nullptr, &err);
    if (err != ocl::CL_SUCCESS || !cache.d_eta) stop("OpenCL d_eta allocation failed.");
    cache.eta_cap = N;
  }

  std::vector<float> feta(N);
  const double* pe0 = eta0.begin();
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) if(N >= 65536)
#endif
  for (size_t i = 0; i < N; ++i) feta[i] = (float)pe0[i];
  rt.EnqueueWriteBuffer(rt.queue, cache.d_eta, ocl::CL_FALSE, 0, N * 4, feta.data(), 0, nullptr, nullptr);

  std::vector<float> fU((size_t)n * k), fV((size_t)p * k);
  for (size_t i = 0; i < fU.size(); ++i) fU[i] = (float)U0[i];
  for (size_t i = 0; i < fV.size(); ++i) fV[i] = (float)V0[i];

  ocl::cl_mem d_u = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_WRITE, (size_t)n * 4, nullptr, &err);
  ocl::cl_mem d_v = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_WRITE, (size_t)p * 4, nullptr, &err);
  ocl::cl_mem d_rg = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_ONLY, (size_t)std::max(n, p) * 4, nullptr, &err);
  ocl::cl_mem d_rh = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_ONLY, (size_t)std::max(n, p) * 4, nullptr, &err);
  if (!d_u || !d_v || !d_rg || !d_rh) {
    if (d_u) rt.ReleaseMemObject(d_u);
    if (d_v) rt.ReleaseMemObject(d_v);
    if (d_rg) rt.ReleaseMemObject(d_rg);
    if (d_rh) rt.ReleaseMemObject(d_rh);
    stop("OpenCL factor buffer allocation failed.");
  }

  bool nn_u = nn_mode[0], nn_v = nn_mode[1];
  float ub_u = std::isfinite(ub_mode[0]) ? (float)ub_mode[0] : 1e30f;
  float ub_v = std::isfinite(ub_mode[1]) ? (float)ub_mode[1] : 1e30f;
  float lb_u = nn_u ? 0.0f : (std::isfinite(ub_mode[0]) ? -ub_u : -1e30f);
  float lb_v = nn_v ? 0.0f : (std::isfinite(ub_mode[1]) ? -ub_v : -1e30f);
  double ang_u = phi * ang_mode[0], ang_v = phi * ang_mode[1];
  double glam_u = phi * graph_lam[0], glam_v = phi * graph_lam[1];
  int lu_ncol = lu_p.size() > 1 ? (int)lu_p.size() - 1 : 0;
  int lv_ncol = lv_p.size() > 1 ? (int)lv_p.size() - 1 : 0;

  std::vector<float> rg, rh;

  for (int sc_idx = 0; sc_idx < 2; ++sc_idx) {
    bool score = (sc_idx == 1);
    if ((side == 1 && score) || (side == 2 && !score)) continue;
    float price_f = (float)(phi * prices[score ? 0 : 1]);
    float lb = score ? lb_u : lb_v;
    float ub = score ? ub_u : ub_v;

    for (int pass = 0; pass < cycles; ++pass) {
      for (int q = 0; q < k; ++q) {
        float* uq = fU.data() + (size_t)q * n;
        float* vq = fV.data() + (size_t)q * p;
        const float* x_host = score ? vq : uq;
        int x_len = score ? p : n;
        float maxx = 0.0f, h_full = 0.0f;
        for (int i = 0; i < x_len; ++i) {
          float ax = std::abs(x_host[i]);
          if (ax > maxx) maxx = ax;
          h_full += x_host[i] * x_host[i];
        }
        if (maxx == 0.0f) {
          if (score) std::fill(uq, uq + n, 0.0f);
          else       std::fill(vq, vq + p, 0.0f);
          continue;
        }

        int has_reg = 0;
        if (score) {
          build_side_reg_f(fU, n, k, q, ang_u,
                           lu_ncol ? lu_p.begin() : nullptr, lu_ncol ? lu_i.begin() : nullptr,
                           lu_ncol ? lu_x.begin() : nullptr, lu_ncol, glam_u, rg, rh, has_reg);
        } else {
          build_side_reg_f(fV, p, k, q, ang_v,
                           lv_ncol ? lv_p.begin() : nullptr, lv_ncol ? lv_i.begin() : nullptr,
                           lv_ncol ? lv_x.begin() : nullptr, lv_ncol, glam_v, rg, rh, has_reg);
        }

        rt.EnqueueWriteBuffer(rt.queue, d_u, ocl::CL_FALSE, 0, (size_t)n * 4, uq, 0, nullptr, nullptr);
        rt.EnqueueWriteBuffer(rt.queue, d_v, ocl::CL_FALSE, 0, (size_t)p * 4, vq, 0, nullptr, nullptr);
        if (has_reg) {
          int m_len = score ? n : p;
          rt.EnqueueWriteBuffer(rt.queue, d_rg, ocl::CL_FALSE, 0, (size_t)m_len * 4, rg.data(), 0, nullptr, nullptr);
          rt.EnqueueWriteBuffer(rt.queue, d_rh, ocl::CL_FALSE, 0, (size_t)m_len * 4, rh.data(), 0, nullptr, nullptr);
        }

        ocl::cl_kernel kern = score ? cache.k_u : cache.k_v;
        ocl::cl_mem d_b = score ? d_u : d_v;
        ocl::cl_mem d_x = score ? d_v : d_u;
        rt.SetKernelArg(kern, 0, sizeof(cache.d_y), &cache.d_y);
        rt.SetKernelArg(kern, 1, sizeof(cache.d_w), &cache.d_w);
        rt.SetKernelArg(kern, 2, sizeof(cache.d_eta), &cache.d_eta);
        rt.SetKernelArg(kern, 3, sizeof(d_b), &d_b);
        rt.SetKernelArg(kern, 4, sizeof(d_x), &d_x);
        rt.SetKernelArg(kern, 5, sizeof(d_rg), &d_rg);
        rt.SetKernelArg(kern, 6, sizeof(d_rh), &d_rh);
        rt.SetKernelArg(kern, 7, sizeof(int), &n);
        rt.SetKernelArg(kern, 8, sizeof(int), &p);
        rt.SetKernelArg(kern, 9, sizeof(int), &fam);
        rt.SetKernelArg(kern, 10, sizeof(int), &link);
        rt.SetKernelArg(kern, 11, sizeof(float), &theta);
        rt.SetKernelArg(kern, 12, sizeof(float), &lo_eta);
        rt.SetKernelArg(kern, 13, sizeof(float), &hi_eta);
        rt.SetKernelArg(kern, 14, sizeof(float), &price_f);
        rt.SetKernelArg(kern, 15, sizeof(float), &lb);
        rt.SetKernelArg(kern, 16, sizeof(float), &ub);
        rt.SetKernelArg(kern, 17, sizeof(float), &maxx);
        rt.SetKernelArg(kern, 18, sizeof(float), &h_full);
        rt.SetKernelArg(kern, 19, sizeof(int), &has_reg);

        if (score) {
          size_t lsz = 128, gsz = ((size_t)n + 127) / 128 * 128;
          rt.EnqueueNDRangeKernel(rt.queue, kern, 1, nullptr, &gsz, &lsz, 0, nullptr, nullptr);
          rt.EnqueueReadBuffer(rt.queue, d_u, ocl::CL_TRUE, 0, (size_t)n * 4, uq, 0, nullptr, nullptr);
        } else {
          size_t lsz = 128, gsz = (size_t)p * 128;
          rt.EnqueueNDRangeKernel(rt.queue, kern, 1, nullptr, &gsz, &lsz, 0, nullptr, nullptr);
          rt.EnqueueReadBuffer(rt.queue, d_v, ocl::CL_TRUE, 0, (size_t)p * 4, vq, 0, nullptr, nullptr);
        }
      }
    }
  }

  rt.EnqueueReadBuffer(rt.queue, cache.d_eta, ocl::CL_TRUE, 0, N * 4, feta.data(), 0, nullptr, nullptr);
  rt.ReleaseMemObject(d_u); rt.ReleaseMemObject(d_v);
  rt.ReleaseMemObject(d_rg); rt.ReleaseMemObject(d_rh);

  NumericMatrix U_out(n, k), V_out(p, k), eta_out(n, p);
  for (size_t i = 0; i < fU.size(); ++i) U_out[i] = (double)fU[i];
  for (size_t i = 0; i < fV.size(); ++i) V_out[i] = (double)fV[i];
  double* pe_out = eta_out.begin();
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) if(N >= 65536)
#endif
  for (size_t i = 0; i < N; ++i) pe_out[i] = (double)feta[i];

  return List::create(Named("U") = U_out, Named("V") = V_out, Named("eta") = eta_out);
}

// Fast GPU top-1 Fisher score direction for .starts() (eliminates 100+ MB R allocs!)
// [[Rcpp::export]]
NumericVector gmf_gpu_top_u_cpp(NumericMatrix y, NumericMatrix w, NumericMatrix eta,
                                NumericVector cfg, int n_pow = 14) {
  auto& rt = ocl::Runtime::instance();
  auto& cache = GmfGpuCache::instance();
  if (!cache.ensure_kernels()) stop("OpenCL GPU unavailable: " + rt.last_error);
  int n = y.nrow(), p = y.ncol();
  int fam = (int)cfg[0], link = (int)cfg[1];
  float theta = (float)cfg[2];
  if (!(link == 0 || link == 1 || link == 4) || fam < 0 || fam > 6 || fam == 4)
    stop("Unsupported family/link on GPU top_u.");

  cache.ensure_yw(y.begin(), w.begin(), n, p);
  size_t N = (size_t)n * (size_t)p;
  ocl::cl_int err = 0;
  if (!cache.d_eta || cache.eta_cap < N) {
    if (cache.d_eta) rt.ReleaseMemObject(cache.d_eta);
    cache.d_eta = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_WRITE, N * 4, nullptr, &err);
    cache.eta_cap = N;
  }
  std::vector<float> feta(N);
  const double* pe = eta.begin();
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) if(N >= 65536)
#endif
  for (size_t i = 0; i < N; ++i) feta[i] = (float)pe[i];
  rt.EnqueueWriteBuffer(rt.queue, cache.d_eta, ocl::CL_FALSE, 0, N * 4, feta.data(), 0, nullptr, nullptr);

  ocl::cl_mem d_S = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_WRITE, N * 4, nullptr, &err);
  ocl::cl_mem d_rw = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_WRITE, (size_t)n * 4, nullptr, &err);
  ocl::cl_mem d_cw = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_WRITE, (size_t)p * 4, nullptr, &err);
  ocl::cl_mem d_u = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_WRITE, (size_t)n * 4, nullptr, &err);
  ocl::cl_mem d_v = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_WRITE, (size_t)p * 4, nullptr, &err);
  if (!d_S || !d_rw || !d_cw || !d_u || !d_v) {
    if (d_S) rt.ReleaseMemObject(d_S);
    if (d_rw) rt.ReleaseMemObject(d_rw);
    if (d_cw) rt.ReleaseMemObject(d_cw);
    if (d_u) rt.ReleaseMemObject(d_u);
    if (d_v) rt.ReleaseMemObject(d_v);
    stop("OpenCL top_u buffer allocation failed.");
  }

  // 1. Compute Fisher score S and row/col scale vectors on GPU
  size_t lsz = 128;
  size_t g_n = ((size_t)n + 127) / 128 * 128;
  size_t g_p = (size_t)p * 128;
  rt.SetKernelArg(cache.k_fsw, 0, sizeof(cache.d_y), &cache.d_y);
  rt.SetKernelArg(cache.k_fsw, 1, sizeof(cache.d_w), &cache.d_w);
  rt.SetKernelArg(cache.k_fsw, 2, sizeof(cache.d_eta), &cache.d_eta);
  rt.SetKernelArg(cache.k_fsw, 3, sizeof(d_S), &d_S);
  rt.SetKernelArg(cache.k_fsw, 4, sizeof(d_rw), &d_rw);
  rt.SetKernelArg(cache.k_fsw, 5, sizeof(d_cw), &d_cw);
  rt.SetKernelArg(cache.k_fsw, 6, sizeof(int), &n);
  rt.SetKernelArg(cache.k_fsw, 7, sizeof(int), &p);
  rt.SetKernelArg(cache.k_fsw, 8, sizeof(int), &fam);
  rt.SetKernelArg(cache.k_fsw, 9, sizeof(int), &link);
  rt.SetKernelArg(cache.k_fsw, 10, sizeof(float), &theta);
  rt.EnqueueNDRangeKernel(rt.queue, cache.k_fsw, 1, nullptr, &g_n, &lsz, 0, nullptr, nullptr);

  rt.SetKernelArg(cache.k_fcw, 0, sizeof(cache.d_w), &cache.d_w);
  rt.SetKernelArg(cache.k_fcw, 1, sizeof(cache.d_eta), &cache.d_eta);
  rt.SetKernelArg(cache.k_fcw, 2, sizeof(d_cw), &d_cw);
  rt.SetKernelArg(cache.k_fcw, 3, sizeof(int), &n);
  rt.SetKernelArg(cache.k_fcw, 4, sizeof(int), &p);
  rt.SetKernelArg(cache.k_fcw, 5, sizeof(int), &fam);
  rt.SetKernelArg(cache.k_fcw, 6, sizeof(int), &link);
  rt.SetKernelArg(cache.k_fcw, 7, sizeof(float), &theta);
  rt.EnqueueNDRangeKernel(rt.queue, cache.k_fcw, 1, nullptr, &g_p, &lsz, 0, nullptr, nullptr);

  rt.SetKernelArg(cache.k_scb, 0, sizeof(d_S), &d_S);
  rt.SetKernelArg(cache.k_scb, 1, sizeof(d_rw), &d_rw);
  rt.SetKernelArg(cache.k_scb, 2, sizeof(d_cw), &d_cw);
  rt.SetKernelArg(cache.k_scb, 3, sizeof(int), &n);
  rt.SetKernelArg(cache.k_scb, 4, sizeof(int), &p);
  rt.EnqueueNDRangeKernel(rt.queue, cache.k_scb, 1, nullptr, &g_n, &lsz, 0, nullptr, nullptr);

  // 2. Deterministic power iteration on GPU: v = B^T u, u = B v
  std::vector<float> hu(n), hv(p), hrw(n);
  for (int i = 0; i < n; ++i) hu[i] = std::sin(1.7f * (float)(i + 1)) + 0.5f * std::cos(0.37f * (float)(i + 1));
  double nrm = 0.0; for (float val : hu) nrm += (double)val * val;
  nrm = std::sqrt(std::max(nrm, 1e-20));
  for (float& val : hu) val = (float)(val / nrm);

  for (int it = 0; it < n_pow; ++it) {
    rt.EnqueueWriteBuffer(rt.queue, d_u, ocl::CL_FALSE, 0, (size_t)n * 4, hu.data(), 0, nullptr, nullptr);
    rt.SetKernelArg(cache.k_tmv, 0, sizeof(d_S), &d_S);
    rt.SetKernelArg(cache.k_tmv, 1, sizeof(d_u), &d_u);
    rt.SetKernelArg(cache.k_tmv, 2, sizeof(d_v), &d_v);
    rt.SetKernelArg(cache.k_tmv, 3, sizeof(int), &n);
    rt.SetKernelArg(cache.k_tmv, 4, sizeof(int), &p);
    rt.EnqueueNDRangeKernel(rt.queue, cache.k_tmv, 1, nullptr, &g_p, &lsz, 0, nullptr, nullptr);
    rt.EnqueueReadBuffer(rt.queue, d_v, ocl::CL_TRUE, 0, (size_t)p * 4, hv.data(), 0, nullptr, nullptr);
    nrm = 0.0; for (float val : hv) nrm += (double)val * val;
    if (nrm < 1e-20) { std::fill(hu.begin(), hu.end(), 0.0f); break; }
    nrm = std::sqrt(nrm); for (float& val : hv) val = (float)(val / nrm);

    rt.EnqueueWriteBuffer(rt.queue, d_v, ocl::CL_FALSE, 0, (size_t)p * 4, hv.data(), 0, nullptr, nullptr);
    rt.SetKernelArg(cache.k_mv, 0, sizeof(d_S), &d_S);
    rt.SetKernelArg(cache.k_mv, 1, sizeof(d_v), &d_v);
    rt.SetKernelArg(cache.k_mv, 2, sizeof(d_u), &d_u);
    rt.SetKernelArg(cache.k_mv, 3, sizeof(int), &n);
    rt.SetKernelArg(cache.k_mv, 4, sizeof(int), &p);
    rt.EnqueueNDRangeKernel(rt.queue, cache.k_mv, 1, nullptr, &g_n, &lsz, 0, nullptr, nullptr);
    rt.EnqueueReadBuffer(rt.queue, d_u, ocl::CL_TRUE, 0, (size_t)n * 4, hu.data(), 0, nullptr, nullptr);
    nrm = 0.0; for (float val : hu) nrm += (double)val * val;
    if (nrm < 1e-20) { std::fill(hu.begin(), hu.end(), 0.0f); break; }
    nrm = std::sqrt(nrm); for (float& val : hu) val = (float)(val / nrm);
  }
  rt.EnqueueReadBuffer(rt.queue, d_rw, ocl::CL_TRUE, 0, (size_t)n * 4, hrw.data(), 0, nullptr, nullptr);

  rt.ReleaseMemObject(d_S); rt.ReleaseMemObject(d_rw);
  rt.ReleaseMemObject(d_cw); rt.ReleaseMemObject(d_u); rt.ReleaseMemObject(d_v);

  NumericVector u_out(n);
  for (int i = 0; i < n; ++i) u_out[i] = (double)hu[i] / std::max(1e-12, (double)hrw[i]);
  return u_out;
}
