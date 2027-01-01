// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include "shape_project.h"
#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace {
struct Model {
  // 0 Gaussian, 1 Poisson, 2 binomial, 3 Gamma, 4 IG, 5 NB2, 6 Tweedie (theta = power p).
  int family,link; double theta,lo,hi,phi;
  explicit Model(Rcpp::NumericVector cfg):family(cfg[0]),link(cfg[1]),
    theta(cfg[2]),lo(cfg[3]),hi(cfg[4]),phi(cfg[5]){}
  inline double mean(double e,double& d)const {
    double a=0,m=0;
    switch(link) {
      case 0: d=1.;return e;
      case 1: d=std::exp(e);return d;
      case 2: d=-1./(e*e);return 1./e;
      case 3: d=2*e;return e*e;
      case 4: a=std::exp(-std::abs(e)); d=a/((1.+a)*(1.+a)); return e>=0?1./(1.+a):a/(1.+a);
      case 5: d=std::exp(-0.5*e*e)*0.39894228040143267794; return 0.5*std::erfc(-e*0.70710678118654752440);
      case 6: a=std::exp(e);d=a*std::exp(-a);return -std::expm1(-a);
      case 7: d=1./(M_PI*(1+e*e));return .5+std::atan(e)/M_PI;
      default: m=1./std::sqrt(e);d=-m/(2*e);return m;
    }
  }
  inline double var(double m)const{
    switch(family) {
      case 0:return 1.;
      case 1:return m;
      case 2:return m*(1-m);
      case 3:return m*m;
      case 4:return m*m*m;
      case 5:return m*(1.+m/theta);
      default:return std::pow(std::max(m, 1e-15), theta); // Tweedie V(mu) = mu^p
    }
  }
  inline double dev(double y,double m)const{
    double z=y-m;
    switch(family){
      case 0:return z*z;
      case 1:return 2*((y>0?y*std::log(y/m):0)-z);
      case 2:return -2*((y>0?y*std::log(m):0)+(y<1?(1-y)*std::log1p(-m):0));
      case 3:return 2*(z/m-std::log(y/m));
      case 4:return z*z/(y*m*m);
      case 5:return 2*((y>0?y*std::log(y/m):0)-(y+theta)*std::log1p(z/(m+theta)));
      default: {
        // Tweedie unit deviance for p != 1, 2
        const double p = theta;
        const double mp = std::max(m, 1e-15);
        const double t1 = (y > 0.) ? (std::pow(y, 2. - p) / ((1. - p) * (2. - p))) : 0.;
        const double t2 = (y > 0.) ? (y * std::pow(mp, 1. - p) / (1. - p)) : 0.;
        const double t3 = std::pow(mp, 2. - p) / (2. - p);
        return std::max(0., 2. * (t1 - t2 + t3));
      }
    }
  }
  inline bool valid(double e)const{return std::isfinite(e)&&e>=lo&&e<=hi&&!(link==2&&std::abs(e)<1.e-12);}
};
}
// One alternating Fisher/Newton scoring sweep. All other components stay in
// the offset. Residual changes are made only after exact deviance guarantees
// (closed-form Gaussian, self-bounded log-curvature for canonical/log links)
// or an explicit backtracking check. OpenMP parallelises independent rows or
// columns while keeping floating-point summation order identical to 1 thread.
// [[Rcpp::export]]
Rcpp::List coordinate_sweep(Rcpp::NumericMatrix y,Rcpp::NumericMatrix w,
    Rcpp::NumericMatrix eta0,Rcpp::NumericMatrix U0,Rcpp::NumericMatrix V0,
    Rcpp::NumericVector cfg,Rcpp::NumericVector prices,bool positive,int cycles,int side=0,
    int ncores=1,Rcpp::Nullable<Rcpp::IntegerVector> shape_in=R_NilValue,
    Rcpp::Nullable<Rcpp::LogicalVector> nn_mode_in=R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> ub_in=R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> ang_in=R_NilValue,
    Rcpp::Nullable<Rcpp::IntegerVector> lu_p_in=R_NilValue,
    Rcpp::Nullable<Rcpp::IntegerVector> lu_i_in=R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> lu_x_in=R_NilValue,
    Rcpp::Nullable<Rcpp::IntegerVector> lv_p_in=R_NilValue,
    Rcpp::Nullable<Rcpp::IntegerVector> lv_i_in=R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> lv_x_in=R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> graph_lam_in=R_NilValue) {
  Model M(cfg);
  int sh_u = 0, sh_v = 0;
  if (shape_in.isNotNull()) {
    Rcpp::IntegerVector sh(shape_in);
    if (sh.size() >= 1) sh_u = sh[0];
    if (sh.size() >= 2) sh_v = sh[1];
  }
  bool nn_u = positive, nn_v = positive;
  if (nn_mode_in.isNotNull()) {
    Rcpp::LogicalVector nnm(nn_mode_in);
    if (nnm.size() >= 1) nn_u = nnm[0];
    if (nnm.size() >= 2) nn_v = nnm[1];
  }
  double ub_u = INFINITY, ub_v = INFINITY;
  if (ub_in.isNotNull()) {
    Rcpp::NumericVector ubv(ub_in);
    if (ubv.size() >= 1) ub_u = ubv[0];
    if (ubv.size() >= 2) ub_v = ubv[1];
  }
  double ang_u = 0., ang_v = 0.;
  if (ang_in.isNotNull()) {
    Rcpp::NumericVector anv(ang_in);
    if (anv.size() >= 1) ang_u = std::max(0., (double)anv[0]);
    if (anv.size() >= 2) ang_v = std::max(0., (double)anv[1]);
  }
  double glam_u = 0., glam_v = 0.;
  if (graph_lam_in.isNotNull()) {
    Rcpp::NumericVector glv(graph_lam_in);
    if (glv.size() >= 1) glam_u = std::max(0., (double)glv[0]);
    if (glv.size() >= 2) glam_v = std::max(0., (double)glv[1]);
  }
  std::vector<int> lu_p, lu_i, lv_p, lv_i;
  std::vector<double> lu_x, lv_x;
  if (glam_u > 0. && lu_p_in.isNotNull() && lu_i_in.isNotNull() && lu_x_in.isNotNull()) {
    Rcpp::IntegerVector pp(lu_p_in), ii(lu_i_in); Rcpp::NumericVector xx(lu_x_in);
    lu_p.assign(pp.begin(), pp.end()); lu_i.assign(ii.begin(), ii.end()); lu_x.assign(xx.begin(), xx.end());
  }
  if (glam_v > 0. && lv_p_in.isNotNull() && lv_i_in.isNotNull() && lv_x_in.isNotNull()) {
    Rcpp::IntegerVector pp(lv_p_in), ii(lv_i_in); Rcpp::NumericVector xx(lv_x_in);
    lv_p.assign(pp.begin(), pp.end()); lv_i.assign(ii.begin(), ii.end()); lv_x.assign(xx.begin(), xx.end());
  }
  auto U=Rcpp::clone(U0),V=Rcpp::clone(V0),eta=Rcpp::clone(eta0);
  if(y.size()>2147483647)Rcpp::stop("Dense coordinate kernel requires fewer than 2^31 cells.");
  int n=y.nrow(),p=y.ncol(),k=U.ncol();
  if(ncores<1)ncores=1;
  const bool use_omp = (ncores > 1) && (static_cast<long long>(n) * p >= 4096LL);
  std::vector<int> rows;
  rows.reserve(std::max(n,p));
  std::vector<double> gvec, hvec, lowvec, highvec, stepv, reg_g, reg_h;
  std::vector<int> fb;
  const bool gauss_exact = (M.family==0 && M.link==0 && !std::isfinite(M.lo) && !std::isfinite(M.hi));
  const bool logcurv_family = (M.family==1 && M.link==1) ||
                              (M.family==2 && M.link==4) ||
                              (M.family==5 && M.link==1) ||
                              (M.family==3 && M.link==1);
  const double *py=y.begin(), *pw=w.begin();
  double *pe=eta.begin();

  auto build_side_reg = [&](bool score, int q, std::vector<double>& rg, std::vector<double>& rh) -> bool {
    const int m = score ? n : p;
    const double g_lam = M.phi * (score ? glam_u : glam_v);
    const double a_pen = M.phi * (score ? ang_u  : ang_v);
    const auto& lp = score ? lu_p : lv_p;
    const auto& li = score ? lu_i : lv_i;
    const auto& lx = score ? lu_x : lv_x;
    const bool has_g = (g_lam > 0. && (int)lp.size() == m + 1);
    const bool has_a = (a_pen > 0. && k > 1);
    if (!has_g && !has_a) return false;
    rg.assign(m, 0.);
    rh.assign(m, 0.);
    const double* b = score ? &U(0, q) : &V(0, q);
    if (has_g) {
      // Exact separable majoriser using L <= 2*diag(L) for symmetric graph Laplacian L = D - W:
      //   grad_j = g_lam * (L b)_j,  curv_j = 2 * g_lam * L_jj  -> provably monotone parallel step!
      for (int col = 0; col < m; ++col) {
        const double bc = b[col];
        for (int idx = lp[col]; idx < lp[col + 1]; ++idx) {
          const int row = li[idx];
          const double val = lx[idx];
          rg[row] += g_lam * val * bc;
          if (row == col && val > 0.) rh[row] += 2. * g_lam * val;
        }
      }
    }
    if (has_a) {
      for (int r = 0; r < k; ++r) {
        if (r == q) continue;
        const double* fr = score ? &U(0, r) : &V(0, r);
        double dot = 0.;
        for (int j = 0; j < m; ++j) dot += b[j] * fr[j];
        const double c = a_pen * dot;
        for (int j = 0; j < m; ++j) {
          rg[j] += c * fr[j];
          rh[j] += a_pen * fr[j] * fr[j];
        }
      }
    }
    return true;
  };

  auto fallback_update = [&](bool score, int j, const double* x, double* b, double price,
                             bool mode_nn, double mode_ub, bool has_reg, double rgj, double rhj) -> double {
    auto idx=[&](int i){return score?j+i*n:i+j*n;};
    double old=b[j],g=0,h=0,loss=0,zero=0;
    double lower=mode_nn?0.:(std::isfinite(mode_ub)?-mode_ub:-INFINITY), upper=mode_ub;
    for(int i:rows) {
      int a=idx(i);
      double e=pe[a];
      double base=e-old*x[i];
      double l=(M.lo-base)/x[i],u=(M.hi-base)/x[i];
      lower=std::max(lower,std::min(l,u));upper=std::min(upper,std::max(l,u));
      if(pw[a]<=0.)continue;
      double d,m=M.mean(e,d),t=pw[a]*d/M.var(m);
      g+=x[i]*t*(py[a]-m);
      h+=x[i]*x[i]*t*d;
      loss+=pw[a]*M.dev(py[a],m);
      if(price>0&&old!=0)zero+=M.valid(base)?pw[a]*M.dev(py[a],M.mean(base,d)):INFINITY;
    }
    if(has_reg){ g -= rgj; h += rhj; }
    if(!(h>0.)||!std::isfinite(g)||lower>upper)return 0.;
    if(old==0)zero=loss;
    double v=std::max(lower,std::min(upper,old+g/h)),value=loss;
    for(int bt=0;bt<=25;++bt){
      double dv = v - old;
      value = has_reg ? (rgj * dv + 0.5 * rhj * dv * dv) : 0.;
      for(int i:rows){
        int a=idx(i);
        double t=pe[a]+x[i]*dv,d;
        if(!M.valid(t)){value=INFINITY;break;}
        if(pw[a]>0.)value+=pw[a]*M.dev(py[a],M.mean(t,d));
      }
      if(std::isfinite(value)&&value<=loss + 1e-10*std::max(1., std::abs(loss)))break;
      if(bt==25){v=old;value=loss;break;}
      v=.5*(old+v);
    }
    if(price>0 && zero-value<=price)v=0.;
    if(v==old) return 0.;
    double chg=0.;
    for(int i:rows){
      pe[idx(i)]+=x[i]*(v-old);
      chg=std::max(chg,std::abs(x[i]*(v-old)));
    }
    b[j]=v;
    return chg;
  };

  auto shaped_update = [&](bool score, const double* x, double* b, int sh, double price) -> double {
    const int ncoef = score ? n : p;
    const int nrows = static_cast<int>(rows.size());
    auto idx = [&](int i, int j) { return score ? (j + i * n) : (i + j * n); };
    const bool mode_nonneg = positive || (sh == autoshape::SHAPE_LOGCONCAVE && M.link != 1);

    std::vector<double> b_old(b, b + ncoef);
    std::vector<double> b_cur = b_old;

    auto eval_dev = [&](const std::vector<double>& bc) -> double {
      double loss = 0.;
      for (int j = 0; j < ncoef; ++j) {
        const double dj = bc[j] - b_old[j];
        for (int ri = 0; ri < nrows; ++ri) {
          const int i = rows[ri];
          const int a = idx(i, j);
          const double e = pe[a] + x[i] * dj;
          if (!M.valid(e)) return INFINITY;
          if (pw[a] > 0.) {
            double d;
            loss += pw[a] * M.dev(py[a], M.mean(e, d));
          }
        }
      }
      return loss;
    };

    auto accum_gh = [&](const std::vector<double>& bc,
                        std::vector<double>& gv, std::vector<double>& hv,
                        std::vector<double>& lb, std::vector<double>& ub) {
      gv.assign(ncoef, 0.);
      hv.assign(ncoef, 0.);
      lb.assign(ncoef, mode_nonneg ? 0. : -INFINITY);
      ub.assign(ncoef, INFINITY);
      for (int j = 0; j < ncoef; ++j) {
        const double dj = bc[j] - b_old[j];
        double g = 0., h = 0., lo = lb[j], hi = ub[j];
        for (int ri = 0; ri < nrows; ++ri) {
          const int i = rows[ri];
          const int a = idx(i, j);
          const double e = pe[a] + x[i] * dj;
          const double base = pe[a] - b_old[j] * x[i];
          const double l = (M.lo - base) / x[i], u = (M.hi - base) / x[i];
          lo = std::max(lo, std::min(l, u));
          hi = std::min(hi, std::max(l, u));
          if (pw[a] <= 0.) continue;
          double d, m = M.mean(e, d), t = pw[a] * d / M.var(m);
          g += x[i] * t * (py[a] - m);
          h += x[i] * x[i] * t * d;
        }
        gv[j] = g; hv[j] = h; lb[j] = lo; ub[j] = hi;
      }
    };

    auto is_unimodal_vec = [&](const std::vector<double>& v) -> bool {
      int ap = 0;
      for (int j = 1; j < ncoef; ++j) if (v[j] > v[ap]) ap = j;
      for (int j = 0; j < ap; ++j) if (v[j] > v[j + 1] + 1e-8) return false;
      for (int j = ap; j + 1 < ncoef; ++j) if (v[j] < v[j + 1] - 1e-8) return false;
      if (mode_nonneg) for (int j = 0; j < ncoef; ++j) if (v[j] < -1e-10) return false;
      return true;
    };

    auto is_concave_vec = [&](const std::vector<double>& v) -> bool {
      for (int j = 0; j + 2 < ncoef; ++j)
        if (v[j + 2] - 2. * v[j + 1] + v[j] > 1e-7) return false;
      return true;
    };

    auto is_logconcave_vec = [&](const std::vector<double>& v) -> bool {
      int first = -1, last = -1;
      for (int j = 0; j < ncoef; ++j) {
        if (v[j] < -1e-10) return false;
        if (v[j] > 0.) { if (first < 0) first = j; last = j; }
      }
      if (first < 0) return true;
      for (int j = first; j <= last; ++j) if (v[j] <= 0.) return false;
      for (int j = first; j + 2 <= last; ++j) {
        double d2 = std::log(v[j + 2]) - 2. * std::log(v[j + 1]) + std::log(v[j]);
        if (d2 > 1e-6) return false;
      }
      return true;
    };

    std::vector<double> gv, hv, lb, ub, z(ncoef), b_prop(ncoef), b_try(ncoef);
    double dev_cur = eval_dev(b_cur);

    if (sh == autoshape::SHAPE_UNIMODAL) {
      bool feas = is_unimodal_vec(b_cur);
      const int n_inner = (M.family == 0 && M.link == 0) ? 1 : 2;
      for (int it = 0; it < n_inner; ++it) {
        accum_gh(b_cur, gv, hv, lb, ub);
        for (int j = 0; j < ncoef; ++j) {
          double v = (hv[j] > 0. && std::isfinite(gv[j])) ? (b_cur[j] + gv[j] / hv[j]) : b_cur[j];
          if (lb[j] <= ub[j]) v = std::max(lb[j], std::min(ub[j], v));
          z[j] = v;
        }
        autoshape::project_unimodal(z.data(), hv.data(), ncoef, mode_nonneg, b_prop.data());
        for (int j = 0; j < ncoef; ++j) {
          if (lb[j] <= ub[j]) b_prop[j] = std::max(lb[j], std::min(ub[j], b_prop[j]));
        }
        double dev_p = eval_dev(b_prop);
        if (std::isfinite(dev_p) && (!feas || dev_p <= dev_cur + 1e-9 * std::max(1., std::abs(dev_cur)))) {
          b_cur = b_prop; dev_cur = dev_p; feas = true;
        } else if (feas) {
          int ap = 0;
          for (int j = 1; j < ncoef; ++j) if (b_cur[j] > b_cur[ap]) ap = j;
          autoshape::project_unimodal_fixed_apex(z.data(), hv.data(), ncoef, ap, mode_nonneg, b_prop.data());
          double gam = 1.0;
          for (int bt = 0; bt < 20; ++bt) {
            for (int j = 0; j < ncoef; ++j) b_try[j] = (1. - gam) * b_cur[j] + gam * b_prop[j];
            double dp = eval_dev(b_try);
            if (std::isfinite(dp) && dp <= dev_cur + 1e-9 * std::max(1., std::abs(dev_cur))) {
              b_cur = b_try; dev_cur = dp; break;
            }
            gam *= 0.5;
          }
        }
      }
    } else if (sh == autoshape::SHAPE_LOGCONCAVE && M.link == 1 && !positive) {
      // Log-link signed mode: concave b yields log-concave exp(b) on the mean scale.
      bool feas = is_concave_vec(b_cur);
      for (int it = 0; it < 2; ++it) {
        accum_gh(b_cur, gv, hv, lb, ub);
        for (int j = 0; j < ncoef; ++j) {
          double v = (hv[j] > 0. && std::isfinite(gv[j])) ? (b_cur[j] + gv[j] / hv[j]) : b_cur[j];
          if (lb[j] <= ub[j]) v = std::max(lb[j], std::min(ub[j], v));
          z[j] = v;
        }
        autoshape::project_concave_1d(z.data(), hv.data(), ncoef, b_prop.data());
        for (int j = 0; j < ncoef; ++j) {
          if (lb[j] <= ub[j]) b_prop[j] = std::max(lb[j], std::min(ub[j], b_prop[j]));
        }
        double gam = 1.0;
        for (int bt = 0; bt < 20; ++bt) {
          for (int j = 0; j < ncoef; ++j) b_try[j] = feas ? ((1. - gam) * b_cur[j] + gam * b_prop[j]) : b_prop[j];
          double dp = eval_dev(b_try);
          if (std::isfinite(dp) && (!feas || dp <= dev_cur + 1e-9 * std::max(1., std::abs(dev_cur)))) {
            b_cur = b_try; dev_cur = dp; feas = true; break;
          }
          if (!feas) {
            for (int j = 0; j < ncoef; ++j) b_prop[j] *= 0.5;
          } else gam *= 0.5;
        }
      }
    } else if (sh == autoshape::SHAPE_LOGCONCAVE) {
      // Nonnegative discrete log-concave mode on a contiguous positive interval [i1, i2].
      double peak = 0.;
      for (int j = 0; j < ncoef; ++j) peak = std::max(peak, b_cur[j]);
      bool feas = (peak > 0.) && is_logconcave_vec(b_cur);
      if (peak <= 0.) {
        accum_gh(b_cur, gv, hv, lb, ub);
        for (int j = 0; j < ncoef; ++j) {
          double v = (hv[j] > 0. && std::isfinite(gv[j])) ? std::max(0., gv[j] / hv[j]) : 0.;
          if (lb[j] <= ub[j]) v = std::max(0., std::min(ub[j], v));
          z[j] = v;
        }
        autoshape::project_unimodal(z.data(), hv.data(), ncoef, true, b_prop.data());
        peak = 0.;
        for (int j = 0; j < ncoef; ++j) peak = std::max(peak, b_prop[j]);
        if (peak <= 0.) return 0.;
        b_cur = b_prop;
        feas = false;
      }
      int i1 = 0, i2 = ncoef - 1;
      autoshape::init_logconcave_support(b_cur.data(), 0, ncoef - 1, i1, i2);
      // Allow support expansion by 1 step at boundaries with positive Fisher score
      accum_gh(b_cur, gv, hv, lb, ub);
      if (i1 > 0 && gv[i1 - 1] > 0.) { --i1; b_cur[i1] = std::max(b_cur[i1], peak * 1e-4); feas = false; }
      if (i2 + 1 < ncoef && gv[i2 + 1] > 0.) { ++i2; b_cur[i2] = std::max(b_cur[i2], peak * 1e-4); feas = false; }

      const int qlen = i2 - i1 + 1;
      std::vector<double> eta_lc(qlen), g_eta(qlen), h_eta(qlen), z_eta(qlen), eta_prop(qlen);
      for (int k = 0; k < qlen; ++k) {
        eta_lc[k] = std::log(std::max(b_cur[i1 + k], peak * 1e-8));
      }
      if (!feas) {
        std::vector<double> w_init(qlen, 1.0);
        for (int k = 0; k < qlen; ++k) if (hv[i1 + k] > 0.) w_init[k] = b_cur[i1 + k] * b_cur[i1 + k] * hv[i1 + k] + 1e-12;
        autoshape::project_concave_1d(eta_lc.data(), w_init.data(), qlen, eta_prop.data());
        eta_lc = eta_prop;
        b_cur.assign(ncoef, 0.);
        for (int k = 0; k < qlen; ++k) {
          double v = std::exp(std::min(50., eta_lc[k]));
          if (lb[i1 + k] <= ub[i1 + k]) v = std::min(ub[i1 + k], v);
          b_cur[i1 + k] = v;
        }
        double d0 = eval_dev(b_cur);
        if (std::isfinite(d0)) { dev_cur = d0; feas = true; }
        else { b_cur = b_old; return 0.; }
      }

      for (int it = 0; it < 3; ++it) {
        accum_gh(b_cur, gv, hv, lb, ub);
        for (int k = 0; k < qlen; ++k) {
          const int j = i1 + k;
          const double bj = b_cur[j];
          g_eta[k] = bj * gv[j];
          h_eta[k] = bj * bj * hv[j];
          double step = (h_eta[k] > 1e-18 && std::isfinite(g_eta[k])) ? (g_eta[k] / h_eta[k]) : 0.;
          step = std::max(-4., std::min(4., step));
          z_eta[k] = eta_lc[k] + step;
        }
        autoshape::project_concave_1d(z_eta.data(), h_eta.data(), qlen, eta_prop.data());
        double gam = 1.0;
        bool improved = false;
        for (int bt = 0; bt < 18; ++bt) {
          b_try.assign(ncoef, 0.);
          bool ok = true;
          for (int k = 0; k < qlen; ++k) {
            double ek = (1. - gam) * eta_lc[k] + gam * eta_prop[k];
            if (ek > 50.) { ok = false; break; }
            double v = std::exp(ek);
            if (lb[i1 + k] <= ub[i1 + k] && v > ub[i1 + k]) { ok = false; break; }
            b_try[i1 + k] = v;
          }
          if (ok) {
            double dp = eval_dev(b_try);
            if (std::isfinite(dp) && dp <= dev_cur + 1e-9 * std::max(1., std::abs(dev_cur))) {
              for (int k = 0; k < qlen; ++k) eta_lc[k] = (1. - gam) * eta_lc[k] + gam * eta_prop[k];
              b_cur = b_try; dev_cur = dp; improved = true; break;
            }
          }
          gam *= 0.5;
        }
        if (!improved) break;
      }

      // Trim negligible boundary tail entries while preserving contiguous support
      peak = 0.;
      for (int j = i1; j <= i2; ++j) peak = std::max(peak, b_cur[j]);
      while (i1 < i2 && (b_cur[i1] < peak * 1e-7 || price > 0.)) {
        b_try = b_cur; b_try[i1] = 0.;
        double dp = eval_dev(b_try);
        double tol_trim = (price > 0.) ? price : (1e-9 * std::max(1., std::abs(dev_cur)));
        if (std::isfinite(dp) && dp <= dev_cur + tol_trim && b_cur[i1] < (price > 0. ? peak : peak * 1e-7)) {
          b_cur[i1] = 0.; dev_cur = dp; ++i1;
        } else break;
      }
      while (i2 > i1 && (b_cur[i2] < peak * 1e-7 || price > 0.)) {
        b_try = b_cur; b_try[i2] = 0.;
        double dp = eval_dev(b_try);
        double tol_trim = (price > 0.) ? price : (1e-9 * std::max(1., std::abs(dev_cur)));
        if (std::isfinite(dp) && dp <= dev_cur + tol_trim && b_cur[i2] < (price > 0. ? peak : peak * 1e-7)) {
          b_cur[i2] = 0.; dev_cur = dp; --i2;
        } else break;
      }
    }

    double chg = 0.;
    for (int j = 0; j < ncoef; ++j) {
      const double st = b_cur[j] - b_old[j];
      if (st != 0.) {
        for (int ri = 0; ri < nrows; ++ri) {
          const int i = rows[ri];
          pe[idx(i, j)] += x[i] * st;
          chg = std::max(chg, std::abs(x[i] * st));
        }
        b[j] = b_cur[j];
      }
    }
    return chg;
  };

  for(bool score:{false,true}) for(int pass=0;pass<cycles;++pass) {
    if((side==1 && score)||(side==2 && !score))continue;
    if(pass==0)Rcpp::checkUserInterrupt();
    double maxchange=0.;
    const double price=M.phi*prices[score?0:1];
    const int sh_side = score ? sh_u : sh_v;
    const bool mode_nn = score ? nn_u : nn_v;
    const double mode_ub = score ? ub_u : ub_v;
    const double mode_lb = mode_nn ? 0. : (std::isfinite(mode_ub) ? -mode_ub : -INFINITY);
    // Prefer zero at a floating-point tie with the Gaussian L0 penalty.
    const double threshold=price*(1.+8.*std::numeric_limits<double>::epsilon());
    const int ncoef = score ? n : p;
    const int nlen  = score ? p : n;
    for(int q=0;q<k;++q) {
      const double* x=score?&V(0,q):&U(0,q);
      double* b=score?&U(0,q):&V(0,q);
      rows.clear();
      for(int i=0;i<nlen;++i) if(x[i]!=0.)rows.push_back(i);
      if(rows.empty()){std::fill(b,b+ncoef,0.);continue;}
      const int nrows = static_cast<int>(rows.size());

      if (sh_side > 0) {
        maxchange = std::max(maxchange, shaped_update(score, x, b, sh_side, price));
        continue;
      }

      const bool has_reg = build_side_reg(score, q, reg_g, reg_h);

      // Fast path 1: Exact closed-form Gaussian identity (dense, nonnegative/semi-NMF, box, graph, angular, or L0-sparse).
      if(gauss_exact){
        double maxx=0., h_full=0.;
        for(int i:rows) { maxx=std::max(maxx,std::abs(x[i])); h_full+=x[i]*x[i]; }
        if(score){
          gvec.assign(n,0.); hvec.assign(n,0.);
#ifdef _OPENMP
          #pragma omp parallel num_threads(ncores) if(use_omp && n >= 64)
          {
            int tid = omp_get_thread_num();
            int nth = omp_get_num_threads();
            int j0 = (n * tid) / nth;
            int j1 = (n * (tid + 1)) / nth;
            for(int ri=0; ri<nrows; ++ri){
              int i = rows[ri];
              const double xi=x[i], xi2=xi*xi;
              const double *yi=py+i*n, *wi=pw+i*n, *ei=pe+i*n;
              for(int j=j0;j<j1;++j){
                double wj=wi[j];
                if(wj>0.){
                  gvec[j]+=wj*xi*(yi[j]-ei[j]);
                  hvec[j]+=wj*xi2;
                }
              }
            }
          }
#else
          for(int i:rows){
            const double xi=x[i], xi2=xi*xi;
            const double *yi=py+i*n, *wi=pw+i*n, *ei=pe+i*n;
            for(int j=0;j<n;++j){
              double wj=wi[j];
              if(wj>0.){
                gvec[j]+=wj*xi*(yi[j]-ei[j]);
                hvec[j]+=wj*xi2;
              }
            }
          }
#endif
          stepv.assign(n,0.);
          bool anychg=false;
          for(int j=0;j<n;++j){
            double h=hvec[j] + (has_reg ? reg_h[j] : 0.);
            double g=gvec[j] - (has_reg ? reg_g[j] : 0.);
            if(!(h>0.)||!std::isfinite(g))continue;
            double old=b[j];
            double v=(!has_reg && h_full>0. && h<0.005*h_full) ? (old*h+g)/(h+0.02*h_full) : (old+g/h);
            if(v<mode_lb)v=mode_lb;
            if(v>mode_ub)v=mode_ub;
            if(price>0. && h*v*v<=threshold)v=0.;
            double st=v-old;
            if(st!=0.){
              b[j]=v; stepv[j]=st; anychg=true;
              maxchange=std::max(maxchange,maxx*std::abs(st));
            }
          }
          if(anychg){
#ifdef _OPENMP
            #pragma omp parallel num_threads(ncores) if(use_omp && n >= 64)
            {
              int tid = omp_get_thread_num();
              int nth = omp_get_num_threads();
              int j0 = (n * tid) / nth;
              int j1 = (n * (tid + 1)) / nth;
              for(int ri=0; ri<nrows; ++ri){
                int i = rows[ri];
                const double xi=x[i];
                double *ei=pe+i*n;
                for(int j=j0;j<j1;++j) if(stepv[j]!=0.) ei[j]+=xi*stepv[j];
              }
            }
#else
            for(int i:rows){
              const double xi=x[i];
              double *ei=pe+i*n;
              for(int j=0;j<n;++j) if(stepv[j]!=0.) ei[j]+=xi*stepv[j];
            }
#endif
          }
        } else {
#ifdef _OPENMP
          #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchange) if(use_omp && p >= 32)
#endif
          for(int j=0;j<p;++j){
            const double *yj=py+j*n, *wj=pw+j*n;
            double *ej=pe+j*n;
            double g=0., h=0.;
            for(int ri=0;ri<nrows;++ri){
              int i=rows[ri];
              double wi=wj[i];
              if(wi>0.){
                double xi=x[i];
                g+=wi*xi*(yj[i]-ej[i]);
                h+=wi*xi*xi;
              }
            }
            if(has_reg){ g -= reg_g[j]; h += reg_h[j]; }
            if(!(h>0.)||!std::isfinite(g))continue;
            double old=b[j];
            double v=(!has_reg && h_full>0. && h<0.005*h_full) ? (old*h+g)/(h+0.02*h_full) : (old+g/h);
            if(v<mode_lb)v=mode_lb;
            if(v>mode_ub)v=mode_ub;
            if(price>0. && h*v*v<=threshold)v=0.;
            double st=v-old;
            if(st!=0.){
              for(int ri=0;ri<nrows;++ri){int i=rows[ri]; ej[i]+=x[i]*st;}
              b[j]=v;
              maxchange=std::max(maxchange,maxx*std::abs(st));
            }
          }
        }
        continue;
      }

      // Fast path 2: Self-bounded log-curvature 1-step monotone Newton descent.
      const bool certify = (price==0.) && logcurv_family && !has_reg;
      if(certify){
        double maxx=0.;
        for(int i:rows) maxx=std::max(maxx,std::abs(x[i]));
        if(score){
          gvec.assign(n,0.); hvec.assign(n,0.);
          lowvec.assign(n,INFINITY); highvec.assign(n,-INFINITY);
#ifdef _OPENMP
          #pragma omp parallel num_threads(ncores) if(use_omp && n >= 64)
          {
            int tid = omp_get_thread_num();
            int nth = omp_get_num_threads();
            int j0 = (n * tid) / nth;
            int j1 = (n * (tid + 1)) / nth;
            for(int ri=0; ri<nrows; ++ri){
              int i = rows[ri];
              const double xi=x[i];
              const double *yi=py+i*n, *wi=pw+i*n, *ei=pe+i*n;
              if(M.family==1){
                for(int j=j0;j<j1;++j){
                  double e=ei[j], mu=std::exp(e), wx=xi*wi[j];
                  gvec[j]+=wx*(yi[j]-mu);
                  hvec[j]+=wx*xi*mu;
                  if(e<lowvec[j])lowvec[j]=e;
                  if(e>highvec[j])highvec[j]=e;
                }
              } else if(M.family==2){
                for(int j=j0;j<j1;++j){
                  double e=ei[j], a=std::exp(-std::abs(e));
                  double mu=e>=0.?1./(1.+a):a/(1.+a), v=mu*(1.-mu), wx=xi*wi[j];
                  gvec[j]+=wx*(yi[j]-mu);
                  hvec[j]+=wx*xi*v;
                  if(e<lowvec[j])lowvec[j]=e;
                  if(e>highvec[j])highvec[j]=e;
                }
              } else if(M.family==5){
                const double th=M.theta;
                for(int j=j0;j<j1;++j){
                  double e=ei[j], mu=std::exp(e), inv=1./(th+mu);
                  double t=th*inv, pr=mu*inv, wx=xi*wi[j];
                  gvec[j]+=wx*t*(yi[j]-mu);
                  hvec[j]+=wx*xi*(yi[j]+th)*t*pr;
                  if(e<lowvec[j])lowvec[j]=e;
                  if(e>highvec[j])highvec[j]=e;
                }
              } else { // Gamma log
                for(int j=j0;j<j1;++j){
                  double e=ei[j], ye=yi[j]*std::exp(-e), wx=xi*wi[j];
                  gvec[j]+=wx*(ye-1.);
                  hvec[j]+=wx*xi*ye;
                  if(e<lowvec[j])lowvec[j]=e;
                  if(e>highvec[j])highvec[j]=e;
                }
              }
            }
          }
#else
          for(int i:rows){
            const double xi=x[i];
            const double *yi=py+i*n, *wi=pw+i*n, *ei=pe+i*n;
            if(M.family==1){
              for(int j=0;j<n;++j){
                double e=ei[j], mu=std::exp(e), wx=xi*wi[j];
                gvec[j]+=wx*(yi[j]-mu);
                hvec[j]+=wx*xi*mu;
                if(e<lowvec[j])lowvec[j]=e;
                if(e>highvec[j])highvec[j]=e;
              }
            } else if(M.family==2){
              for(int j=0;j<n;++j){
                double e=ei[j], a=std::exp(-std::abs(e));
                double mu=e>=0.?1./(1.+a):a/(1.+a), v=mu*(1.-mu), wx=xi*wi[j];
                gvec[j]+=wx*(yi[j]-mu);
                hvec[j]+=wx*xi*v;
                if(e<lowvec[j])lowvec[j]=e;
                if(e>highvec[j])highvec[j]=e;
              }
            } else if(M.family==5){
              const double th=M.theta;
              for(int j=0;j<n;++j){
                double e=ei[j], mu=std::exp(e), inv=1./(th+mu);
                double t=th*inv, pr=mu*inv, wx=xi*wi[j];
                gvec[j]+=wx*t*(yi[j]-mu);
                hvec[j]+=wx*xi*(yi[j]+th)*t*pr;
                if(e<lowvec[j])lowvec[j]=e;
                if(e>highvec[j])highvec[j]=e;
              }
            } else { // Gamma log
              for(int j=0;j<n;++j){
                double e=ei[j], ye=yi[j]*std::exp(-e), wx=xi*wi[j];
                gvec[j]+=wx*(ye-1.);
                hvec[j]+=wx*xi*ye;
                if(e<lowvec[j])lowvec[j]=e;
                if(e>highvec[j])highvec[j]=e;
              }
            }
          }
#endif
          stepv.assign(n,0.);
          fb.clear();
          bool anychg=false;
          for(int j=0;j<n;++j){
            double h=hvec[j], g=gvec[j];
            if(h>0. && std::isfinite(g)){
              double old=b[j], next=old+g/h;
              if(next<mode_lb)next=mode_lb;
              if(next>mode_ub)next=mode_ub;
              double st=next-old, r=maxx*std::abs(st);
              if(r<=1.75 && lowvec[j]-r>=M.lo && highvec[j]+r<=M.hi){
                if(st!=0.){
                  b[j]=next; stepv[j]=st; anychg=true;
                  maxchange=std::max(maxchange,r);
                }
                continue;
              }
            }
            fb.push_back(j);
          }
          if(anychg){
#ifdef _OPENMP
            #pragma omp parallel num_threads(ncores) if(use_omp && n >= 64)
            {
              int tid = omp_get_thread_num();
              int nth = omp_get_num_threads();
              int j0 = (n * tid) / nth;
              int j1 = (n * (tid + 1)) / nth;
              for(int ri=0; ri<nrows; ++ri){
                int i = rows[ri];
                const double xi=x[i];
                double *ei=pe+i*n;
                for(int j=j0;j<j1;++j) if(stepv[j]!=0.) ei[j]+=xi*stepv[j];
              }
            }
#else
            for(int i:rows){
              const double xi=x[i];
              double *ei=pe+i*n;
              for(int j=0;j<n;++j) if(stepv[j]!=0.) ei[j]+=xi*stepv[j];
            }
#endif
          }
          const int nfb = static_cast<int>(fb.size());
#ifdef _OPENMP
          #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchange) if(use_omp && nfb >= 32)
#endif
          for(int idx_fb=0; idx_fb<nfb; ++idx_fb){
            int jj = fb[idx_fb];
            maxchange=std::max(maxchange, fallback_update(true,jj,x,b,price,mode_nn,mode_ub,false,0.,0.));
          }
        } else {
#ifdef _OPENMP
          #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchange) if(use_omp && p >= 32)
#endif
          for(int j=0;j<p;++j){
            const double *yj=py+j*n, *wj=pw+j*n;
            double *ej=pe+j*n;
            double old=b[j], g=0., h=0., low=INFINITY, high=-INFINITY;
            if(M.family==1){
              for(int ri=0;ri<nrows;++ri){
                int i=rows[ri];
                double e=ej[i], mu=std::exp(e), xi=x[i], wx=xi*wj[i];
                g+=wx*(yj[i]-mu); h+=wx*xi*mu;
                if(e<low)low=e;
                if(e>high)high=e;
              }
            } else if(M.family==2){
              for(int ri=0;ri<nrows;++ri){
                int i=rows[ri];
                double e=ej[i], a=std::exp(-std::abs(e));
                double mu=e>=0.?1./(1.+a):a/(1.+a), v=mu*(1.-mu), xi=x[i], wx=xi*wj[i];
                g+=wx*(yj[i]-mu); h+=wx*xi*v;
                if(e<low)low=e;
                if(e>high)high=e;
              }
            } else if(M.family==5){
              const double th=M.theta;
              for(int ri=0;ri<nrows;++ri){
                int i=rows[ri];
                double e=ej[i], mu=std::exp(e), inv=1./(th+mu);
                double t=th*inv, pr=mu*inv, xi=x[i], wx=xi*wj[i];
                g+=wx*t*(yj[i]-mu); h+=wx*xi*(yj[i]+th)*t*pr;
                if(e<low)low=e;
                if(e>high)high=e;
              }
            } else { // Gamma log
              for(int ri=0;ri<nrows;++ri){
                int i=rows[ri];
                double e=ej[i], ye=yj[i]*std::exp(-e), xi=x[i], wx=xi*wj[i];
                g+=wx*(ye-1.); h+=wx*xi*ye;
                if(e<low)low=e;
                if(e>high)high=e;
              }
            }
            if(h>0. && std::isfinite(g)){
              double next=old+g/h;
              if(next<mode_lb)next=mode_lb;
              if(next>mode_ub)next=mode_ub;
              double st=next-old, r=maxx*std::abs(st);
              if(r<=1.75 && low-r>=M.lo && high+r<=M.hi){
                if(st!=0.){
                  for(int ri=0;ri<nrows;++ri){int i=rows[ri]; ej[i]+=x[i]*st;}
                  b[j]=next;
                  maxchange=std::max(maxchange,r);
                }
                continue;
              }
            }
            maxchange=std::max(maxchange, fallback_update(false,j,x,b,price,mode_nn,mode_ub,false,0.,0.));
          }
        }
        continue;
      }

      // General checked Fisher update (arbitrary links / Tweedie / graph / angular / L0-sparse non-Gaussian).
#ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchange) if(use_omp && ncoef >= 32)
#endif
      for(int j=0;j<ncoef;++j){
        maxchange=std::max(maxchange, fallback_update(score,j,x,b,price,mode_nn,mode_ub,
                                                      has_reg, has_reg?reg_g[j]:0., has_reg?reg_h[j]:0.));
      }
    }
    if(maxchange<1e-8)break;
  }
  return Rcpp::List::create(Rcpp::_["U"]=U,Rcpp::_["V"]=V,Rcpp::_["eta"]=eta);
}

// Fast OpenMP scaled deviance evaluation (avoids temporary n x p R allocations)
// [[Rcpp::export]]
double eval_loss_omp_cpp(Rcpp::NumericMatrix y, Rcpp::NumericMatrix w,
                         Rcpp::NumericMatrix eta, Rcpp::NumericVector cfg,
                         int ncores = 1) {
  Model M(cfg);
  const size_t N = static_cast<size_t>(y.nrow()) * static_cast<size_t>(y.ncol());
  const double *py = y.begin(), *pw = w.begin(), *pe = eta.begin();
  if (ncores < 1) ncores = 1;
  double acc = 0.0;
  int bad = 0;
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(ncores) reduction(+:acc) reduction(|:bad) if(ncores > 1 && N >= 16384)
#endif
  for (size_t i = 0; i < N; ++i) {
    double e = pe[i];
    if (!M.valid(e)) { bad = 1; continue; }
    double wi = pw[i];
    if (wi > 0.0) {
      double d;
      double m = M.mean(e, d);
      if (!std::isfinite(m)) { bad = 1; continue; }
      acc += wi * M.dev(py[i], m);
    }
  }
  if (bad || !std::isfinite(acc)) return R_PosInf;
  return acc / M.phi;
}
