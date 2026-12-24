// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace {
struct Model {
  // 0 Gaussian, 1 Poisson, 2 binomial, 3 Gamma, 4 IG, 5 NB2.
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
      default:return m*(1.+m/theta);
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
      default:return 2*((y>0?y*std::log(y/m):0)-(y+theta)*std::log1p(z/(m+theta)));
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
    int ncores=1) {
  Model M(cfg);
  auto U=Rcpp::clone(U0),V=Rcpp::clone(V0),eta=Rcpp::clone(eta0);
  if(y.size()>2147483647)Rcpp::stop("Dense coordinate kernel requires fewer than 2^31 cells.");
  int n=y.nrow(),p=y.ncol(),k=U.ncol();
  if(ncores<1)ncores=1;
  const bool use_omp = (ncores > 1) && (static_cast<long long>(n) * p >= 4096LL);
  std::vector<int> rows;
  rows.reserve(std::max(n,p));
  std::vector<double> gvec, hvec, lowvec, highvec, stepv;
  std::vector<int> fb;
  const bool gauss_exact = (M.family==0 && M.link==0 && !std::isfinite(M.lo) && !std::isfinite(M.hi));
  const bool logcurv_family = (M.family==1 && M.link==1) ||
                              (M.family==2 && M.link==4) ||
                              (M.family==5 && M.link==1) ||
                              (M.family==3 && M.link==1);
  const double *py=y.begin(), *pw=w.begin();
  double *pe=eta.begin();

  auto fallback_update = [&](bool score, int j, const double* x, double* b, double price) -> double {
    auto idx=[&](int i){return score?j+i*n:i+j*n;};
    double old=b[j],g=0,h=0,loss=0,zero=0;
    double lower=positive?0.:-INFINITY, upper=INFINITY;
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
    if(!(h>0.)||!std::isfinite(g)||lower>upper)return 0.;
    if(old==0)zero=loss;
    double v=std::max(lower,std::min(upper,old+g/h)),value=loss;
    for(int bt=0;bt<=25;++bt){
      value=0;
      for(int i:rows){
        int a=idx(i);
        double t=pe[a]+x[i]*(v-old),d;
        if(!M.valid(t)){value=INFINITY;break;}
        if(pw[a]>0.)value+=pw[a]*M.dev(py[a],M.mean(t,d));
      }
      if(std::isfinite(value)&&value<=loss)break;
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

  for(bool score:{false,true}) for(int pass=0;pass<cycles;++pass) {
    if((side==1 && score)||(side==2 && !score))continue;
    if(pass==0)Rcpp::checkUserInterrupt();
    double maxchange=0.;
    const double price=M.phi*prices[score?0:1];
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

      // Fast path 1: Exact closed-form Gaussian identity (dense, nonnegative, or L0-sparse).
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
            double h=hvec[j];
            if(!(h>0.)||!std::isfinite(gvec[j]))continue;
            double old=b[j];
            double v=(h_full>0. && h<0.005*h_full) ? (old*h+gvec[j])/(h+0.02*h_full) : (old+gvec[j]/h);
            if(positive && v<0.)v=0.;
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
            if(!(h>0.)||!std::isfinite(g))continue;
            double old=b[j];
            double v=(h_full>0. && h<0.005*h_full) ? (old*h+g)/(h+0.02*h_full) : (old+g/h);
            if(positive && v<0.)v=0.;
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
      const bool certify = (price==0.) && logcurv_family;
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
              if(positive && next<0.)next=0.;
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
            maxchange=std::max(maxchange, fallback_update(true,fb[idx_fb],x,b,price));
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
              if(positive && next<0.)next=0.;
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
            maxchange=std::max(maxchange, fallback_update(false,j,x,b,price));
          }
        }
        continue;
      }

      // General checked Fisher update (arbitrary links / L0-sparse non-Gaussian).
#ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchange) if(use_omp && ncoef >= 32)
#endif
      for(int j=0;j<ncoef;++j){
        maxchange=std::max(maxchange, fallback_update(score,j,x,b,price));
      }
    }
    if(maxchange<1e-8)break;
  }
  return Rcpp::List::create(Rcpp::_["U"]=U,Rcpp::_["V"]=V,Rcpp::_["eta"]=eta);
}
