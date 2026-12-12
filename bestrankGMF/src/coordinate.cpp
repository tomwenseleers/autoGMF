// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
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
      case 5: d=R::dnorm(e,0.,1.,0);return R::pnorm(e,0.,1.,1,0);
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
// One alternating Fisher scoring sweep. All other components stay in
// the offset. Residual changes are made only after an exact loss check.
// [[Rcpp::export]]
Rcpp::List coordinate_sweep(Rcpp::NumericMatrix y,Rcpp::NumericMatrix w,
    Rcpp::NumericMatrix eta0,Rcpp::NumericMatrix U0,Rcpp::NumericMatrix V0,
    Rcpp::NumericVector cfg,Rcpp::NumericVector prices,bool positive,int cycles,int side=0) {
  Model M(cfg);
  auto U=Rcpp::clone(U0),V=Rcpp::clone(V0),eta=Rcpp::clone(eta0);
  if(y.size()>2147483647)Rcpp::stop("Dense coordinate kernel requires fewer than 2^31 cells.");
  int n=y.nrow(),p=y.ncol(),k=U.ncol();
  std::vector<int> rows;
  rows.reserve(std::max(n,p));
  for(bool score:{false,true}) for(int pass=0;pass<cycles;++pass) {
    if((side==1 && score)||(side==2 && !score))continue;
    if(pass==0)Rcpp::checkUserInterrupt();
    double maxchange=0.;
    const double price=M.phi*prices[score?0:1];
    for(int q=0;q<k;++q) {
      const double* x=score?&V(0,q):&U(0,q);
      double* b=score?&U(0,q):&V(0,q);
      rows.clear();
      for(int i=0;i<(score?p:n);++i) if(x[i]!=0)rows.push_back(i);
      if(rows.empty()){std::fill(b,b+(score?n:p),0.);continue;}
      // Canonical log-Poisson and logit-binomial. At distance r on
      // the predictor scale their Hessians grow by at most exp(r).
      // If r <= 1.75, exp(r)-1-r <= r^2. The projected Fisher step
      // therefore decreases deviance, without a second likelihood pass.
      // Use the ordinary checked update for larger or L0-priced steps.
      bool certify=price==0 && ((M.family==1 && M.link==1) || (M.family==2 && M.link==4));
      double maxx=0.;
      if(certify)for(int i:rows) maxx=std::max(maxx,std::abs(x[i]));
      const double *py=y.begin(), *pw=w.begin();
      double *pe=eta.begin();
      for(int j=0;j<(score?n:p);++j) {
        auto idx=[&](int i){return score?j+i*n:i+j*n;};
        double old=b[j],g=0,h=0,loss=0,zero=0;
        if(certify){
          double low=INFINITY,high=-INFINITY;
          for(int i:rows){
            int a=idx(i);
            double e=pe[a],mu=std::exp(e),v=mu;
            if(M.family==2){mu=mu/(1.+mu);v=mu*(1.-mu);}
            double xi=x[i],wx=xi*pw[a];
            g+=wx*(py[a]-mu);
            h+=wx*xi*v;
            low=std::min(low,e);high=std::max(high,e);
          }
          if(h>0 && std::isfinite(g)) {
            double next=old+g/h;
            if(positive)next=std::max(0.,next);
            double step=next-old,r=maxx*std::abs(step);
            if(r<=1.75 && low-r>=M.lo && high+r<=M.hi){
              if(step!=0.)for(int i:rows)pe[idx(i)]+=x[i]*step;
              maxchange=std::max(maxchange,r);
              b[j]=next;
              continue;
            }
          }
          g=h=0.;
        }
        double lower=positive?0.:-INFINITY, upper=INFINITY;
        for(int i:rows) {
          int a=idx(i);
          double e=eta[a],d,m=M.mean(e,d),t=w[a]*d/M.var(m);
          g+=x[i]*t*(y[a]-m);
          h+=x[i]*x[i]*t*d;
          loss+=w[a]*M.dev(y[a],m);
          double base=e-old*x[i];
          if(price>0&&old!=0)zero+=M.valid(base)?w[a]*M.dev(y[a],M.mean(base,d)):INFINITY;
          double l=(M.lo-base)/x[i],u=(M.hi-base)/x[i];
          lower=std::max(lower,std::min(l,u));upper=std::min(upper,std::max(l,u));
        }
        if(!(h>0.)||!std::isfinite(g)||lower>upper)continue;
        if(old==0)zero=loss;
        double v=std::max(lower,std::min(upper,old+g/h)),value=loss;
        for(int bt=0;bt<=25;++bt){
          value=0;
          for(int i:rows){
            int a=idx(i);
            double t=eta[a]+x[i]*(v-old),d;
            if(!M.valid(t)){value=INFINITY;break;}
            value+=w[a]*M.dev(y[a],M.mean(t,d));
          }
          if(std::isfinite(value)&&value<=loss)break;
          if(bt==25){v=old;value=loss;break;}
          v=.5*(old+v);
        }
        if(price>0 && zero-value<=price)v=0.;
        if(v==old) continue;
        for(int i:rows){
          eta[idx(i)]+=x[i]*(v-old);
          maxchange=std::max(maxchange,std::abs(x[i]*(v-old)));
        }
        b[j]=v;
      }
    }
    if(maxchange<1e-8)break;
  }
  return Rcpp::List::create(Rcpp::_["U"]=U,Rcpp::_["V"]=V,Rcpp::_["eta"]=eta);
}
