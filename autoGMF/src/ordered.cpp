// Windowed nonnegative matrix factorisation with an additive mean.
// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include "penalty.h"
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;
namespace {
using Vec=std::vector<double>;
struct Part {
 int c,l,r;
 Vec u,v;
 Part(int center,int radius,int n,int p): c(center),l(std::max(0,c-radius)),r(std::min(n,c+radius+1)),u(r-l),v(p){}
};
inline int nnz(const Vec& a){return std::count_if(a.begin(),a.end(),[](double x){return x>0.;});}
double quant(Vec& x,double q) {
 int k=std::min(int(x.size())-1,int(q*x.size()));
 std::nth_element(x.begin(),x.begin()+k,x.end());
 return x[k];
}
// Estimate the quiet level from lower quantiles of pooled counts.
// This pilot is fixed before any comparison of component counts.
void floor_est(const NumericMatrix &Y, NumericMatrix &B, const NumericMatrix &trials, int ncores=1) {
 int n=Y.nrow(), p=Y.ncol(), blocks=std::max(1,n/600);
 const double* py = Y.begin();
 double* pb = B.begin();
 const bool has_mask = (trials.size() == Y.size());
 const double* pt = trials.begin();
#ifdef _OPENMP
 #pragma omp parallel for schedule(static) num_threads(ncores) if(ncores > 1 && p >= 32)
#endif
 for(int j=0;j<p;++j) {
   const double* yj = py + static_cast<size_t>(j)*n;
   const double* tj = has_mask ? (pt + static_cast<size_t>(j)*n) : nullptr;
   double* bj = pb + static_cast<size_t>(j)*n;
   Vec b(blocks);
   for(int h=0;h<blocks;++h) {
     int l=n*h/blocks,r=n*(h+1)/blocks;
     Vec x; int z=0, nobs=0;
     for(int i=l;i<r;i+=4) {
       double s=0; int cnt=0;
       for(int a=i;a<std::min(i+4,r);++a){
         if(has_mask && tj[a]<=0.) continue;
         s+=yj[a]; z+=(yj[a]==0); ++cnt; ++nobs;
       }
       if(cnt>0) x.push_back(s*4./cnt);
     }
     if(x.empty() || nobs==0){ b[h]=.02; continue; }
     double zero=double(z)/nobs;
     double b0=std::pow(std::sqrt(quant(x,.05))+.82,2)/4;
     if(zero>.20) b0=std::min(b0, -std::log(zero));
     b[h]=std::max(.02,b0);
   }
   for(int i=0;i<n;++i) {
     double s=(i+.5)*blocks/n-.5;
     int l=std::max(0,int(std::floor(s))), r=std::min(blocks-1,l+1);
     double frac=std::max(0.,s-l);
     bj[i]=(1-frac)*b[l]+frac*b[r];
   }
 }
}
inline double llgain(double y,double b,double h) {
 return 2*((y>0?y*std::log1p(h/b):0)-h);
}
// The Poisson engine uses count equivalents, all other families use
// observations in their original units. The deviance includes w / phi.
struct Noise {
 int id;
 double phi, theta, upper;
 NumericMatrix trials;
 Rcpp::List callbacks;
 Noise(int id_,double phi_,double theta_,double upper_,NumericMatrix trials_,
       Rcpp::List callbacks_):
   id(id_),phi(phi_),theta(theta_),upper(upper_),trials(trials_),callbacks(callbacks_){}
 double weight(int i,int j) const {
   return trials.size()==1 ? trials[0]/phi : trials(i,j)/phi;
 }
 double variance(double m) const {
   switch(id){
     case 0: return 1.;
     case 1: return m;
     case 2: return m*(1.-m);
     case 3: return m*m;
     case 4: return m*m*m;
     case 5: return m*(1.+m/theta);
     default: {
       Function v=callbacks["variance"];
       double ans=as<double>(v(m));
       if(!(ans>0. && std::isfinite(ans)))stop("Undefined variance at an ordered mean.");
       return ans;
     }
   }
 }
 double dev(double y,double m) const {
   double d=y-m;
   switch(id){
     case 0: return d*d;
     case 1: return 2*(m-y+(y>0?y*std::log(y/m):0.));
     case 2: return 2*((y>0?y*std::log(y/m):0.)+
                   (y<1?(1-y)*(std::log1p(-y)-std::log1p(-m)):0.));
     case 3: return 2*(d/m-std::log(y/m));
     case 4: return d*d/(y*m*m);
     case 5: return 2*((y>0?y*std::log(y/m):0.)-(y+theta)*std::log1p(d/(m+theta)));
     default: {
       Function fun=callbacks["dev.resids"];
       double ans=as<double>(fun(y,m,1.));
       if(!std::isfinite(ans))stop("Undefined ordered deviance. Check the family and bounds.");
       return ans;
     }
   }
 }
 double gain(double y,double b,double h,double w)const {
   if(id==1)return llgain(y,b,h);
   if(id==0)return w*h*(2*(y-b)-h);
   return w*(dev(y,b)-dev(y,b+h));
 }
};
struct Point {double x,b,y,w;};
struct Workspace {
 NumericMatrix Y,eta,base;
 const Noise& noise;
 int mode=0;bool local=true;double alpha=.05;
 int n,p,R,ncores=1;
 double tu,tv,charge;
 Workspace(NumericMatrix y,NumericMatrix b,int radius,double su,double sv,double tax,const Noise& law,int nc=1):
   Y(y),eta(clone(b)),base(b),noise(law),n(y.nrow()),p(y.ncol()),R(radius),ncores(std::max(1,nc)),tu(su),tv(sv),charge(tax) {}
 double pen(const Part& a,double* diag=nullptr) const {
   int s=nnz(a.u),t=nnz(a.v);
   if(!s||!t)return 0.;
   if(!mode)return charge+tu*s+tv*t;
   // Fisher information at the isolated component plus fixed background.
   // A term's penalty is independent of every other term, even in a merge.
   Vec q(a.u.size(),0.);
   double x=0,x2=0,y=0,y2=0,energy=0;
   for(int j=0;j<p;++j)if(a.v[j]>0){
     double r=0;
     for(int i=a.l;i<a.r;++i)if(a.u[i-a.l]>0){
       double wt=noise.weight(i,j);
       if(wt<=0.)continue;
       double u=a.u[i-a.l],v=a.v[j],w=wt/noise.variance(base(i,j)+u*v);
       q[i-a.l]+=w*v*v;
       r+=w*u*u;
     }
     y+=r;y2+=r*r;energy+=r*a.v[j]*a.v[j];
   }
   for(double z:q){x+=z;x2+=z*z;}
   double m=local?std::min(n,2*R+1):n;
   auto f=brgmf::charge(mode,m,p,brgmf::fraction(x,x2,s),brgmf::fraction(y,y2,t),
                         energy,local?std::log(n):0.,alpha);
   if(diag){diag[0]=energy;diag[1]=f.m;diag[2]=f.p;diag[3]=f.value;diag[4]=tu*s+tv*t;}
   return f.value+tu*s+tv*t;
 }
 void add(const Part& a,double sign) {
   for(int j=0;j<p;++j) if(a.v[j]>0)
     for(int i=a.l;i<a.r;++i) if(a.u[i-a.l]>0)
        eta(i,j)=std::max(noise.id==1?1e-12:base(i,j),eta(i,j)+sign*a.v[j]*a.u[i-a.l]);
 }
 // A noncanonical identity link need not give a concave likelihood.
 // Fisher scoring proposes a feasible coefficient. Keep only an actual
 // improvement, and finally compare to deleting this particular entry.
 double choose_other(const std::vector<Point>& buf,double old,double cost) const {
   if(buf.empty())return 0.;
   double upper=noise.upper;
   if(std::isfinite(upper)){
     upper=INFINITY;
     for(const auto& z:buf)
       upper=std::min(upper,std::max(0.,(noise.upper-z.b)/z.x));
   }
   auto gain=[&](double v){
     double a=0;
     for(const auto& z:buf) a+=noise.gain(z.y,z.b,z.x*v,z.w);
     return a;
   };
   double v=std::min(upper,old), value=v==0. ? 0. : gain(v);
   for(int it=0;it<8;++it){
     double g=0.,h=0.;
     for(const auto& z:buf){
       const double m=z.b+v*z.x;
       const double a=z.w*z.x/noise.variance(m);
       g+=a*(z.y-m);h+=a*z.x;
     }
     if(!(h>0.)||!std::isfinite(g)||!std::isfinite(h))break;
     double next=std::max(0.,std::min(upper,v+g/h));
     if(next==v)break;
     double alt=gain(next);
     for(int bt=0;bt<24 && (!std::isfinite(alt)||alt<value);++bt){
       next=.5*(next+v);
       alt=gain(next);
     }
     if(!std::isfinite(alt)||alt<value)break;
     const bool done=noise.id==0 || alt-value<=1e-9*(1.+std::abs(value));
     v=next;value=alt;
     if(done)break;
   }
   return value>cost?v:0.;
 }
 // For Poisson the score is decreasing and admits a finite upper bracket.
 double choose(const std::vector<Point>& buf,double old,double cost) const {
   if(noise.id!=1)return choose_other(buf,old,cost);
   double total=0,area=0,at0=0,extra=0;
   for(auto z:buf){
     total+=z.x;area+=z.y;at0+=z.x*z.y/z.b;extra+=z.y-z.b;
   }
   if(total<=0||at0<=total) return 0.;
   double lo=0.,hi=area/total;
   double v=old>0?std::min(hi,old):std::max(hi*.01,extra/total);
   for(int k=0;k<16;++k){
     double g=-total,h=0;
     for(auto z:buf) if(z.y>0) {
       double t=z.x/(z.b+v*z.x);
       g+=z.y*t;h+=z.y*t*t;
     }
     if(std::abs(g)<=1e-7*total||h==0)break;
     if(g>0)lo=v;else hi=v;
     double next=v+g/h;
     if(next<=lo || next>=hi) next=(lo+hi)*.5;
     v=next;
   }
   double gain=0,prev=0;
   for(auto z:buf){
     gain+=llgain(z.y,z.b,v*z.x);
     if(old>0)prev+=llgain(z.y,z.b,old*z.x);
   }
   if(old>0 && prev>=gain){gain=prev;v=old;}
   return gain>cost?v:0.;
 }
 void update(Part &a,bool pixel) {
   Vec& coef=pixel?a.v:a.u;
   const Vec& x=pixel?a.u:a.v;
   std::vector<int> active;
   for(int k=0;k<int(x.size());++k)if(x[k]>0)active.push_back(k);
   if(active.empty())return;
   const int ncoef = static_cast<int>(coef.size());
   const int nact  = static_cast<int>(active.size());
   const double cost = pixel ? tv : tu;
   const double *pY = Y.begin(), *pB = base.begin();
   double *pE = eta.begin();
   const bool par = (ncores > 1 && noise.id >= 0 && ncoef >= 32 && ncoef * nact >= 1024);
#ifdef _OPENMP
   #pragma omp parallel num_threads(ncores) if(par)
   {
     std::vector<Point> lbuf;
     lbuf.reserve(nact);
     #pragma omp for schedule(static)
     for(int j=0;j<ncoef;++j) {
       double old=coef[j];
       lbuf.clear();
       for(int idx_k=0;idx_k<nact;++idx_k){
         int k=active[idx_k];
         int row=a.l+(pixel?k:j), col=pixel?j:k;
         double wt=noise.weight(row,col);
         if(wt<=0.)continue;
         size_t off = static_cast<size_t>(col)*n + row;
         double b=std::max(noise.id==1?1e-12:pB[off], pE[off]-x[k]*old);
         lbuf.push_back({x[k],b,pY[off],wt});
       }
       double v=choose(lbuf,old,cost);
       if(v!=old) {
         for(int idx_k=0;idx_k<nact;++idx_k) {
           int k=active[idx_k];
           int row=a.l+(pixel?k:j), col=pixel?j:k;
           size_t off = static_cast<size_t>(col)*n + row;
           double b=std::max(noise.id==1?1e-12:pB[off], pE[off]-x[k]*old);
           pE[off]=b+x[k]*v;
         }
         coef[j]=v;
       }
     }
   }
#else
   std::vector<Point> lbuf;
   lbuf.reserve(nact);
   for(int j=0;j<ncoef;++j) {
     double old=coef[j];
     lbuf.clear();
     for(int idx_k=0;idx_k<nact;++idx_k){
       int k=active[idx_k];
       int row=a.l+(pixel?k:j), col=pixel?j:k;
       double wt=noise.weight(row,col);
       if(wt<=0.)continue;
       size_t off = static_cast<size_t>(col)*n + row;
       double b=std::max(noise.id==1?1e-12:pB[off], pE[off]-x[k]*old);
       lbuf.push_back({x[k],b,pY[off],wt});
     }
     double v=choose(lbuf,old,cost);
     if(v!=old) {
       for(int idx_k=0;idx_k<nact;++idx_k) {
         int k=active[idx_k];
         int row=a.l+(pixel?k:j), col=pixel?j:k;
         size_t off = static_cast<size_t>(col)*n + row;
         double b=std::max(noise.id==1?1e-12:pB[off], pE[off]-x[k]*old);
         pE[off]=b+x[k]*v;
       }
       coef[j]=v;
     }
   }
#endif
 }
 double worth(const Part& a) const {
   double val=-pen(a);
   for(int j=0;j<p;++j) if(a.v[j]>0)
     for(int i=a.l;i<a.r;++i)if(a.u[i-a.l]>0) {
       double wt=noise.weight(i,j);
       if(wt<=0.)continue;
       double x=a.v[j]*a.u[i-a.l];
       val+=noise.gain(Y(i,j),std::max(noise.id==1?1e-12:base(i,j),eta(i,j)-x),
                       x,wt);
     }
   return val;
 }
 double objective(const std::vector<Part>& parts) const {
   double v=0;
   const R_xlen_t N = Y.size();
   const double *pY = Y.begin(), *pE = eta.begin();
#ifdef _OPENMP
   #pragma omp parallel for schedule(static) num_threads(ncores) reduction(+:v) if(ncores > 1 && noise.id >= 0 && N >= 16384)
#endif
   for(R_xlen_t i=0;i<N;++i) {
     double wt=noise.weight(static_cast<int>(i%n),static_cast<int>(i/n));
     if(wt<=0.)continue;
     double y=pY[i],m=pE[i];
     v+=noise.dev(y,m)*wt;
   }
   for(auto &a:parts)v+=pen(a);
   return v;
 }
 // Only the starting dictionary uses smoothed traces. No smoothness,
 // unimodality or log-concavity restriction is used by the optimiser.
 std::vector<Part> seed(int maxk,double cutoff) {
   Vec votes(n),pulse(n);
   std::vector<std::vector<int>> ions(n);
   for(int j=0;j<p;++j){
     for(int i=0;i<n;++i){
       double v=0, wsum=0;
       for(int d=-2;d<=2;d++){
         int l=std::min(n-1,std::max(0,i+d));
         if(noise.weight(l,j)<=0.)continue;
         double kw=3-std::abs(d);
         v+=kw*(Y(l,j)-eta(l,j));
         wsum+=kw;
       }
       pulse[i]=wsum>0.?v/wsum:0.;
     }
     for(int i=0;i<n;++i)if((i==0||pulse[i]>pulse[i-1])&&(i==n-1||pulse[i]>=pulse[i+1])){
       double wt=noise.weight(i,j);
       if(wt<=0.)continue;
       double sd=noise.id==1 ? std::sqrt(eta(i,j)+1) :
                       std::sqrt(noise.variance(eta(i,j))/wt);
       double z=pulse[i]/sd;
       if(z<cutoff)continue;
       double w=std::log1p(z);
       votes[i]+=w;
       ions[i].push_back(j);
     }
   }
   Vec strength(n);
   for(int i=0;i<n;++i)strength[i]=votes[i]+.65*((i?votes[i-1]:0)+(i<n-1?votes[i+1]:0));
   std::vector<int> centers;
   for(int i=0;i<n;++i)
     if((i==0||strength[i]>strength[i-1])&&(i==n-1||strength[i]>=strength[i+1])&&strength[i]>0)centers.push_back(i);
   std::sort(centers.begin(),centers.end(),[&](int a,int b){return strength[a]>strength[b];});
   std::vector<Part> out;
   Vec occupied(n);
   for(int c:centers){
     if(int(out.size())>=maxk)break;
     if(occupied[c])continue;
     std::vector<int> support;
     for(int l=std::max(0,c-1);l<=std::min(n-1,c+1);++l)
        for(int j:ions[l])support.push_back(j);
     if(support.size()<2)continue;
     Part a(c,R,n,p);
     Vec x;
     for(int i=std::max(a.l,c-std::min(R,20));i<std::min(a.r,c+std::min(R,20)+1);i++){
       x.clear();
       for(int j:support){
         double wt=noise.weight(c,j);
         if(wt<=0.)continue;
         double floor=noise.id==1?1.:std::sqrt(noise.variance(eta(c,j))/wt);
         double v=std::max(floor,Y(c,j)-eta(c,j));
         double s=0, wsum=0;
         for(int d=-1;d<=1;d++) {
           int l=std::min(n-1,std::max(0,i+d));
           if(noise.weight(l,j)<=0.)continue;
           double kw=2-std::abs(d);
           s+=kw*(Y(l,j)-eta(l,j));
           wsum+=kw;
         }
         if(wsum>0.)x.push_back(s/(wsum*v));
       }
       if(x.empty())continue;
       double h=quant(x,.45);
       a.u[i-a.l]=h>.015?std::min(h,1.1):0.;
     }
     if(nnz(a.u)<2)continue;
     out.push_back(a);
     for(int i=std::max(0,c-2);i<=std::min(n-1,c+2);i++)occupied[i]=1;
   }
   return out;
 }
 // Test a two-to-one refit in overlapping windows. Compare with
 // exactly the same background and all remaining components in place.
 int merge(std::vector<Part>& parts) {
   int removed=0;
   std::sort(parts.begin(),parts.end(),[](const Part&a,const Part&b){return a.c<b.c;});
   for(int i=0;i<int(parts.size());++i){
     auto& a=parts[i];if(nnz(a.v)==0)continue;
     for(int j=i+1;j<int(parts.size()) && parts[j].c<=a.c+R/2;++j) {
       auto& b=parts[j]; if(nnz(b.v)==0)continue;
       auto mass=[](const Vec& x){return std::accumulate(x.begin(),x.end(),0.);};
       double va=mass(a.v),vb=mass(b.v),ua=mass(a.u),ub=mass(b.u);
       Part z(va*ua>vb*ub?a.c:b.c,R,n,p);
       for(int t=z.l;t<z.r;t++)
         z.u[t-z.l]=(t>=a.l&&t<a.r?a.u[t-a.l]*va:0.)+(t>=b.l&&t<b.r?b.u[t-b.l]*vb:0.);
       double original=worth(a);
       add(a,-1.);
       original+=worth(b);
       add(b,-1.);
       update(z,true);update(z,false);
       update(z,true);update(z,false);
       if(nnz(z.u)&&nnz(z.v)&&worth(z)>original+1e-6) {
          a=std::move(z);std::fill(b.v.begin(),b.v.end(),0.);removed++;
       } else {add(z,-1.);add(a,1.);add(b,1.);}
     }
   }
   parts.erase(std::remove_if(parts.begin(),parts.end(),[](const Part&a){return nnz(a.v)==0;}),parts.end());
   return removed;
 }
 // Joint nonnegative least-squares initialisation, keeping the seed
 // profiles fixed. Bound the mean even during this initialisation.
 void init(std::vector<Part>& v) {
   const double *pY = Y.begin();
   double *pE = eta.begin();
   for(int it=0;it<5;++it)for(auto &a:v){
     double den=std::inner_product(a.u.begin(),a.u.end(),a.u.begin(),0.);
     if(!(den>0.))continue;
#ifdef _OPENMP
     #pragma omp parallel for schedule(static) num_threads(ncores) if(ncores > 1 && p >= 32)
#endif
     for(int j=0;j<p;++j){
       const double *yj = pY + static_cast<size_t>(j)*n;
       double *ej = pE + static_cast<size_t>(j)*n;
       double g=0., den_j=0.;
       for(int i=a.l;i<a.r;++i) if(noise.weight(i,j)>0.) {
         double ui=a.u[i-a.l];
         g+=ui*(yj[i]-ej[i]);
         den_j+=ui*ui;
       }
       if(!(den_j>0.))continue;
       double t=std::max(0.,a.v[j]+g/den_j);
       if(std::isfinite(noise.upper))
         for(int i=a.l;i<a.r;++i)if(a.u[i-a.l]>0.)
             t=std::min(t,std::max(0.,a.v[j]+(noise.upper-ej[i])/a.u[i-a.l]));
       double diff = t - a.v[j];
       if(diff!=0.){
         for(int i=a.l;i<a.r;++i) ej[i]+=diff*a.u[i-a.l];
         a.v[j]=t;
       }
     }
   }
 }
};
}
// [[Rcpp::export]]
List ordered_fit(NumericMatrix y,NumericMatrix background,bool automatic,int radius,int cap,
                 double priceU,double priceV,double charge,int sweeps,int rounds,double cutoff,bool merge,int mode,bool local,double alpha,
                 int family,double phi,double theta,double upper,NumericMatrix trials,List callbacks,
                 int ncores=1) {
 if(ncores<1)ncores=1;
 Noise law(family,phi,theta,upper,trials,callbacks);
 if(automatic)floor_est(y,background,trials,ncores);
 Workspace w(y,background,radius,priceU,priceV,charge,law,ncores);
 w.mode=mode;w.local=local;w.alpha=alpha;
 std::vector<Part> parts;
 Vec obj,ranks,stage,born;
 auto record=[&](int what,int num) {
   obj.push_back(w.objective(parts));ranks.push_back(parts.size());stage.push_back(what);born.push_back(num);
   Rcpp::checkUserInterrupt();
 };
 record(0,0);
 parts=w.seed(cap,cutoff);
 w.init(parts);
 record(1,parts.size());
 for(int pass=0;pass<=rounds;pass++) {
   if(pass>0) {
     auto pool=w.seed(cap,cutoff);
     int nnew=0;
     for(auto &a:pool){
       if(int(parts.size())>=cap)break;
       for(int l=0;l<2;l++){w.update(a,true);w.update(a,false);}
       if(nnz(a.v)>0 && nnz(a.u)>0 && w.worth(a)>1e-6){
         parts.push_back(a);nnew++;
       } else w.add(a,-1.);
     }
     record(3,nnew);
     if(!nnew)break;
   }
   for(int it=0;it<sweeps;it++){
     if(it%2)std::reverse(parts.begin(),parts.end());
     for(auto &a:parts) {
       Part prev=a;
       double old=mode?w.worth(a):0.;
       w.update(a,true);w.update(a,false);
       if(mode && old>0. && w.worth(a)<old){
         w.add(a,-1.);a=std::move(prev);w.add(a,1.);
       }
       if(nnz(a.u)==0||nnz(a.v)==0||w.worth(a)<=0){
         w.add(a,-1.);
         std::fill(a.u.begin(),a.u.end(),0.);
       }
     }
     parts.erase(std::remove_if(parts.begin(),parts.end(),[](const Part&a){return nnz(a.u)==0;}),parts.end());
     if(it%2)std::reverse(parts.begin(),parts.end());
     record(2,0);
     if(obj[obj.size()-2]-obj.back()<1.e-6*(1.+obj.back()))break;
   }
   if(merge){int removed=w.merge(parts);record(5,-removed);}
 }
 if(obj.back()>obj[0]){parts.clear();record(4,0);obj.back()=obj[0];}
 std::sort(parts.begin(),parts.end(),[](const Part&a,const Part&b){return a.c<b.c;});
 NumericMatrix U(2*radius+1,parts.size()),V(y.ncol(),parts.size());
 IntegerVector centers(parts.size());
 NumericMatrix diagnostics(5,parts.size());
 double penalty=0.;
 for(int h=0;h<int(parts.size());h++) {
   const Part& a=parts[h];
   penalty+=w.pen(a,&diagnostics(0,h));
   double s=std::accumulate(a.v.begin(),a.v.end(),0.);
   centers[h]=a.c+1;
   for(int i=a.l;i<a.r;++i)U(i-a.c+radius,h)=s*a.u[i-a.l];
   for(int j=0;j<y.ncol();j++)V(j,h)=a.v[j]/s;
 }
 return List::create(_["penalty"]=penalty,_["diagnostics"]=diagnostics,_["centers"]=centers,_["local"]=U,_["V"]=V,
    _["trace"]=DataFrame::create(_["stage"]=stage,_["k"]=ranks,_["born"]=born,_["Q"]=obj));
}
