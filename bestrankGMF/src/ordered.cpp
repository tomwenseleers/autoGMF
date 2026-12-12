// Windowed nonnegative identity-Poisson rank search.
// The data and the background are in unit-dispersion count equivalents.
// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include "penalty.h"
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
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
void floor_est(const NumericMatrix &Y, NumericMatrix &B) {
 int n=Y.nrow(), p=Y.ncol(), blocks=std::max(1,n/600);
 for(int j=0;j<p;++j) {
   Vec b(blocks);
   for(int h=0;h<blocks;++h) {
     int l=n*h/blocks,r=n*(h+1)/blocks;
     Vec x; int z=0;
     for(int i=l;i<r;i+=4) {
       double s=0;
       for(int a=i;a<std::min(i+4,r);++a){s+=Y(a,j);z+=(Y(a,j)==0);}
       x.push_back(s*4/std::min(4,r-i));
     }
     double zero=double(z)/(r-l);
     double b0=std::pow(std::sqrt(quant(x,.05))+.82,2)/4;
     if(zero>.20) b0=std::min(b0, -std::log(zero));
     b[h]=std::max(.02,b0);
   }
   for(int i=0;i<n;++i) {
     double s=(i+.5)*blocks/n-.5;
     int l=std::max(0,int(std::floor(s))), r=std::min(blocks-1,l+1);
     double frac=std::max(0.,s-l);
     B(i,j)=(1-frac)*b[l]+frac*b[r];
   }
 }
}
inline double llgain(double y,double b,double h) {
 return 2*((y>0?y*std::log1p(h/b):0)-h);
}
struct Point {double x,b,y;};
struct Workspace {
 NumericMatrix Y,eta,base;
 int mode=0;bool local=true;double alpha=.05;
 int n,p,R;
 double tu,tv,charge;
 std::vector<Point> buf;
 Workspace(NumericMatrix y,NumericMatrix b,int radius,double su,double sv,double tax):
   Y(y),eta(clone(b)),base(b),n(y.nrow()),p(y.ncol()),R(radius),tu(su),tv(sv),charge(tax) {buf.reserve(std::max(2*R+1,p));}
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
       double u=a.u[i-a.l],v=a.v[j],w=1./(base(i,j)+u*v);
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
        eta(i,j)=std::max(1e-12,eta(i,j)+sign*a.v[j]*a.u[i-a.l]);
 }
 // The exact one-dimensional concave log likelihood decides zero versus
 // positive. Solve its decreasing score by safeguarded Newton iterations.
 double choose(double old,double cost) const {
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
   for(int j=0;j<int(coef.size());++j) {
     double old=coef[j];
     buf.clear();
     for(int k:active){
       int row=a.l+(pixel?k:j),col=pixel?j:k;
       double base=std::max(1e-12,eta(row,col)-x[k]*old);
       buf.push_back({x[k],base,Y(row,col)});
     }
     double v=choose(old,pixel?tv:tu);
     if(v!=old) {
       int i=0;
       for(int k:active) {
         int row=a.l+(pixel?k:j),col=pixel?j:k;
         eta(row,col)=buf[i++].b+x[k]*v;
       }
       coef[j]=v;
     }
   }
 }
 double worth(const Part& a) const {
   double val=-pen(a);
   for(int j=0;j<p;++j) if(a.v[j]>0)
     for(int i=a.l;i<a.r;++i)if(a.u[i-a.l]>0) {
       double x=a.v[j]*a.u[i-a.l];
       val+=llgain(Y(i,j),std::max(1e-12,eta(i,j)-x),x);
     }
   return val;
 }
 double objective(const std::vector<Part>& parts) const {
   double v=0;
   for(R_xlen_t i=0;i<Y.size();++i) {
     double y=Y[i],m=eta[i];
     v+=2*(m-y+(y>0?y*std::log(y/m):0.));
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
       double v=0;
       for(int d=-2;d<=2;d++){
         int l=std::min(n-1,std::max(0,i+d));
         v+=(3-std::abs(d))*(Y(l,j)-eta(l,j));
       }
       pulse[i]=v/9.;
     }
     for(int i=0;i<n;++i)if((i==0||pulse[i]>pulse[i-1])&&(i==n-1||pulse[i]>=pulse[i+1])){
       double z=pulse[i]/std::sqrt(eta(i,j)+1);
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
         double v=std::max(1.,Y(c,j)-eta(c,j));
         double s=0;
         for(int d=-1;d<=1;d++) {
           int l=std::min(n-1,std::max(0,i+d));
           s+=(2-std::abs(d))*(Y(l,j)-eta(l,j));
         }
         x.push_back(s/(4*v));
       }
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
 // profiles fixed. Only the subsequent Poisson iterations are scored.
 void init(std::vector<Part>& v) {
   for(int it=0;it<5;++it)for(auto &a:v){
     double den=std::inner_product(a.u.begin(),a.u.end(),a.u.begin(),0.);
     for(int j=0;j<p;++j){
       double g=0.;
       for(int i=a.l;i<a.r;++i) g+=a.u[i-a.l]*(Y(i,j)-eta(i,j));
       double t=std::max(0.,a.v[j]+g/den);
       for(int i=a.l;i<a.r;++i) eta(i,j)+=(t-a.v[j])*a.u[i-a.l];
       a.v[j]=t;
     }
   }
 }
};
}
// [[Rcpp::export]]
List ordered_fit(NumericMatrix y,NumericMatrix background,bool automatic,int radius,int cap,
                 double priceU,double priceV,double charge,int sweeps,int rounds,double cutoff,bool merge,int mode=0,bool local=true,double alpha=0.05) {
 if(automatic)floor_est(y,background);
 Workspace w(y,background,radius,priceU,priceV,charge);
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
