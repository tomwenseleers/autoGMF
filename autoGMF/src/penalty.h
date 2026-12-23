#ifndef BESTRANKGMF_PENALTY_H
#define BESTRANKGMF_PENALTY_H
#include <cmath>
#include <algorithm>
namespace brgmf {
struct Charge {
  double m,p,value;
};
// The ratio r is the participation fraction of the conditional
// information. Activate compression only above the nominal noise edge.
inline Charge charge(int mode,double n,double p,double rn,double rp,double energy,
                     double code,double alpha) {
  const double edge=std::pow(std::sqrt(n)+std::sqrt(p),2);
  const double omega=energy>edge ? 1-edge/energy : 0.;
  const double a=n*(1.-omega*(1.-rn)), b=p*(1.-omega*(1.-rp));
  const double root=std::sqrt(a*b);
  double q=0.;
  if(mode==1){
    const double gap=std::max(2.*root,energy-a-b);
    const double spike=.5*(gap+std::sqrt(std::max(0.,gap*gap-4.*a*b)));
    q=2.*(a+b+2.*a*b/spike+code);
  } else {
    q=std::pow(std::sqrt(a)+std::sqrt(b)+std::sqrt(2.*(code-std::log(alpha))),2);
  }
  return {a,b,q};
}
inline double fraction(double sum,double sq,double n) {
  if(!(sq>0.))return 1.;
  return std::min(1.,std::max(1./n,(sum*sum)/(n*sq)));
}
}
#endif
