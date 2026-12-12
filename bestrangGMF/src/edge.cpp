// Largest eigenvalues of independent real white Wishart matrices.
// Bidiagonal chi model followed by bisection on the inertia of B B'.
// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <cmath>
// [[Rcpp::export]]
Rcpp::NumericVector white_edges(int n,int p,int draws) {
  if(n<1||p<1||draws<1)Rcpp::stop("Invalid null dimensions.");
  const int m=std::min(n,p),M=std::max(n,p);
  std::vector<double> diag(m),off(m);
  Rcpp::NumericVector values(draws);
  for(int s=0;s<draws;s++){
    if(s%32==0)Rcpp::checkUserInterrupt();
    double previous=0.,upper=0.;
    for(int j=0;j<m;j++){
      double u=R::rchisq(M-j), v=j ? R::rchisq(m-j) : 0.;
      diag[j]=u+v;off[j]=previous*v;
      previous=u;
      upper=std::max(upper,diag[j]);
    }
    upper*=3.;  // Gershgorin and PSD bound on adjacent entries
    double lower=0.;
    for(int it=0;it<48;it++){
      double x=(lower+upper)/2.,t=x-diag[0];
      // xI - BB' is positive definite iff all LDL pivots are positive.
      for(int j=1;j<m && t>0;++j)t=x-diag[j]-off[j]/t;
      if(t>0.)upper=x;else lower=x;
    }
    values[s]=upper;
  }
  return values;
}
