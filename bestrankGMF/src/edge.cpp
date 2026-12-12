// Largest eigenvalues of independent real white Wishart matrices.
// Bidiagonal chi model followed by bisection on the inertia of B B'.
// RNG draws run serially (preserving exact seed reproducibility) and LDL
// inertia bisections are parallelised across draws via OpenMP when ncores > 1.
// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::export]]
Rcpp::NumericVector white_edges(int n,int p,int draws,int ncores=1) {
  if(n<1||p<1||draws<1)Rcpp::stop("Invalid null dimensions.");
  if(ncores<1)ncores=1;
  const int m=std::min(n,p),M=std::max(n,p);
  std::vector<double> diag_all(static_cast<size_t>(draws)*m);
  std::vector<double> off_all(static_cast<size_t>(draws)*m);
  std::vector<double> upper_all(draws);
  for(int s=0;s<draws;s++){
    if(s%32==0)Rcpp::checkUserInterrupt();
    double previous=0.,upper=0.;
    double* diag = diag_all.data() + static_cast<size_t>(s)*m;
    double* off  = off_all.data()  + static_cast<size_t>(s)*m;
    for(int j=0;j<m;j++){
      double u=R::rchisq(M-j), v=j ? R::rchisq(m-j) : 0.;
      diag[j]=u+v;off[j]=previous*v;
      previous=u;
      upper=std::max(upper,diag[j]);
    }
    upper_all[s]=upper*3.;  // Gershgorin and PSD bound on adjacent entries
  }
  Rcpp::NumericVector values(draws);
  double* pval = values.begin();
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(ncores) if(ncores > 1 && draws >= 32 && m >= 16)
#endif
  for(int s=0;s<draws;s++){
    const double* diag = diag_all.data() + static_cast<size_t>(s)*m;
    const double* off  = off_all.data()  + static_cast<size_t>(s)*m;
    double lower=0., upper=upper_all[s];
    for(int it=0;it<48;it++){
      double x=(lower+upper)/2.,t=x-diag[0];
      // xI - BB' is positive definite iff all LDL pivots are positive.
      for(int j=1;j<m && t>0;++j)t=x-diag[j]-off[j]/t;
      if(t>0.)upper=x;else lower=x;
    }
    pval[s]=upper;
  }
  return values;
}
