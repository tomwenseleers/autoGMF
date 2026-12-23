#include <Rcpp.h>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

// Compute exact per-column centred or uncentred sums of squares on a dgCMatrix
// without copying or densifying the input matrix.
// [[Rcpp::export]]
NumericVector sparse_col_ssq(const NumericVector& x,
                             const IntegerVector& p,
                             int n,
                             const NumericVector& shift,
                             int ncores = 1) {
  int ncol = p.size() - 1;
  if (ncores < 1) ncores = 1;
  NumericVector out(ncol);
  const double* px = x.begin();
  const int* pp = p.begin();
  const double* pshift = shift.begin();
  double* pout = out.begin();
  bool centered = (shift.size() == ncol);
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(ncores) if(ncores > 1 && ncol >= 256)
#endif
  for (int j = 0; j < ncol; ++j) {
    int start = pp[j];
    int end = pp[j + 1];
    double mu = centered ? pshift[j] : 0.0;
    double acc = 0.0;
    for (int idx = start; idx < end; ++idx) {
      double d = px[idx] - mu;
      acc += d * d;
    }
    if (centered) {
      int zeros = n - (end - start);
      if (zeros > 0) acc += static_cast<double>(zeros) * mu * mu;
    }
    pout[j] = acc;
  }
  return out;
}
