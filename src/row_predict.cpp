// [[Rcpp::depends(RcppEigen)]]
#define EIGEN_DONT_PARALLELIZE
#include "coverage_build.h"
#include <RcppEigen.h>
#include <vector>
#include <map>
#include "row_size.h"
using Eigen::MatrixXd;
using Eigen::VectorXd;

// .rm_predict() of R/row_model.R in C++ (the same numbers): every cell of the table from the
// fitted model for several rows per species, given what is measured in its row (its own value
// is not used), with the variance of a new measurement.
// Y: rows x traits (NA: not measured); X: design; z: covariate of the slopes; sp, grp: from 0;
// U: D x (m + 1) for each species, one after the other (f$u); b: effects; uv: D * D for each
// species (f$uv); Vb: variance of the effects; W: covariance of the rows.
// [[Rcpp::export]]
Rcpp::List row_predict_cpp(Rcpp::NumericMatrix Y, Rcpp::NumericMatrix X, Rcpp::NumericVector z, Rcpp::IntegerVector sp,
                           Rcpp::IntegerVector grp, int G, bool slopes, int S, Rcpp::NumericVector U,
                           Rcpp::NumericVector b, Rcpp::NumericMatrix uv, Eigen::Map<Eigen::MatrixXd> Vb,
                           Eigen::Map<Eigen::MatrixXd> W) {
  row_size(Y.nrow(), Y.ncol(), X.ncol(), G, slopes, S, 2.0 * S);
  const int n = Y.nrow(), K = Y.ncol(), p = X.ncol(), m = b.size(), q = m + 1, D = slopes ? 2 * K : K;
  if (K > 30 || X.nrow() != n || sp.size() != n || (G && grp.size() != n) || (slopes && z.size() != n) || m != K * p + K * G ||
      U.size() != (R_xlen_t) D * q * S || uv.nrow() != D * D || uv.ncol() != S || Vb.rows() != m || Vb.cols() != m || W.rows() != K || W.cols() != K)
    Rcpp::stop("Invalid sizes");
  const double* Up = U.begin();
  Rcpp::NumericMatrix u(S, D), fit(n, K), mu(n, K), va(n, K);
  for (int i = 0; i < S; ++i) for (int a = 0; a < D; ++a) {
    const double* A = Up + (size_t) i * D * q; double s = A[a + (size_t) D * m];
    for (int j = 0; j < m; ++j) s -= A[a + (size_t) D * j] * b[j];
    u(i, a) = s;
  }
  for (int r = 0; r < n; ++r) for (int k = 0; k < K; ++k) {
    double s = u(sp[r], k); if (slopes) s += z[r] * u(sp[r], K + k);
    for (int c = 0; c < p; ++c) s += X(r, c) * b[k * p + c];
    if (G) s += b[K * p + k * G + grp[r]];
    fit(r, k) = s;
  }
  // the loadings of every pattern of measured traits, made once: co (K for each trait h) and the variance left
  struct Pat { std::vector<double> co, left; };
  std::map<long, Pat> pats;
  std::vector<double> g(m), cu(D); VectorXd gv(m);
  for (int r = 0; r < n; ++r) {
    long key = 0; for (int k = 0; k < K; ++k) if (!ISNAN(Y(r, k))) key |= 1L << k;
    std::map<long, Pat>::iterator it = pats.find(key);
    if (it == pats.end()) {
      Pat pt; pt.co.assign((size_t) K * K, 0.0); pt.left.assign(K, 0.0);
      for (int h = 0; h < K; ++h) {
        std::vector<int> o; for (int k = 0; k < K; ++k) if (k != h && (key >> k & 1L)) o.push_back(k);
        const int mo = o.size(); pt.co[h + (size_t) K * h] = 1; pt.left[h] = W(h, h);
        if (!mo) continue;
        MatrixXd Woo(mo, mo); VectorXd wh(mo);
        for (int i = 0; i < mo; ++i) { wh(i) = W(o[i], h); for (int j = 0; j < mo; ++j) Woo(i, j) = W(o[i], o[j]); }
        const VectorXd B = Woo.partialPivLu().solve(wh);
        for (int i = 0; i < mo; ++i) pt.co[o[i] + (size_t) K * h] = -B(i);
        pt.left[h] -= B.dot(wh);
      }
      it = pats.insert(std::make_pair(key, pt)).first;
    }
    const Pat& pt = it->second; const int i = sp[r]; const double* A = Up + (size_t) i * D * q;
    for (int h = 0; h < K; ++h) {
      const double* co = &pt.co[(size_t) K * h]; double s = fit(r, h);
      for (int k = 0; k < K; ++k) if (k != h && co[k] != 0) s -= (Y(r, k) - fit(r, k)) * co[k];
      mu(r, h) = s;
      for (int k = 0; k < K; ++k) { cu[k] = co[k]; if (slopes) cu[K + k] = z[r] * co[k]; }
      std::fill(g.begin(), g.end(), 0.0);
      for (int k = 0; k < K; ++k) if (co[k] != 0) {
        for (int c = 0; c < p; ++c) g[k * p + c] = co[k] * X(r, c);
        if (G) g[K * p + k * G + grp[r]] = co[k];
      }
      double v = 0;
      for (int a = 0; a < D; ++a) {
        if (cu[a] == 0) continue;
        for (int j = 0; j < m; ++j) g[j] -= cu[a] * A[a + (size_t) D * j];
        for (int c = 0; c < D; ++c) v += cu[a] * cu[c] * uv(a + D * c, i);
      }
      for (int j = 0; j < m; ++j) gv(j) = g[j];
      va(r, h) = pt.left[h] + v + gv.dot(Vb * gv);
    }
  }
  return Rcpp::List::create(Rcpp::_["mu"] = mu, Rcpp::_["var"] = va, Rcpp::_["u"] = u, Rcpp::_["fit"] = fit);
}
