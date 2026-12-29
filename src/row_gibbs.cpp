// [[Rcpp::depends(RcppEigen)]]
#define EIGEN_DONT_PARALLELIZE
#include "coverage_build.h"
#include <RcppEigen.h>
#include <map>
#include <vector>
#include <cmath>
#include "row_size.h"
using Eigen::MatrixXd;
using Eigen::VectorXd;

// Sweeps of a Gibbs sampler at fixed covariances, for class traits with several rows per species (.cl_walk() in
// R/row_classes.R). A sweep draws the effects and the species values given the latent values, as row_model_cpp(what = 2),
// and then the latent value behind every class given the rest. Between sweeps only the latent values change, so all
// matrices of the tree are worked out once. The random numbers are taken in the order of the R code this replaces.
template<int DD> struct Types {
  enum { Max = DD == Eigen::Dynamic ? 24 : DD };
  typedef Eigen::Matrix<double, DD, DD, 0, Max, Max> Small;
  typedef Eigen::Matrix<double, DD, 1, 0, Max, 1> Vec;
  typedef Eigen::Matrix<double, DD, Eigen::Dynamic> Wide;
};
template<class Small> static Small root_of(const Small& S) {
  // (the symmetric root: it moves smoothly with S, so rounding, as from another number of threads, cannot turn a draw)
  Eigen::SelfAdjointEigenSolver<Small> e(S); Small A = e.eigenvectors();
  for (int j = 0; j < S.cols(); ++j) A.col(j) *= std::sqrt(std::max(e.eigenvalues()(j), 0.0));
  return A * e.eigenvectors().transpose();
}
template<class Small, class Wide> struct Node { Small C, F, R, P; Wide H, CH; };   // P: what lies below; H, CH: its columns of X, and C times these
template<class Small, class Wide> static double message(Node<Small, Wide>& o, const Small& T) {
  const int D = T.rows(); Small A = Small::Identity(D, D) + T * o.P; Eigen::PartialPivLU<Small> lu(A);
  o.F = lu.inverse(); o.C = o.F * T; o.C = (0.5 * (o.C + o.C.transpose())).eval(); o.R = root_of<Small>(o.C); o.CH = o.C * o.H;
  return lu.matrixLU().diagonal().array().abs().log().sum();
}
// a normal value with mean m and SD s between lo and hi (.cl_tn())
static double between(double m, double s, double lo, double hi) {
  const double a = (lo - m) / s, b = (hi - m) / s; const bool flip = a + b > 0; const double a2 = flip ? -b : a, b2 = flip ? -a : b;
  const double la = R::pnorm(a2, 0, 1, 1, 1), lb = R::pnorm(b2, 0, 1, 1, 1), u = unif_rand();
  const double x = R::qnorm(lb + std::log(u + (1 - u) * std::exp(la - lb)), 0, 1, 1, 1);
  return m + (flip ? -1 : 1) * s * std::min(std::max(x, a2), b2);
}

template<int DD> static Rcpp::List walk(Rcpp::NumericMatrix Y0, const Eigen::Map<MatrixXd> X, const Rcpp::LogicalVector& use, const Rcpp::IntegerVector& sp, int S,
                                        const Rcpp::IntegerVector& parent, const Rcpp::IntegerVector& child, const Rcpp::NumericVector& len, const Rcpp::NumericVector& depth,
                                        const Rcpp::NumericVector& prior, const MatrixXd& SP, const MatrixXd& SS, const MatrixXd& W,
                                        const Rcpp::IntegerVector& cell, const Rcpp::IntegerVector& trait, const Rcpp::NumericVector& lo, const Rcpp::NumericVector& hi, int sweeps) {
  typedef typename Types<DD>::Small Small; typedef typename Types<DD>::Vec Vec; typedef typename Types<DD>::Wide Wide; typedef Node<Small, Wide> Nd;
  const int n = Y0.nrow(), K = Y0.ncol(), p = X.cols(), m = K * p, E = child.size(), N = E + 1; const Rcpp::List bad = Rcpp::List::create(Rcpp::_["ok"] = false);
  Rcpp::NumericMatrix Yr = Rcpp::clone(Y0); double* Y = Yr.begin();
  std::vector<long> code; std::vector<MatrixXd> Wi; std::vector<int> pat(n, -1); std::map<long, int> seen;
  for (int r = 0; r < n; ++r) { if (!use[r]) continue;
    long c = 0; for (int k = 0; k < K; ++k) if (std::isfinite(Y[r + n * k])) c |= 1L << k;
    const auto it = seen.find(c); int at = it == seen.end() ? -1 : it->second;
    if (at < 0) {
      std::vector<int> o; for (int k = 0; k < K; ++k) if (c >> k & 1L) o.push_back(k);
      const int q = o.size(); MatrixXd A(q, q), B = MatrixXd::Zero(K, K); for (int i = 0; i < q; ++i) for (int j = 0; j < q; ++j) A(i, j) = W(o[i], o[j]);
      Eigen::LLT<MatrixXd> l(A); if (l.info() != Eigen::Success) return bad;
      const MatrixXd I = l.solve(MatrixXd::Identity(q, q)); for (int i = 0; i < q; ++i) for (int j = 0; j < q; ++j) B(o[i], o[j]) = I(i, j);
      at = code.size(); seen[c] = at; code.push_back(c); Wi.push_back(B);
    }
    pat[r] = at;
  }
  // what does not change: information, columns of X, and the variance of the effects
  std::vector<Nd> tip(S), edge(E);
  std::vector<Small> P(N, Small::Zero(K, K)); std::vector<Wide> M(N, Wide::Zero(K, m)); MatrixXd V = MatrixXd::Zero(m, m);
  for (int i = 0; i < S; ++i) { tip[i].P = Small::Zero(K, K); tip[i].H = Wide::Zero(K, m); }
  for (int r = 0; r < n; ++r) { if (pat[r] < 0) continue; const MatrixXd& w = Wi[pat[r]]; Nd& t = tip[sp[r]];
    for (int k = 0; k < K; ++k) for (int l = 0; l < K; ++l) { const double g = w(k, l); if (g == 0) continue; t.P(k, l) += g;
      for (int a = 0; a < p; ++a) { t.H(k, l * p + a) += g * X(r, a); for (int b = 0; b < p; ++b) V(k * p + a, l * p + b) += g * X(r, a) * X(r, b); } } }
  for (int k = 0; k < K; ++k) for (int a = 0; a < p; ++a) V(k * p + a, k * p + a) += prior[a];
  const Small SPs = SP, SSs = SS;
  for (int i = 0; i < S; ++i) { Nd& t = tip[i]; const double d = depth[i]; message<Small, Wide>(t, SSs); V.noalias() -= t.H.transpose() * t.CH;
    P[i] = (t.P - t.P * t.C * t.P) / (d * d); M[i] = (t.H - t.P * t.CH) / d; }
  for (int e = E - 1; e >= 0; --e) { const int c = child[e] - 1, a = parent[e] - 1; Nd& o = edge[e]; o.P = P[c]; o.H.swap(M[c]);
    message<Small, Wide>(o, Small(len[e] * SPs)); V.noalias() -= o.H.transpose() * o.CH; P[a] += o.P - o.P * o.C * o.P; M[a] += o.H - o.P * o.CH; }
  Eigen::LLT<MatrixXd> l(V); if (l.info() != Eigen::Success || !V.allFinite()) return bad;
  const MatrixXd BL = l.matrixU().solve(MatrixXd::Identity(m, m));

  Wide hy(K, S), My(K, N), x(K, N), u(K, S); VectorXd vy(m), z(m); Vec g(K), e1(K); MatrixXd fit(n, K); const int J = cell.size();
  for (int s = 0; s < sweeps; ++s) {
    Rcpp::checkUserInterrupt();
    hy.setZero(); My.setZero(); vy.setZero();
    for (int r = 0; r < n; ++r) { if (pat[r] < 0) continue; const MatrixXd& w = Wi[pat[r]];
      for (int k = 0; k < K; ++k) { double a = 0; for (int j = 0; j < K; ++j) if (w(k, j) != 0) a += w(k, j) * Y[r + n * j];
        hy(k, sp[r]) += a; for (int c = 0; c < p; ++c) vy(k * p + c) += X(r, c) * a; } }
    for (int i = 0; i < S; ++i) { const Nd& t = tip[i]; vy.noalias() -= t.CH.transpose() * hy.col(i); g.noalias() = t.C * hy.col(i); My.col(i) = (hy.col(i) - t.P * g) / depth[i]; }
    for (int e = E - 1; e >= 0; --e) { const Nd& o = edge[e]; const int c = child[e] - 1; vy.noalias() -= o.CH.transpose() * My.col(c);
      g.noalias() = o.C * My.col(c); My.col(parent[e] - 1) += My.col(c) - o.P * g; }
    for (int j = 0; j < m; ++j) z(j) = norm_rand();
    const VectorXd b = l.solve(vy) + BL * z;
    x.setZero();
    for (int e = 0; e < E; ++e) { const Nd& o = edge[e]; const int c = child[e] - 1; for (int k = 0; k < K; ++k) e1(k) = norm_rand();
      x.col(c) = o.F * x.col(parent[e] - 1) + o.C * My.col(c) - o.CH * b + o.R * e1; }
    for (int i = 0; i < S; ++i) { const Nd& t = tip[i]; for (int k = 0; k < K; ++k) e1(k) = norm_rand();
      u.col(i) = t.F * x.col(i) / depth[i] + t.C * hy.col(i) - t.CH * b + t.R * e1; }
    fit.noalias() = X * Eigen::Map<const MatrixXd>(b.data(), p, K);
    for (int r = 0; r < n; ++r) for (int k = 0; k < K; ++k) fit(r, k) += u(k, sp[r]);
    // the latent values, trait after trait (the cells are in that order)
    for (int j = 0; j < J; ++j) { const int r = cell[j], k = trait[j]; const MatrixXd& w = Wi[pat[r]]; double a = 0;
      for (int q = 0; q < K; ++q) if (q != k && w(k, q) != 0) a += w(k, q) * (Y[r + n * q] - fit(r, q));
      Y[r + n * k] = between(fit(r, k) - a / w(k, k), std::sqrt(1 / w(k, k)), lo[j], hi[j]); }
  }
  return Rcpp::List::create(Rcpp::_["ok"] = true, Rcpp::_["Z"] = Yr, Rcpp::_["fit"] = fit);
}

// Y: rows x K, NaN at gaps, latent values at classes; use: rows with a value; sp: species of a row, from 0
// cell, trait: row and column of every measured class, from 0, in the order of the traits; lo, hi: where its latent value lies
// ok = FALSE: a covariance matrix is singular to rounding, and no random number was taken.
// [[Rcpp::export]]
Rcpp::List row_gibbs_cpp(Rcpp::NumericMatrix Y, const Eigen::Map<Eigen::MatrixXd> X, Rcpp::LogicalVector use, Rcpp::IntegerVector sp, int S, Rcpp::IntegerVector parent, Rcpp::IntegerVector child,
                         Rcpp::NumericVector len, Rcpp::NumericVector depth, Rcpp::NumericVector prior, Eigen::MatrixXd SP, Eigen::MatrixXd SS, Eigen::MatrixXd W,
                         Rcpp::IntegerVector cell, Rcpp::IntegerVector trait, Rcpp::NumericVector lo, Rcpp::NumericVector hi, int sweeps) {
  const int n = Y.nrow(), K = Y.ncol(), J = cell.size();
  if (K > 24) Rcpp::stop("too many traits for this model");
  if (sweeps < 1) Rcpp::stop("one sweep or more");
  row_size(n, K, X.cols(), 0, false, S, child.size() + 1.0);
  row_places(n, sp, S, sp, 0, parent, child, len.size(), depth.size());
  if (X.rows() != n || use.size() != n || sp.size() != n || prior.size() != X.cols() || SP.rows() != K || SS.rows() != K || W.rows() != K || depth.size() < S ||
      parent.size() != child.size() || len.size() != child.size() || trait.size() != J || lo.size() != J || hi.size() != J) Rcpp::stop("sizes do not match");
  for (int j = 0; j < J; ++j) if (cell[j] < 0 || cell[j] >= n || trait[j] < 0 || trait[j] >= K || !use[cell[j]] || !std::isfinite(Y(cell[j], trait[j]))) Rcpp::stop("cell out of range");
#define GO(DD) return walk<DD>(Y, X, use, sp, S, parent, child, len, depth, prior, SP, SS, W, cell, trait, lo, hi, sweeps)
  switch (K) { case 2: GO(2); case 3: GO(3); case 4: GO(4); case 5: GO(5); case 6: GO(6); default: GO(Eigen::Dynamic); }
#undef GO
}
