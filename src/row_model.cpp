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

// Rows of species in one latent normal, by one pass over the tree
// (dev/random_slopes/DESIGN.md, section 2).
//
//   y_jk = x_j' beta_k + c_group(j),k + a_ik + b_ik z_j + e_jk,   e_j ~ N(0, W)
//   u_i = (a_i, b_i),   vec(U) ~ N(0, SP (x) R + SS (x) I),   c_g ~ N(0, SG)
//
// D = K (levels only) or 2K (levels and slopes on z). The rows of a species
// enter as information on u_i: L = sum Z' W_oo^-1 Z and H = sum Z' W_oo^-1 [X, G, y].
// Messages have the form (I + T P)^-1, so any covariance may be singular.

// DD: the number of columns D when it is one of the common ones (much faster), else Dynamic.
template<int DD> struct Types {
  enum { Max = DD == Eigen::Dynamic ? 24 : DD };
  typedef Eigen::Matrix<double, DD, DD, 0, Max, Max> Small;
  typedef Eigen::Matrix<double, DD, Eigen::Dynamic> Wide;
};
template<class Small> struct Msg { Small C, F; double ld; };
template<class Small> static Msg<Small> message(const Small& T, const Small& P) {
  const int D = P.rows();
  Small A = Small::Identity(D, D) + T * P;
  Eigen::PartialPivLU<Small> lu(A);
  Msg<Small> o; o.F = lu.inverse(); o.C = o.F * T; o.C = (0.5 * (o.C + o.C.transpose())).eval();
  o.ld = lu.matrixLU().diagonal().array().abs().log().sum();
  return o;
}
static MatrixXd root_of(const MatrixXd& S) {            // the symmetric A with S = A A (see row_gibbs.cpp); S may be singular
  if (!S.rows()) return S;
  Eigen::SelfAdjointEigenSolver<MatrixXd> e(S);
  return e.eigenvectors() * e.eigenvalues().cwiseMax(0.0).cwiseSqrt().asDiagonal() * e.eigenvectors().transpose();
}
// Copy by element: for a block of one number some compilers warn about the usual copy.
template<class Small> static MatrixXd plain(const Small& A) {
  MatrixXd B(A.rows(), A.cols()); for (int j = 0; j < A.cols(); ++j) for (int i = 0; i < A.rows(); ++i) B(i, j) = A(i, j);
  return B;
}
static VectorXd normals(int n) { VectorXd v(n); for (int i = 0; i < n; ++i) v(i) = norm_rand(); return v; }

template<int DD> static Rcpp::List row_pass(const Eigen::Map<Eigen::MatrixXd> Y, const Eigen::Map<Eigen::MatrixXd> X,
                         const Eigen::Map<Eigen::VectorXd> z, const Rcpp::IntegerVector& sp,
                         const Rcpp::IntegerVector& grp, int S, int G, bool slopes,
                         const Rcpp::IntegerVector& parent, const Rcpp::IntegerVector& child,
                         const Eigen::Map<Eigen::VectorXd> len, const Eigen::Map<Eigen::VectorXd> depth,
                         const Eigen::Map<Eigen::VectorXd> prior,
                         const Eigen::Map<Eigen::MatrixXd> SP, const Eigen::Map<Eigen::MatrixXd> SS,
                         const Eigen::Map<Eigen::MatrixXd> W, const Eigen::Map<Eigen::MatrixXd> SG, int what,
                         const Eigen::MatrixXd& noise) {
  typedef typename Types<DD>::Small Small; typedef typename Types<DD>::Wide Wide;
  const int n = Y.rows(), K = Y.cols(), p = X.cols(), D = slopes ? 2 * K : K;
  const int nb = K * p, nc = K * G, q = nb + nc + 1, E = child.size(), N = E + 1;
  if (D > 24) Rcpp::stop("too many traits for this model");
  // inverse of W on the measured traits, one per pattern; a row with noise of its
  // own (R/row_classes.R: a pseudo-value behind a class) has one of its own
  const bool noisy = noise.size() > 0 && (noise.array() != 0).any();
  std::vector<int> pat(n); std::vector<long> mask(n); std::vector<MatrixXd> Wi; std::vector<double> ldw; std::map<long, int> seen;
  for (int r = 0; r < n; ++r) {
    long c = 0; for (int k = 0; k < K; ++k) if (std::isfinite(Y(r, k))) c |= 1L << k;
    const bool own = noisy && (noise.row(r).array() != 0).any();
    int at = -1; if (!own) { const auto it = seen.find(c); if (it != seen.end()) at = it->second; }
    if (at < 0) {
      std::vector<int> o; for (int k = 0; k < K; ++k) if (c >> k & 1L) o.push_back(k);
      const int m = o.size(); MatrixXd A(m, m), B = MatrixXd::Zero(K, K);
      for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) A(i, j) = W(o[i], o[j]) + (own && i == j ? noise(r, o[i]) : 0.0);
      Eigen::LLT<MatrixXd> l(A); if (l.info() != Eigen::Success) return Rcpp::List::create(Rcpp::_["ll"] = R_NegInf);
      MatrixXd I = l.solve(MatrixXd::Identity(m, m));
      for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) B(o[i], o[j]) = I(i, j);
      at = Wi.size(); if (!own) seen[c] = at; Wi.push_back(B); ldw.push_back(2 * l.matrixLLT().diagonal().array().log().sum());
    }
    pat[r] = at; mask[r] = c;
  }
  // information of every species, and the crossproduct of [X, G, y]
  std::vector<Small> L(S, Small::Zero(D, D)); Wide H = Wide::Zero(D, q * S); MatrixXd V = MatrixXd::Zero(q, q);
  double ld = 0;
  for (int r = 0; r < n; ++r) {
    const MatrixXd& w = Wi[pat[r]]; ld += ldw[pat[r]]; const int i = sp[r]; auto h = H.middleCols(q * i, q);
    for (int k = 0; k < K; ++k) {
      double wy = 0; for (int l = 0; l < K; ++l) if (w(k, l) != 0) wy += w(k, l) * Y(r, l);
      if (!(mask[r] >> k & 1L)) continue;
      h(k, q - 1) += wy; if (slopes) h(K + k, q - 1) += z(r) * wy;
      V(q - 1, q - 1) += Y(r, k) * wy;
      for (int a = 0; a < p; ++a) V(k * p + a, q - 1) += X(r, a) * wy;
      if (G) V(nb + k * G + grp[r], q - 1) += wy;
      for (int l = 0; l < K; ++l) {
        const double g = w(k, l); if (g == 0) continue;
        L[i](k, l) += g;
        if (slopes) { L[i](K + k, l) += g * z(r); L[i](k, K + l) += g * z(r); L[i](K + k, K + l) += g * z(r) * z(r); }
        for (int a = 0; a < p; ++a) {
          h(k, l * p + a) += g * X(r, a); if (slopes) h(K + k, l * p + a) += g * z(r) * X(r, a);
          for (int b = 0; b < p; ++b) V(k * p + a, l * p + b) += g * X(r, a) * X(r, b);
        }
        if (G) {
          const int c = nb + l * G + grp[r];
          h(k, c) += g; if (slopes) h(K + k, c) += g * z(r);
          V(nb + k * G + grp[r], c) += g;
          for (int a = 0; a < p; ++a) V(k * p + a, c) += g * X(r, a);
        }
      }
    }
  }
  for (int a = 0; a < q; ++a) for (int b = 0; b < a; ++b) if (b < nb && a >= nb) V(a, b) = V(b, a);
  V.row(q - 1).head(q - 1) = V.col(q - 1).head(q - 1).transpose();
  for (int k = 0; k < K; ++k) for (int a = 0; a < p; ++a) V(k * p + a, k * p + a) += prior(a);
  // up the tree
  const Small TS = SS; Wide Ch(D, q);
  std::vector<Small> P(N, Small::Zero(D, D)); Wide M = Wide::Zero(D, q * N);
  std::vector<Msg<Small> > tip(S), edge(E);
  for (int i = 0; i < S; ++i) {
    if (i % 64 == 0) Rcpp::checkUserInterrupt();
    auto h = H.middleCols(q * i, q); Msg<Small> o = message<Small>(TS, L[i]); Ch.noalias() = o.C * h;
    V.noalias() -= h.transpose() * Ch; ld += o.ld; const double d = depth(i);
    P[i] = (L[i] - L[i] * o.C * L[i]) / (d * d); M.middleCols(q * i, q) = (h - L[i] * Ch) / d;
    if (what) tip[i] = o;
  }
  for (int e = E - 1; e >= 0; --e) {
    if (e % 64 == 0) Rcpp::checkUserInterrupt();
    const int c = child[e] - 1, a = parent[e] - 1; auto h = M.middleCols(q * c, q);
    Msg<Small> o = message<Small>(Small(len(e) * SP), P[c]); Ch.noalias() = o.C * h;
    V.noalias() -= h.transpose() * Ch; ld += o.ld;
    P[a] += P[c] - P[c] * o.C * P[c]; M.middleCols(q * a, q) += h - P[c] * Ch;
    if (what) edge[e] = o;
  }
  // fixed and group effects: (beta, c) = B t with t of flat and unit precision
  const int m = q - 1; const MatrixXd rg = root_of(SG); MatrixXd B = MatrixXd::Identity(m, m);
  for (int k = 0; k < K && G; ++k) for (int l = 0; l < K; ++l) for (int g = 0; g < G; ++g)
    B(nb + k * G + g, nb + l * G + g) = rg(k, l);
  const MatrixXd V0 = V.topLeftCorner(m, m); const VectorXd vy = V.col(m).head(m);
  MatrixXd A = G ? MatrixXd(B.transpose() * V0 * B) : V0;
  for (int i = nb; i < m; ++i) A(i, i) += 1;
  Eigen::LLT<MatrixXd> l(A);
  if (l.info() != Eigen::Success) return Rcpp::List::create(Rcpp::_["ll"] = R_NegInf);
  const VectorXd t = l.solve(B.transpose() * vy); const VectorXd b = B * t;
  const double ll = -0.5 * (ld + 2 * l.matrixLLT().diagonal().array().log().sum() + V(m, m) - b.dot(vy));
  if (!what) return Rcpp::List::create(Rcpp::_["ll"] = ll, Rcpp::_["b"] = b);
  // Lb Lb' = variance of the effects
  const MatrixXd Lb = l.matrixU().solve(MatrixXd::Identity(m, m)); MatrixXd BL = B * Lb;

  if (what == 2) {
    const VectorXd bd = b + BL * normals(m); VectorXd w(q); w.head(m) = -bd; w(m) = 1;
    Wide x = Wide::Zero(D, N), u(D, S);
    for (int e = 0; e < E; ++e) { if (e % 64 == 0) Rcpp::checkUserInterrupt(); const int c = child[e] - 1, a = parent[e] - 1;
      x.col(c) = edge[e].F * x.col(a) + edge[e].C * (M.middleCols(q * c, q) * w) + root_of(edge[e].C) * normals(D); }
    for (int i = 0; i < S; ++i)
      u.col(i) = tip[i].F * x.col(i) / depth(i) + tip[i].C * (H.middleCols(q * i, q) * w) + root_of(tip[i].C) * normals(D);
    return Rcpp::List::create(Rcpp::_["ll"] = ll, Rcpp::_["b"] = bd, Rcpp::_["u"] = MatrixXd(u.transpose()));
  }

  // Down the tree: mean (for every column of [X, G, y]) and variance of the
  // values given the effects, and the scores. With s the derivative of the
  // log-likelihood of what lies below a value x, and P the information there,
  // d ll / d T = (E[s s'] - P) / 2 for the covariance T of the step to x.
  VectorXd w(q); w.head(m) = -b; w(m) = 1;
  auto score = [&](const Wide& s, const Small& P, const Small& v) {
    const Eigen::Matrix<double, DD, 1> a = s * w; const Wide g = s.leftCols(m) * BL;
    return Small(0.5 * (a * a.transpose() + g * g.transpose() + P * v * P - P));
  };
  Wide x = Wide::Zero(D, q * N); std::vector<Small> v(N, Small::Zero(D, D));
  Small gP = Small::Zero(D, D), gS = gP; MatrixXd gW = MatrixXd::Zero(K, K), gG = MatrixXd::Zero(K, K);
  for (int e = 0; e < E; ++e) { if (e % 64 == 0) Rcpp::checkUserInterrupt(); const int c = child[e] - 1, a = parent[e] - 1; auto h = M.middleCols(q * c, q);
    Wide mc = edge[e].F * x.middleCols(q * a, q) + edge[e].C * h;
    v[c] = edge[e].F * v[a] * edge[e].F.transpose() + edge[e].C;
    gP += len(e) * score(h - P[c] * mc, P[c], v[c]); x.middleCols(q * c, q) = mc; }
  Wide um(D, q * S); MatrixXd uv(D * D, S);
  for (int i = 0; i < S; ++i) {
    if (i % 64 == 0) Rcpp::checkUserInterrupt();
    auto h = H.middleCols(q * i, q); const double d = depth(i);
    Wide mi = tip[i].F * x.middleCols(q * i, q) / d + tip[i].C * h;
    Small vi = tip[i].F * v[i] * tip[i].F.transpose() / (d * d) + tip[i].C;
    gS += score(h - L[i] * mi, L[i], vi); um.middleCols(q * i, q) = mi;
    for (int j = 0; j < D * D; ++j) uv(j, i) = vi.data()[j]; }
  MatrixXd Zr(K, D), F(K, q), zm, zv_;
  if (noisy) { zm = MatrixXd::Zero(n, K); zv_ = zm; }
  for (int r = 0; r < n; ++r) { const int i = sp[r]; const MatrixXd& wi = Wi[pat[r]];
    Zr.setZero(); F.setZero();
    for (int k = 0; k < K; ++k) if (mask[r] >> k & 1L) { Zr(k, k) = 1; if (slopes) Zr(k, K + k) = z(r);
      F(k, m) = Y(r, k); for (int a = 0; a < p; ++a) F(k, k * p + a) = X(r, a); if (G) F(k, nb + k * G + grp[r]) = 1; }
    F.noalias() -= Zr * um.middleCols(q * i, q);
    const VectorXd a = wi * (F * w); const MatrixXd g = wi * (F.leftCols(m) * BL), zv = wi * Zr;
    // (without noise the sum is written as it was, so that numbers stay the same to the last bit)
    if (!noisy) { gW.noalias() += 0.5 * (a * a.transpose() + g * g.transpose() +
      zv * Eigen::Map<const MatrixXd>(uv.col(i).data(), D, D) * zv.transpose() - wi); continue; }
    const MatrixXd spread = g * g.transpose() + zv * Eigen::Map<const MatrixXd>(uv.col(i).data(), D, D) * zv.transpose();
    gW.noalias() += 0.5 * (a * a.transpose() + spread - wi);
    // mean and variance of the latent value behind a pseudo-value
    for (int k = 0; k < K; ++k) { const double e = noise(r, k); if (e == 0 || !(mask[r] >> k & 1L)) continue;
      zm(r, k) = Y(r, k) - e * a(k); zv_(r, k) = e - e * e * (wi(k, k) - spread(k, k)); } }
  if (G) { const VectorXd s = vy - V0 * b; const MatrixXd Q = V0 * BL, R = Q * Q.transpose() - V0;
    for (int k = 0; k < K; ++k) for (int j = 0; j < K; ++j) for (int g = 0; g < G; ++g) {
      const int a = nb + k * G + g, c = nb + j * G + g; gG(k, j) += 0.5 * (s(a) * s(c) + R(a, c)); } }
  Rcpp::List out = Rcpp::List::create(Rcpp::_["ll"] = ll, Rcpp::_["b"] = b, Rcpp::_["Vb"] = MatrixXd(BL * BL.transpose()),
    Rcpp::_["gP"] = plain(gP), Rcpp::_["gS"] = plain(gS), Rcpp::_["gW"] = gW, Rcpp::_["gG"] = gG,
    Rcpp::_["u"] = MatrixXd(um), Rcpp::_["uv"] = uv);
  if (noisy) { out["zm"] = zm; out["zv"] = zv_; }
  return out;
}

// Y        rows x K, NaN at gaps; rows without any value are left out before
// X        rows x p (fixed effects, first column 1); z loading of the slopes
// sp, grp  species and group of a row, from 0 (grp of length 0: no groups)
// parent, child, len, depth  tree as in .tree2_topology()
// prior    precision of the fixed effects (length p)
// what     0 log-likelihood; 1 also scores, species values and their variances;
//          2 one draw of the fixed effects, group effects and species values
// noise    rows x K, variance added to single cells (empty: none); then also
//          zm, zv: mean and variance of the value behind such a cell
// [[Rcpp::export]]
Rcpp::List row_model_cpp(const Eigen::Map<Eigen::MatrixXd> Y, const Eigen::Map<Eigen::MatrixXd> X,
                         const Eigen::Map<Eigen::VectorXd> z, const Rcpp::IntegerVector& sp,
                         const Rcpp::IntegerVector& grp, int S, int G, bool slopes,
                         const Rcpp::IntegerVector& parent, const Rcpp::IntegerVector& child,
                         const Eigen::Map<Eigen::VectorXd> len, const Eigen::Map<Eigen::VectorXd> depth,
                         const Eigen::Map<Eigen::VectorXd> prior,
                         const Eigen::Map<Eigen::MatrixXd> SP, const Eigen::Map<Eigen::MatrixXd> SS,
                         const Eigen::Map<Eigen::MatrixXd> W, const Eigen::Map<Eigen::MatrixXd> SG, int what,
                         Rcpp::Nullable<Rcpp::NumericMatrix> noise = R_NilValue) {
  row_size(Y.rows(), Y.cols(), X.cols(), G, slopes, S, child.size() + 1.0);
  if (X.rows() != Y.rows() || (slopes && z.size() != Y.rows()) || prior.size() != X.cols()) Rcpp::stop("sizes do not match");
  row_places(Y.rows(), sp, S, grp, G, parent, child, len.size(), depth.size());
  const Eigen::MatrixXd E = noise.isNotNull() ? Rcpp::as<Eigen::MatrixXd>(Rcpp::NumericMatrix(noise)) : Eigen::MatrixXd();
  switch (slopes ? 2 * Y.cols() : Y.cols()) {
    case 1: return row_pass<1>(Y, X, z, sp, grp, S, G, slopes, parent, child, len, depth, prior, SP, SS, W, SG, what, E);
    case 2: return row_pass<2>(Y, X, z, sp, grp, S, G, slopes, parent, child, len, depth, prior, SP, SS, W, SG, what, E);
    case 3: return row_pass<3>(Y, X, z, sp, grp, S, G, slopes, parent, child, len, depth, prior, SP, SS, W, SG, what, E);
    case 4: return row_pass<4>(Y, X, z, sp, grp, S, G, slopes, parent, child, len, depth, prior, SP, SS, W, SG, what, E);
    case 5: return row_pass<5>(Y, X, z, sp, grp, S, G, slopes, parent, child, len, depth, prior, SP, SS, W, SG, what, E);
    case 6: return row_pass<6>(Y, X, z, sp, grp, S, G, slopes, parent, child, len, depth, prior, SP, SS, W, SG, what, E);
    case 8: return row_pass<8>(Y, X, z, sp, grp, S, G, slopes, parent, child, len, depth, prior, SP, SS, W, SG, what, E);
    default: return row_pass<Eigen::Dynamic>(Y, X, z, sp, grp, S, G, slopes, parent, child, len, depth, prior, SP, SS, W, SG, what, E);
  }
}
