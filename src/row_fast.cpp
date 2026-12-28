// [[Rcpp::depends(RcppEigen)]]
#define EIGEN_DONT_PARALLELIZE
#include <atomic>
#include <thread>
#include <RcppEigen.h>
#include <vector>
#include <map>
#include <cmath>
using Eigen::MatrixXd;
using Eigen::VectorXd;

// A faster pass for the model of src/row_model.cpp: the same likelihood and the same
// scores, to rounding. What differs:
//   1. everything that does not depend on the covariances is made once per table
//      (RowPlan): patterns of gaps, sums of x, y, z over the rows of one species
//      with one pattern (and group), crossproducts of [X, y] per pattern; all
//      work space is kept, so a pass allocates nothing that grows with the table;
//   2. a tip and the edge above it are one step (covariance len SP / d^2 + SS),
//      so 2S - 1 small inverses instead of 3S - 1, up and down;
//   3. only one triangle of the crossproduct is updated; one log per step;
//   4. the scores of W by sums per pattern, without a matrix made per row;
//   5. parameters to matrices and scores back, and the coordinates of the draws, in C++.
// what = 2 (one draw) is not here: the present function is kept for it.

namespace {
struct RowPlan {
  int n, K, p, S, G, D, q, nb, E, N, np, ng, root; bool slopes;
  std::vector<long> code; std::vector<int> pat; std::vector<double> pn;          // patterns
  std::vector<double> X, Y0, z; std::vector<int> sp, grp;                       // rows
  std::vector<double> Sxx, Sxy, Syy;                                            // per pattern
  std::vector<int> gsp, gpat, ggrp, rowg; std::vector<double> gn, gz, gzz, gx, gzx, gy, gzy;  // sums of rows
  std::vector<int> parent, child, tipedge; std::vector<double> len, depth, prior;
  // work space
  std::vector<double> wi, ldw, L, H, V, P, M, Ch, mC, mF, tC, tF, xm, vv, Uw, UB, uv, um, Ec, gr, sw, res;
};

template<int DD> struct Types {
  enum { Max = DD == Eigen::Dynamic ? 24 : DD };
  typedef Eigen::Matrix<double, DD, DD, 0, Max, Max> Small;
  typedef Eigen::Matrix<double, DD, 1, 0, Max, 1> Vec;
};
// (I + T P)^-1 and (I + T P)^-1 T; returns |det(I + T P)|
template<class Small> static inline double message(const Small& T, const Small& P, Small& C, Small& F) {
  const int D = P.rows();
  Small A = Small::Identity(D, D); A.noalias() += T * P;
  Eigen::PartialPivLU<Small> lu(A);
  F = lu.inverse(); C.noalias() = F * T; C = (0.5 * (C + C.transpose())).eval();
  if (D > 8) { double s = 0; for (int i = 0; i < D; ++i) s += std::log(std::fabs(lu.matrixLU()(i, i))); return std::exp(s); }
  double det = 1; for (int i = 0; i < D; ++i) det *= lu.matrixLU()(i, i);
  return std::fabs(det);
}
static MatrixXd root_of(const MatrixXd& S) {
  if (!S.rows()) return S;
  Eigen::SelfAdjointEigenSolver<MatrixXd> e(S);
  return e.eigenvectors() * e.eigenvalues().cwiseMax(0.0).cwiseSqrt().asDiagonal();
}
struct Out { double ll; VectorXd b; MatrixXd Vb, gP, gS, gW, gG; bool ok; };

template<int DD> static void pass(RowPlan& pl, const double* SPp, const double* SSp, const double* Wp,
                                  const MatrixXd& SG, int what, Out& out) {
  typedef typename Types<DD>::Small Small; typedef typename Types<DD>::Vec Vec;
  typedef Eigen::Map<Vec> VM; typedef Eigen::Map<const Vec> CVM; typedef Eigen::Map<Small> SM;
  const int K = pl.K, p = pl.p, S = pl.S, G = pl.G, D = pl.D, q = pl.q, nb = pl.nb, m = q - 1, E = pl.E, np = pl.np;
  const bool slopes = pl.slopes; const int DD2 = D * D, Dq = D * q;
  out.ll = R_NegInf; out.ok = false;
  // inverse of W on the measured traits, one per pattern
  double* wi = pl.wi.data(); std::fill(pl.wi.begin(), pl.wi.end(), 0.0); double ld = 0;
  typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 0, 24, 24> KK;
  for (int c = 0; c < np; ++c) {
    int o[24], mo = 0; for (int k = 0; k < K; ++k) if (pl.code[c] >> k & 1L) o[mo++] = k;
    KK A(mo, mo); for (int i = 0; i < mo; ++i) for (int j = 0; j < mo; ++j) A(i, j) = Wp[o[i] + K * o[j]];
    Eigen::LLT<KK> l(A); if (l.info() != Eigen::Success) return;
    KK I = l.solve(KK::Identity(mo, mo));
    for (int i = 0; i < mo; ++i) for (int j = 0; j < mo; ++j) wi[c * K * K + o[i] + K * o[j]] = I(i, j);
    double s = 0; for (int i = 0; i < mo; ++i) s += std::log(l.matrixLLT()(i, i));
    pl.ldw[c] = 2 * s; ld += pl.pn[c] * 2 * s;
  }
  // information of every species, and the crossproduct of [X, G, y] (one triangle: row >= column)
  double* L = pl.L.data(); double* H = pl.H.data(); double* V = pl.V.data();
  std::fill(pl.L.begin(), pl.L.end(), 0.0); std::fill(pl.H.begin(), pl.H.end(), 0.0); std::fill(pl.V.begin(), pl.V.end(), 0.0);
  for (int c = 0; c < np; ++c) {
    const double* w = wi + c * K * K; const double* sxx = &pl.Sxx[c * p * p]; const double* sxy = &pl.Sxy[c * p * K]; const double* syy = &pl.Syy[c * K * K];
    for (int k = 0; k < K; ++k) for (int l = 0; l < K; ++l) {
      const double g = w[k + K * l]; if (g == 0) continue;
      V[m + q * m] += g * syy[k + K * l];
      for (int a = 0; a < p; ++a) {
        V[m + q * (k * p + a)] += g * sxy[a + p * l];
        for (int b = 0; b < p; ++b) V[k * p + a + q * (l * p + b)] += g * sxx[a + p * b];
      }
    }
  }
  for (int j = 0; j < pl.ng; ++j) {
    const int i = pl.gsp[j], c = pl.gpat[j], gg = G ? pl.ggrp[j] : 0; const double* w = wi + c * K * K;
    const double nn = pl.gn[j], sz = pl.gz[j], szz = pl.gzz[j];
    const double* gx = &pl.gx[j * p]; const double* gzx = &pl.gzx[j * p]; const double* gy = &pl.gy[j * K]; const double* gzy = &pl.gzy[j * K];
    double* Li = L + i * DD2; double* h = H + i * Dq;
    for (int k = 0; k < K; ++k) {
      if (!(pl.code[c] >> k & 1L)) continue;
      double wy = 0, wzy = 0;
      for (int l = 0; l < K; ++l) { wy += w[k + K * l] * gy[l]; wzy += w[k + K * l] * gzy[l]; }
      h[k + D * m] += wy; if (slopes) h[K + k + D * m] += wzy;
      if (G) V[m + q * (nb + k * G + gg)] += wy;
      for (int l = 0; l < K; ++l) {
        const double g = w[k + K * l]; if (g == 0) continue;
        Li[k + D * l] += g * nn;
        if (slopes) { Li[K + k + D * l] += g * sz; Li[k + D * (K + l)] += g * sz; Li[K + k + D * (K + l)] += g * szz; }
        for (int a = 0; a < p; ++a) { h[k + D * (l * p + a)] += g * gx[a]; if (slopes) h[K + k + D * (l * p + a)] += g * gzx[a]; }
        if (G) {
          const int c2 = nb + l * G + gg;
          h[k + D * c2] += g * nn; if (slopes) h[K + k + D * c2] += g * sz;
          V[nb + k * G + gg + q * c2] += g * nn;
          for (int a = 0; a < p; ++a) V[c2 + q * (k * p + a)] += g * gx[a];
        }
      }
    }
  }
  for (int k = 0; k < K; ++k) for (int a = 0; a < p; ++a) V[(k * p + a) * (q + 1)] += pl.prior[a];
  // up the tree; a tip and the edge above it in one step
  Small SP = Eigen::Map<const Small>(SPp, D, D), SS = Eigen::Map<const Small>(SSp, D, D), C, F, T, tmp;
  double* P = pl.P.data(); double* M = pl.M.data(); double* Ch = pl.Ch.data();
  std::fill(pl.P.begin(), pl.P.end(), 0.0); std::fill(pl.M.begin(), pl.M.end(), 0.0);
  double det = 1;
  #define DET(x) { const double d1 = (x); if (D > 8) ld += std::log(d1); else { det *= d1; if (!(det > 1e-100 && det < 1e100)) { ld += std::log(det); det = 1; } } }
  for (int i = 0; i < S; ++i) {
    const int e = pl.tipedge[i], a = pl.parent[e] - 1 - S; const double d = pl.depth[i];
    SM Li(L + i * DD2, D, D); const double* h = H + i * Dq;
    T = SP * (pl.len[e] / (d * d)) + SS;
    DET(message<Small>(T, Li, C, F));
    for (int j = 0; j < q; ++j) VM(Ch + D * j, D).noalias() = C * CVM(h + D * j, D);
    for (int b = 0; b < q; ++b) { CVM cb(Ch + D * b, D); double* v = V + q * b; for (int r = b; r < q; ++r) v[r] -= CVM(h + D * r, D).dot(cb); }
    tmp.noalias() = Li * C; SM Pa(P + a * DD2, D, D); Pa += (Li - tmp * Li) / (d * d);
    double* Ma = M + a * Dq;
    for (int j = 0; j < q; ++j) VM(Ma + D * j, D) += (CVM(h + D * j, D) - Li * CVM(Ch + D * j, D)) / d;
    if (what) { SM(pl.tC.data() + i * DD2, D, D) = C; SM(pl.tF.data() + i * DD2, D, D) = F; }
  }
  for (int e = E - 1; e >= 0; --e) {
    const int c = pl.child[e] - 1 - S; if (c < 0) continue; const int a = pl.parent[e] - 1 - S;
    SM Pc(P + c * DD2, D, D); const double* h = M + c * Dq;
    T = pl.len[e] * SP;
    DET(message<Small>(T, Pc, C, F));
    for (int j = 0; j < q; ++j) VM(Ch + D * j, D).noalias() = C * CVM(h + D * j, D);
    for (int b = 0; b < q; ++b) { CVM cb(Ch + D * b, D); double* v = V + q * b; for (int r = b; r < q; ++r) v[r] -= CVM(h + D * r, D).dot(cb); }
    tmp.noalias() = Pc * C; SM Pa(P + a * DD2, D, D); Pa += Pc - tmp * Pc;
    double* Ma = M + a * Dq;
    for (int j = 0; j < q; ++j) VM(Ma + D * j, D) += CVM(h + D * j, D) - Pc * CVM(Ch + D * j, D);
    if (what) { SM(pl.mC.data() + e * DD2, D, D) = C; SM(pl.mF.data() + e * DD2, D, D) = F; }
  }
  ld += std::log(det);
  // fixed and group effects: (beta, c) = B t with t of flat and unit precision
  for (int c = 0; c < q; ++c) for (int r = c + 1; r < q; ++r) V[c + q * r] = V[r + q * c];
  Eigen::Map<MatrixXd> Vm(V, q, q);
  const MatrixXd rg = G ? root_of(SG) : MatrixXd(); MatrixXd B;
  if (G) { B = MatrixXd::Identity(m, m);
    for (int k = 0; k < K; ++k) for (int l = 0; l < K; ++l) for (int g = 0; g < G; ++g) B(nb + k * G + g, nb + l * G + g) = rg(k, l); }
  const auto V0 = Vm.topLeftCorner(m, m); const auto vy = Vm.col(m).head(m);
  MatrixXd A = G ? MatrixXd(B.transpose() * V0 * B) : MatrixXd(V0);
  for (int i = nb; i < m; ++i) A(i, i) += 1;
  Eigen::LLT<MatrixXd> l(A);
  if (l.info() != Eigen::Success) return;
  VectorXd b;
  if (G) { const VectorXd t = l.solve(B.transpose() * vy); b = B * t; } else b = l.solve(vy);
  out.b = b; out.ok = true;
  out.ll = -0.5 * (ld + 2 * l.matrixLLT().diagonal().array().log().sum() + Vm(m, m) - b.dot(vy));
  if (!what) return;
  // Lb Lb' = variance of the effects. Row i of BL is zero before column i (i < nb) or nb.
  MatrixXd BL = l.matrixU().solve(MatrixXd::Identity(m, m)); if (G) BL = (B * BL).eval();
  const double* bl = BL.data();
  double* sw = pl.sw.data(); for (int j = 0; j < m; ++j) sw[j] = -b(j); sw[m] = 1;
  // down the tree
  Small gP = Small::Zero(D, D), gS = Small::Zero(D, D), Gm, v;
  double* xm = pl.xm.data(); double* vv = pl.vv.data(); double* s = Ch;
  std::fill(xm + pl.root * Dq, xm + (pl.root + 1) * Dq, 0.0); std::fill(vv + pl.root * DD2, vv + (pl.root + 1) * DD2, 0.0);
  // 0.5 (a a' + g g' + P v P - P) with a = s w and g = s[, 1:m] BL
  auto score = [&](const Small& Pn, const Small& vn) {
    Vec a = Vec::Zero(D), gj(D); for (int j = 0; j < q; ++j) a += sw[j] * CVM(s + D * j, D);
    Gm.noalias() = a * a.transpose();
    for (int j = 0; j < m; ++j) {
      gj.setZero(); const double* col = bl + m * j; const int top = (j < nb) ? j + 1 : m;
      for (int i = 0; i < top; ++i) gj += col[i] * CVM(s + D * i, D);
      Gm.noalias() += gj * gj.transpose();
    }
    tmp.noalias() = Pn * vn; Gm.noalias() += tmp * Pn; Gm -= Pn; Gm *= 0.5;
  };
  for (int e = 0; e < E; ++e) {
    const int c = pl.child[e] - 1 - S; if (c < 0) continue; const int a = pl.parent[e] - 1 - S;
    SM Ce(pl.mC.data() + e * DD2, D, D), Fe(pl.mF.data() + e * DD2, D, D), Pc(P + c * DD2, D, D);
    const double* h = M + c * Dq; const double* xa = xm + a * Dq; double* xc = xm + c * Dq;
    for (int j = 0; j < q; ++j) {
      VM x(xc + D * j, D); x.noalias() = Fe * CVM(xa + D * j, D); x.noalias() += Ce * CVM(h + D * j, D);
      VM(s + D * j, D) = CVM(h + D * j, D) - Pc * x;
    }
    tmp.noalias() = Fe * SM(vv + a * DD2, D, D); v.noalias() = tmp * Fe.transpose(); v += Ce; SM(vv + c * DD2, D, D) = v;
    score(Pc, v); gP += pl.len[e] * Gm;
  }
  double* Uw = pl.Uw.data(); double* UB = pl.UB.data(); double* uv = pl.uv.data(); double* um = pl.um.data(); const int Dm = D * m;
  Vec x(D);
  for (int i = 0; i < S; ++i) {
    const int e = pl.tipedge[i], a = pl.parent[e] - 1 - S; const double d = pl.depth[i];
    SM Ce(pl.tC.data() + i * DD2, D, D), Fe(pl.tF.data() + i * DD2, D, D), Li(L + i * DD2, D, D);
    const double* h = H + i * Dq; const double* xa = xm + a * Dq; double* ui = um + i * Dq;
    VM uw(Uw + i * D, D); uw.setZero();
    for (int j = 0; j < q; ++j) {
      x.noalias() = Fe * CVM(xa + D * j, D); x /= d; x.noalias() += Ce * CVM(h + D * j, D);
      VM(s + D * j, D) = CVM(h + D * j, D) - Li * x; VM(ui + D * j, D) = x; uw += sw[j] * x;
    }
    double* ub = UB + i * Dm;
    for (int j = 0; j < m; ++j) {
      VM gj(ub + D * j, D); gj.setZero(); const double* col = bl + m * j; const int top = (j < nb) ? j + 1 : m;
      for (int r = 0; r < top; ++r) gj += col[r] * CVM(ui + D * r, D);
    }
    tmp.noalias() = Fe * SM(vv + a * DD2, D, D); v.noalias() = tmp * Fe.transpose(); v /= d * d; v += Ce; SM(uv + i * DD2, D, D) = v;
    score(Li, v); gS += Gm; gP += (pl.len[e] / (d * d)) * Gm;
  }
  // scores of W: for every pattern the sum over its rows of E[e e'], e the rest of the row
  double* Ec = pl.Ec.data(); std::fill(pl.Ec.begin(), pl.Ec.end(), 0.0); double* gr = pl.gr.data();
  const int KK2 = K * K;
  for (int j = 0; j < pl.ng; ++j) {                       // variance of the species values
    const int i = pl.gsp[j]; double* e = Ec + pl.gpat[j] * KK2; const double* u = uv + i * DD2;
    const double nn = pl.gn[j], sz = pl.gz[j], szz = pl.gzz[j];
    for (int l = 0; l < K; ++l) for (int k = 0; k < K; ++k) {
      double t = nn * u[k + D * l];
      if (slopes) t += sz * (u[K + k + D * l] + u[k + D * (K + l)]) + szz * u[K + k + D * (K + l)];
      e[k + K * l] += t;
    }
  }
  double av[24];
  for (int r = 0; r < pl.n; ++r) {
    const int i = pl.sp[r]; const double* xr = &pl.X[r * p]; const double* yr = &pl.Y0[r * K]; const double zr = pl.z[r];
    const double* uw = Uw + i * D; const double* ub = UB + i * Dm; double* e = Ec + pl.pat[r] * KK2;
    const int gg = G ? pl.grp[r] : 0;
    for (int k = 0; k < K; ++k) {
      double a = yr[k] - uw[k]; if (slopes) a -= zr * uw[K + k];
      for (int c = 0; c < p; ++c) a -= xr[c] * b(k * p + c);
      if (G) a -= b(nb + k * G + gg);
      av[k] = a; pl.res[r * K + k] = a;
      double* g = gr + k * m;
      if (slopes) for (int j = 0; j < m; ++j) g[j] = -ub[k + D * j] - zr * ub[K + k + D * j];
      else for (int j = 0; j < m; ++j) g[j] = -ub[k + D * j];
      for (int c = 0; c < p; ++c) { const int row = k * p + c; const double xc = xr[c]; for (int j = row; j < m; ++j) g[j] += xc * bl[row + m * j]; }
      if (G) { const int row = nb + k * G + gg; for (int j = nb; j < m; ++j) g[j] += bl[row + m * j]; }
    }
    for (int l = 0; l < K; ++l) for (int k = l; k < K; ++k) {
      double t = av[k] * av[l]; const double* g1 = gr + k * m; const double* g2 = gr + l * m;
      for (int j = 0; j < m; ++j) t += g1[j] * g2[j];
      e[k + K * l] += t; if (k != l) e[l + K * k] += t;
    }
  }
  MatrixXd gW = MatrixXd::Zero(K, K);
  for (int c = 0; c < np; ++c) {
    Eigen::Map<const MatrixXd> w(wi + c * KK2, K, K), e(Ec + c * KK2, K, K);
    gW.noalias() += 0.5 * (w * e * w - pl.pn[c] * w);
  }
  MatrixXd gG = MatrixXd::Zero(K, K);
  if (G) { const VectorXd sg = vy - V0 * b; const MatrixXd Q = V0 * BL, R = Q * Q.transpose() - MatrixXd(V0);
    for (int k = 0; k < K; ++k) for (int j = 0; j < K; ++j) for (int g = 0; g < G; ++g) {
      const int a = nb + k * G + g, c = nb + j * G + g; gG(k, j) += 0.5 * (sg(a) * sg(c) + R(a, c)); } }
  out.gP = gP; out.gS = gS; out.gW = gW; out.gG = gG;
  if (what == 1) out.Vb = BL * BL.transpose();
}

static void run(RowPlan& pl, const double* SP, const double* SS, const double* W, const MatrixXd& SG, int what, Out& out) {
  switch (pl.D) {
    case 1: pass<1>(pl, SP, SS, W, SG, what, out); break;
    case 2: pass<2>(pl, SP, SS, W, SG, what, out); break;
    case 3: pass<3>(pl, SP, SS, W, SG, what, out); break;
    case 4: pass<4>(pl, SP, SS, W, SG, what, out); break;
    case 5: pass<5>(pl, SP, SS, W, SG, what, out); break;
    case 6: pass<6>(pl, SP, SS, W, SG, what, out); break;
    case 8: pass<8>(pl, SP, SS, W, SG, what, out); break;
    default: pass<Eigen::Dynamic>(pl, SP, SS, W, SG, what, out);
  }
}

}  // namespace

// Arguments as row_model_cpp(), without the covariances. Made once per table.
// [[Rcpp::export]]
SEXP row_plan_cpp(const Eigen::Map<Eigen::MatrixXd> Y, const Eigen::Map<Eigen::MatrixXd> X,
                  const Eigen::Map<Eigen::VectorXd> z, const Rcpp::IntegerVector& sp,
                  const Rcpp::IntegerVector& grp, int S, int G, bool slopes,
                  const Rcpp::IntegerVector& parent, const Rcpp::IntegerVector& child,
                  const Eigen::Map<Eigen::VectorXd> len, const Eigen::Map<Eigen::VectorXd> depth,
                  const Eigen::Map<Eigen::VectorXd> prior) {
  RowPlan* q0 = new RowPlan; Rcpp::XPtr<RowPlan> ptr(q0, true); RowPlan& pl = *q0;
  const int n = Y.rows(), K = Y.cols(), p = X.cols(), D = slopes ? 2 * K : K, E = child.size(), N = E + 1;
  if (D > 24) Rcpp::stop("too many traits for this model");
  if (S < 2 || N - S < 1) Rcpp::stop("the tree needs two species or more");
  pl.n = n; pl.K = K; pl.p = p; pl.S = S; pl.G = G; pl.D = D; pl.slopes = slopes; pl.nb = K * p; pl.q = K * p + K * G + 1; pl.E = E; pl.N = N;
  const int q = pl.q, m = q - 1;
  pl.pat.resize(n); pl.X.resize(n * p); pl.Y0.resize(n * K); pl.z.assign(z.data(), z.data() + n); pl.sp.assign(sp.begin(), sp.end());
  if (G) pl.grp.assign(grp.begin(), grp.end());
  std::map<long, int> seen;
  for (int r = 0; r < n; ++r) {
    long c = 0; for (int k = 0; k < K; ++k) { const bool ok = std::isfinite(Y(r, k)); if (ok) c |= 1L << k; pl.Y0[r * K + k] = ok ? Y(r, k) : 0.0; }
    for (int a = 0; a < p; ++a) pl.X[r * p + a] = X(r, a);
    auto it = seen.find(c); if (it == seen.end()) { it = seen.insert(std::make_pair(c, (int) pl.code.size())).first; pl.code.push_back(c); }
    pl.pat[r] = it->second;
  }
  const int np = pl.np = pl.code.size();
  pl.pn.assign(np, 0.0); pl.Sxx.assign(np * p * p, 0.0); pl.Sxy.assign(np * p * K, 0.0); pl.Syy.assign(np * K * K, 0.0);
  std::map<std::vector<int>, int> key;
  for (int r = 0; r < n; ++r) {
    const int c = pl.pat[r]; const double* x = &pl.X[r * p]; const double* y = &pl.Y0[r * K]; pl.pn[c] += 1;
    for (int a = 0; a < p; ++a) { for (int b = 0; b < p; ++b) pl.Sxx[c * p * p + a + p * b] += x[a] * x[b];
      for (int l = 0; l < K; ++l) pl.Sxy[c * p * K + a + p * l] += x[a] * y[l]; }
    for (int k = 0; k < K; ++k) for (int l = 0; l < K; ++l) pl.Syy[c * K * K + k + K * l] += y[k] * y[l];
    std::vector<int> id(3); id[0] = pl.sp[r]; id[1] = c; id[2] = G ? pl.grp[r] : 0;
    auto it = key.find(id); int j;
    if (it == key.end()) { j = pl.gsp.size(); key[id] = j; pl.gsp.push_back(id[0]); pl.gpat.push_back(c); pl.ggrp.push_back(id[2]);
      pl.gn.push_back(0); pl.gz.push_back(0); pl.gzz.push_back(0);
      pl.gx.resize((j + 1) * p, 0.0); pl.gzx.resize((j + 1) * p, 0.0); pl.gy.resize((j + 1) * K, 0.0); pl.gzy.resize((j + 1) * K, 0.0);
    } else j = it->second;
    pl.rowg.push_back(j);
    const double zr = slopes ? pl.z[r] : 0.0;
    pl.gn[j] += 1; pl.gz[j] += zr; pl.gzz[j] += zr * zr;
    for (int a = 0; a < p; ++a) { pl.gx[j * p + a] += x[a]; pl.gzx[j * p + a] += zr * x[a]; }
    for (int k = 0; k < K; ++k) { pl.gy[j * K + k] += y[k]; pl.gzy[j * K + k] += zr * y[k]; }
  }
  pl.ng = pl.gsp.size();
  pl.parent.assign(parent.begin(), parent.end()); pl.child.assign(child.begin(), child.end());
  pl.len.assign(len.data(), len.data() + E); pl.depth.assign(depth.data(), depth.data() + S); pl.prior.assign(prior.data(), prior.data() + p);
  pl.tipedge.assign(S, -1); std::vector<char> isc(N, 0);
  for (int e = 0; e < E; ++e) { const int c = child[e] - 1; isc[c] = 1; if (c < S) pl.tipedge[c] = e; if (parent[e] - 1 < S) Rcpp::stop("a tip is a parent"); }
  for (int i = 0; i < S; ++i) if (pl.tipedge[i] < 0) Rcpp::stop("a tip without an edge");
  pl.root = -1; for (int v = S; v < N; ++v) if (!isc[v]) pl.root = v - S;
  if (pl.root < 0) Rcpp::stop("no root");
  const int I = N - S;
  pl.wi.resize(np * K * K); pl.ldw.resize(np); pl.L.resize(S * D * D); pl.H.resize(S * D * q); pl.V.resize(q * q);
  pl.P.resize(I * D * D); pl.M.resize(I * D * q); pl.Ch.resize(D * q); pl.mC.resize(E * D * D); pl.mF.resize(E * D * D);
  pl.tC.resize(S * D * D); pl.tF.resize(S * D * D); pl.xm.resize(I * D * q); pl.vv.resize(I * D * D);
  pl.Uw.resize(S * D); pl.UB.resize(S * D * m); pl.uv.resize(S * D * D); pl.um.resize(S * D * q); pl.Ec.resize(np * K * K); pl.gr.resize(K * m); pl.sw.resize(q); pl.res.resize(n * K);
  return ptr;
}

// As row_model_cpp() for what = 0 and 1 (what = 3: scores without species values).
// [[Rcpp::export]]
Rcpp::List row_fast_cpp(SEXP plan, const Eigen::Map<Eigen::MatrixXd> SP, const Eigen::Map<Eigen::MatrixXd> SS,
                        const Eigen::Map<Eigen::MatrixXd> W, const Eigen::Map<Eigen::MatrixXd> SG, int what) {
  Rcpp::XPtr<RowPlan> ptr(plan); RowPlan& pl = *ptr; Out o; Rcpp::checkUserInterrupt();
  run(pl, SP.data(), SS.data(), W.data(), MatrixXd(SG), what, o);
  if (!o.ok) return Rcpp::List::create(Rcpp::_["ll"] = R_NegInf);
  if (!what) return Rcpp::List::create(Rcpp::_["ll"] = o.ll, Rcpp::_["b"] = o.b);
  const int D = pl.D, q = pl.q, S = pl.S;
  if (what == 3) return Rcpp::List::create(Rcpp::_["ll"] = o.ll, Rcpp::_["b"] = o.b, Rcpp::_["gP"] = o.gP, Rcpp::_["gS"] = o.gS, Rcpp::_["gW"] = o.gW, Rcpp::_["gG"] = o.gG);
  return Rcpp::List::create(Rcpp::_["ll"] = o.ll, Rcpp::_["b"] = o.b, Rcpp::_["Vb"] = o.Vb,
    Rcpp::_["gP"] = o.gP, Rcpp::_["gS"] = o.gS, Rcpp::_["gW"] = o.gW, Rcpp::_["gG"] = o.gG,
    Rcpp::_["u"] = MatrixXd(Eigen::Map<MatrixXd>(pl.um.data(), D, q * S)), Rcpp::_["uv"] = MatrixXd(Eigen::Map<MatrixXd>(pl.uv.data(), D * D, S)));
}

namespace {
// Parameters of .rm_par(): for each matrix its SDs, then partial correlations on the Fisher scale.
struct Part { int n; std::vector<double> s, r, L, R; };
static void parts(const double* th, int n, Part& o) {
  o.n = n; const int nz = n * (n - 1) / 2; o.s.assign(th, th + n); o.r.resize(nz); o.L.assign(n * n, 0.0); o.R.assign(n * n, 0.0);
  for (int i = 0; i < nz; ++i) o.r[i] = std::tanh(th[n + i]);
  int at = 0; if (n) o.L[0] = 1;
  for (int a = 1; a < n; ++a) { double left = 1;
    for (int b = 0; b < a; ++b) { o.L[a + n * b] = o.r[at] * std::sqrt(left); left *= 1 - o.r[at] * o.r[at]; ++at; }
    o.L[a + n * a] = std::sqrt(left); }
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) { double t = 0; for (int k = 0; k < n; ++k) t += o.L[i + n * k] * o.L[j + n * k]; o.R[i + n * j] = t; }
}
static void back(const Part& o, const double* g, double* out) {
  const int n = o.n; std::vector<double> gL(n * n, 0.0);
  for (int i = 0; i < n; ++i) { double t = 0; for (int j = 0; j < n; ++j) t += g[i + n * j] * o.R[i + n * j] * o.s[j]; out[i] = 2 * t; }
  for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) { double t = 0; for (int k = 0; k < n; ++k) t += g[i + n * k] * o.s[i] * o.s[k] * o.L[k + n * j]; gL[i + n * j] = 2 * t; }
  int at = 0;
  for (int a = 1; a < n; ++a) { double left = 1;
    for (int b = 0; b < a; ++b) { const double r = o.r[at]; double t = 0;
      for (int c = b + 1; c <= a; ++c) t += gL[a + n * c] * o.L[a + n * c];
      out[n + at] = gL[a + n * b] * std::sqrt(left) * (1 - r * r) - r * t; left *= 1 - r * r; ++at; } }
}
struct Mats { Part pt[4]; int at[4], len; MatrixXd S[4]; };
static void mats(const RowPlan& pl, const double* th, const int* dims, Mats& x) {
  int from = 0;
  for (int i = 0; i < 4; ++i) { const int n = dims[i]; x.at[i] = from; parts(th + from, n, x.pt[i]); from += n * (n + 1) / 2;
    x.S[i].resize(n, n); for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) x.S[i](a, b) = x.pt[i].R[a + n * b] * x.pt[i].s[a] * x.pt[i].s[b]; }
  if (!dims[1]) x.S[1] = MatrixXd::Zero(pl.D, pl.D);
  x.len = from;
}
static double theta(RowPlan& pl, const Mats& x, const int* dims, bool score, double* g) {
  const Part* pt = x.pt; const int* at = x.at; const MatrixXd* S = x.S; const int from = x.len;
  Out o; run(pl, S[0].data(), S[1].data(), S[2].data(), S[3], score ? 3 : 0, o);
  if (!o.ok || !std::isfinite(o.ll)) { if (score) std::fill(g, g + from, 0.0); return R_NegInf; }
  if (score) { const MatrixXd* G4[4] = { &o.gP, &o.gS, &o.gW, &o.gG };
    for (int i = 0; i < 4; ++i) if (dims[i]) back(pt[i], G4[i]->data(), g + at[i]); }
  return o.ll;
}
static double theta(RowPlan& pl, const double* th, const int* dims, bool score, double* g) {
  Mats x; mats(pl, th, dims, x); return theta(pl, x, dims, score, g);
}
}  // namespace

// log-likelihood (and scores) at a parameter vector: .rm_score() without the R parts
// [[Rcpp::export]]
Rcpp::List row_theta_cpp(SEXP plan, const Rcpp::NumericVector& th, const Rcpp::IntegerVector& dims, bool score) {
  Rcpp::XPtr<RowPlan> ptr(plan); Rcpp::NumericVector g(score ? th.size() : 0); Rcpp::checkUserInterrupt();
  const double ll = theta(*ptr, th.begin(), dims.begin(), score, g.begin());
  return Rcpp::List::create(Rcpp::_["ll"] = ll, Rcpp::_["g"] = g);
}
// log-likelihood at every column of TH
// [[Rcpp::export]]
Rcpp::NumericVector row_many_cpp(SEXP plan, const Rcpp::NumericMatrix& TH, const Rcpp::IntegerVector& dims) {
  Rcpp::XPtr<RowPlan> ptr(plan); Rcpp::NumericVector out(TH.ncol());
  for (int j = 0; j < TH.ncol(); ++j) { if (j % 64 == 0) Rcpp::checkUserInterrupt(); out[j] = theta(*ptr, &TH(0, j), dims.begin(), false, 0); }
  return out;
}

namespace {
// The coordinates of .rm_coord(), in which the prior of the draws is N(0, I). s0: SD of the prior of
// each parameter; A, B: the tree SDs and the SDs paired with them; one: the other SDs (all from 1).
struct Coord {
  const double *s0, *held; const int *A, *B, *one, *hold; int nA, n1, nh; std::vector<double> r, s, co, hf;
  Coord(const Rcpp::NumericVector& s0_, const Rcpp::IntegerVector& A_, const Rcpp::IntegerVector& B_, const Rcpp::IntegerVector& one_,
        const Rcpp::IntegerVector& hold_, const Rcpp::NumericVector& held_)
    : s0(s0_.begin()), held(held_.begin()), A(A_.begin()), B(B_.begin()), one(one_.begin()), hold(hold_.begin()),
      nA(A_.size()), n1(one_.size()), nh(hold_.size()), r(nA), s(nA), co(nA), hf(n1) {}
  void to_par(const double* v, double* x, int n) {
    std::copy(v, v + n, x);
    for (int i = 0; i < nA; ++i) { const int a = A[i] - 1, b = B[i] - 1;
      r[i] = std::sqrt(-2 * R::pnorm(-v[a], 0, 1, 1, 1)); s[i] = std::sin(M_PI / 2 * R::pnorm(v[b], 0, 1, 1, 0)); co[i] = std::sin(M_PI / 2 * R::pnorm(-v[b], 0, 1, 1, 0));
      x[a] = s0[a] * r[i] * s[i]; x[b] = s0[b] * r[i] * co[i]; }
    for (int i = 0; i < n1; ++i) { const int j = one[i] - 1; hf[i] = -R::qnorm(R::pnorm(-v[j], 0, 1, 1, 1) - M_LN2, 0, 1, 1, 1); x[j] = s0[j] * hf[i]; }
    for (int i = 0; i < nh; ++i) x[hold[i] - 1] = held[i];
  }
  // scores of the parameters -> scores of the coordinates, at the point of the last to_par()
  void score(const double* v, const double* g, double* h, int n) const {
    std::copy(g, g + n, h);
    for (int i = 0; i < nA; ++i) { const int a = A[i] - 1, b = B[i] - 1; const double gA = g[a] * s0[a], gB = g[b] * s0[b];
      h[a] = (gA * s[i] + gB * co[i]) * std::exp(R::dnorm(v[a], 0, 1, 1) - R::pnorm(-v[a], 0, 1, 1, 1)) / r[i];
      h[b] = r[i] * (gA * co[i] - gB * s[i]) * M_PI / 2 * R::dnorm(v[b], 0, 1, 0); }
    for (int i = 0; i < n1; ++i) { const int j = one[i] - 1;
      h[j] = g[j] * s0[j] * std::exp(R::dnorm(v[j], 0, 1, 1) - R::dnorm(hf[i], 0, 1, 1) - M_LN2); }
    for (int i = 0; i < nh; ++i) h[hold[i] - 1] = 0;
  }
};
// (the rest of the row of a trait, given the other traits, must have an SD above 1/10,000 of the trait)
static bool rows_apart(const MatrixXd& W, const double* sdy) {
  const int K = W.rows(); MatrixXd Ws(K, K); for (int a = 0; a < K; ++a) for (int b = 0; b < K; ++b) Ws(a, b) = W(a, b) / (sdy[a] * sdy[b]);
  Eigen::FullPivLU<MatrixXd> lu(Ws); if (!lu.isInvertible()) return false;
  const MatrixXd Wi = lu.inverse(); for (int a = 0; a < K; ++a) if (!(1 / Wi(a, a) > 1e-8)) return false;
  return true;
}
// The log target of the draws at v, and its slope h (no R objects). x, g: work space.
static double target(RowPlan& pl, Coord& c, const int* dims, const double* sdy, const double* v, int n, double* h, std::vector<double>& x, std::vector<double>& g) {
  double vv = 0; for (int i = 0; i < n; ++i) { if (!std::isfinite(v[i]) || std::fabs(v[i]) > 30) return R_NegInf; vv += v[i] * v[i]; }
  c.to_par(v, x.data(), n); Mats m; mats(pl, x.data(), dims, m); if (!rows_apart(m.S[2], sdy)) return R_NegInf;
  const double ll = theta(pl, m, dims, h != nullptr, g.data()); if (!std::isfinite(ll)) return R_NegInf;
  if (h) { c.score(v, g.data(), h, n); for (int i = 0; i < n; ++i) h[i] -= v[i]; }
  return ll - vv / 2;
}
// Slopes of covariates that are drawn along with the covariances instead of being integrated out. The plan
// then has the intercepts only, and every point changes its data to y - X b: the cost of a point no longer
// grows with the square of the number of slopes. Summed over the slopes the target is the same.
struct Extra {
  int c, nb; const double *Y, *X, *prior, *bh, *Lb;     // Y: rows x traits (NA: gap); X: rows x c; b: c values for every trait
  void data(RowPlan& pl, const double* b) const {
    const int n = pl.n, K = pl.K, p = pl.p;
    std::fill(pl.Sxy.begin(), pl.Sxy.end(), 0.0); std::fill(pl.Syy.begin(), pl.Syy.end(), 0.0);
    std::fill(pl.gy.begin(), pl.gy.end(), 0.0); std::fill(pl.gzy.begin(), pl.gzy.end(), 0.0);
    for (int r = 0; r < n; ++r) {
      const int pt = pl.pat[r], j = pl.rowg[r]; const double* x = &pl.X[r * p]; double* y = &pl.Y0[r * K]; const double zr = pl.slopes ? pl.z[r] : 0.0;
      for (int k = 0; k < K; ++k) { double e = 0; if (pl.code[pt] >> k & 1L) { e = Y[r + (size_t) n * k]; for (int a = 0; a < c; ++a) e -= X[r + (size_t) n * a] * b[k * c + a]; } y[k] = e; }
      double* xy = &pl.Sxy[pt * p * K]; double* yy = &pl.Syy[pt * K * K];
      for (int l = 0; l < K; ++l) { for (int a = 0; a < p; ++a) xy[a + p * l] += x[a] * y[l]; for (int k = 0; k < K; ++k) yy[k + K * l] += y[k] * y[l]; }
      for (int k = 0; k < K; ++k) { pl.gy[j * K + k] += y[k]; pl.gzy[j * K + k] += zr * y[k]; }
    }
  }
  // log prior of b, and the scores of b after a pass with scores
  double finish(const RowPlan& pl, const double* b, double* g) const {
    const int n = pl.n, K = pl.K; double lp = 0;
    for (int k = 0; k < K; ++k) for (int a = 0; a < c; ++a) { g[k * c + a] = -prior[a] * b[k * c + a]; lp -= prior[a] * b[k * c + a] * b[k * c + a] / 2; }
    for (int r = 0; r < n; ++r) { const double* w = &pl.wi[pl.pat[r] * K * K]; const double* e = &pl.res[r * K];
      for (int k = 0; k < K; ++k) { double t = 0; for (int l = 0; l < K; ++l) t += w[k + K * l] * e[l]; if (t != 0) for (int a = 0; a < c; ++a) g[k * c + a] += t * X[r + (size_t) n * a]; } }
    return lp;
  }
};
// Has the user asked to stop? Asked from R's own thread, without a jump out of the code around it.
static void ask(void*) { R_CheckUserInterrupt(); }
static bool stop_asked() { return R_ToplevelExec(ask, NULL) == FALSE; }
// job(i, plan, coordinates) for i = 0 .. N - 1 in up to `threads` threads, each with a copy of the plan
template<class F> static void share(int N, int threads, const RowPlan& pl, const Coord& c, F job) {
  std::atomic<int> next(0); std::atomic<bool> failed(false), halt(false);
  auto work = [&](bool first) { try { RowPlan own(pl); Coord co(c); for (int i; !failed && !halt && (i = next++) < N; ) {
      if (first && stop_asked()) { halt = true; break; }
      job(i, own, co); } } catch (...) { failed = true; } };
  std::vector<std::thread> t; for (int k = 1; k < std::min(threads, N); ++k) { try { t.emplace_back(work, false); } catch (...) { break; } }
  work(true); for (auto& k : t) k.join();
  if (halt) throw Rcpp::internal::InterruptedException();
  if (failed) Rcpp::stop("the draws ran out of memory");
}
}  // namespace

// The log target of the draws and its slope in the coordinates of .rm_coord(), where the
// prior is N(0, I): .rm_target() without its R parts.
// [[Rcpp::export]]
Rcpp::List row_target_cpp(SEXP plan, const Rcpp::NumericVector& v, const Rcpp::IntegerVector& dims,
                          const Rcpp::NumericVector& s0, const Rcpp::IntegerVector& A, const Rcpp::IntegerVector& B,
                          const Rcpp::IntegerVector& one, const Rcpp::NumericVector& sdy,
                          const Rcpp::IntegerVector& hold, const Rcpp::NumericVector& held, bool score) {
  Rcpp::XPtr<RowPlan> ptr(plan); const int n = v.size(); Rcpp::checkUserInterrupt();
  Coord c(s0, A, B, one, hold, held); std::vector<double> x(n), g(n); Rcpp::NumericVector h(score ? n : 0);
  const double lp = target(*ptr, c, dims.begin(), sdy.begin(), v.begin(), n, score ? h.begin() : nullptr, x, g);
  if (!std::isfinite(lp)) std::fill(h.begin(), h.end(), 0.0);
  return score ? Rcpp::List::create(Rcpp::_["lp"] = lp, Rcpp::_["g"] = h) : Rcpp::List::create(Rcpp::_["lp"] = lp);
}

// The same at every column of V, in up to `threads` threads
// [[Rcpp::export]]
Rcpp::List row_targets_cpp(SEXP plan, const Rcpp::NumericMatrix& V, const Rcpp::IntegerVector& dims,
                           const Rcpp::NumericVector& s0, const Rcpp::IntegerVector& A, const Rcpp::IntegerVector& B,
                           const Rcpp::IntegerVector& one, const Rcpp::NumericVector& sdy,
                           const Rcpp::IntegerVector& hold, const Rcpp::NumericVector& held, int threads) {
  Rcpp::XPtr<RowPlan> ptr(plan); const int n = V.nrow(), N = V.ncol(); Rcpp::checkUserInterrupt();
  Rcpp::NumericVector lp(N); Rcpp::NumericMatrix G(n, N); double *l = lp.begin(), *h = G.begin(); const double *v = V.begin(), *sd = sdy.begin(); const int* dm = dims.begin();
  share(N, threads, *ptr, Coord(s0, A, B, one, hold, held), [=](int i, RowPlan& pl, Coord& c) {
    std::vector<double> x(n), g(n); const size_t a = (size_t) n * i; l[i] = target(pl, c, dm, sd, v + a, n, h + a, x, g);
    if (!std::isfinite(l[i])) std::fill(h + a, h + a + n, 0.0); });
  return Rcpp::List::create(Rcpp::_["lp"] = lp, Rcpp::_["g"] = G);
}

// Exact steps from draws of N(m, C C'): each column of Z (standard normal) takes `turns` Hamiltonian
// steps on the target. The random numbers come from R, so the number of threads changes nothing:
// Y, X, prior, bh, Lb: slopes b = bh + Lb z drawn along (see Extra; bh of length 0: none), last in Z.
// Q: a momentum for every turn and draw; e, L: step size and number of steps; u: log of a uniform number.
// [[Rcpp::export]]
Rcpp::List row_walk_cpp(SEXP plan, const Rcpp::IntegerVector& dims,
                        const Rcpp::NumericVector& s0, const Rcpp::IntegerVector& A, const Rcpp::IntegerVector& B,
                        const Rcpp::IntegerVector& one, const Rcpp::NumericVector& sdy,
                        const Rcpp::IntegerVector& hold, const Rcpp::NumericVector& held,
                        const Eigen::Map<Eigen::VectorXd> m, const Eigen::Map<Eigen::MatrixXd> C, const Eigen::Map<Eigen::MatrixXd> Z,
                        const Rcpp::NumericVector& Q, const Rcpp::NumericMatrix& e, const Rcpp::IntegerMatrix& L, const Rcpp::NumericMatrix& u, int threads,
                        const Rcpp::NumericMatrix& Y, const Rcpp::NumericMatrix& X, const Rcpp::NumericVector& prior,
                        const Rcpp::NumericVector& bh, const Rcpp::NumericMatrix& Lb) {
  Rcpp::XPtr<RowPlan> ptr(plan); const int all = Z.rows(), n = m.size(), N = Z.cols(), turns = e.nrow(); Rcpp::checkUserInterrupt();
  Rcpp::NumericMatrix V(n, N); Rcpp::IntegerVector yes(N); double* out = V.begin(); int* ny = yes.begin();
  const double *q0 = Q.begin(), *ep = e.begin(), *up = u.begin(), *sd = sdy.begin(); const int *Lp = L.begin(), *dm = dims.begin();
  const int nb = bh.size(); if (all != n + nb) Rcpp::stop("sizes do not match");
  const Extra ex = { (int) X.ncol(), nb, Y.begin(), X.begin(), prior.begin(), bh.begin(), Lb.begin() };
  const Eigen::Map<const VectorXd> bm(ex.bh, nb); const Eigen::Map<const MatrixXd> bL(ex.Lb, nb, nb);
  share(N, threads, *ptr, Coord(s0, A, B, one, hold, held), [&](int i, RowPlan& pl, Coord& c) {
    std::vector<double> wx(n), wg(n); VectorXd v(n), h(n), b(nb), hb(nb);
    auto at = [&](const VectorXd& z, VectorXd& g) {
      v.noalias() = m + C * z.head(n); if (nb) { b.noalias() = bm + bL * z.tail(nb); ex.data(pl, b.data()); }
      double lp = target(pl, c, dm, sd, v.data(), n, h.data(), wx, wg); if (!std::isfinite(lp)) return lp;
      g.head(n).noalias() = C.transpose() * h; if (nb) { lp += ex.finish(pl, b.data(), hb.data()); g.tail(nb).noalias() = bL.transpose() * hb; }
      return lp; };
    VectorXd z = Z.col(i), g(all), y, gy, q; double lp = at(z, g);
    for (int k = 0; k < 20 && !std::isfinite(lp); ++k) { if (k == 19) z.setZero(); else z *= 0.7; lp = at(z, g); }
    if (std::isfinite(lp)) for (int t = 0; t < turns; ++t) {
      const size_t j = t + (size_t) turns * i; const double s = ep[j]; const Eigen::Map<const VectorXd> q1(q0 + all * j, all);
      q = q1; y = z; gy = g; double ly = lp;
      for (int l = 0; l < Lp[j]; ++l) { q += s / 2 * gy; y += s * q; ly = at(y, gy); if (!std::isfinite(ly)) break; q += s / 2 * gy; }
      if (std::isfinite(ly) && up[j] < ly - lp + (q1.squaredNorm() - q.squaredNorm()) / 2) { z = y; g = gy; lp = ly; ++ny[i]; }
    }
    v.noalias() = m + C * z.head(n); std::copy(v.data(), v.data() + n, out + (size_t) n * i);
  });
  return Rcpp::List::create(Rcpp::_["v"] = V, Rcpp::_["yes"] = yes);
}

namespace {
// Average information of the covariances (Gilmour, Thompson and Cullis 1995), for the entries of
// the lower triangles of SP, SS (if `nS`) and W, column by column. Entry (i, j) is
// r_i' P r_j / 2 with r_i = (dV / d entry i) P y. Every r_i is one more column for the pass up the
// tree with the inverses that pass() left in the plan (what > 0), so no new factorisation is needed:
//   P y in a row = W^-1 rest = w;  a_i = its sum over the rows of species i (with z for slopes);
//   entry of SS: value E a_i for species i; of SP: E t_i, t = (tree correlations) a; of W: E w.
// Not with groups.
static void average_info(RowPlan& pl, const VectorXd& b, bool nS, MatrixXd& AI) {
  const int K = pl.K, p = pl.p, S = pl.S, D = pl.D, q = pl.q, m = q - 1, E = pl.E, np = pl.np, DD2 = D * D, Dq = D * q, I = pl.N - S;
  const bool slopes = pl.slopes; const int KK2 = K * K;
  std::vector<int> k1, k2, w1, w2;
  for (int l = 0; l < D; ++l) for (int k = l; k < D; ++k) { k1.push_back(k); k2.push_back(l); }
  for (int l = 0; l < K; ++l) for (int k = l; k < K; ++k) { w1.push_back(k); w2.push_back(l); }
  const int nD = k1.size(), nW = w1.size(), oS = nD, oW = nS ? 2 * nD : nD, nc = oW + nW;
  typedef Eigen::Map<const MatrixXd> CM;
  // w = P y by row, and its sums
  std::vector<double> sww(np * KK2, 0.0), sxw(np * p * K, 0.0), gw(pl.ng * K, 0.0), gzw(pl.ng * K, 0.0);
  MatrixXd a = MatrixXd::Zero(D, S); std::vector<int> grow(pl.n);
  std::map<std::pair<int, int>, int> key; for (int j = 0; j < pl.ng; ++j) key[std::make_pair(pl.gsp[j], pl.gpat[j])] = j;
  std::vector<double> av(K), w(K);
  for (int r = 0; r < pl.n; ++r) {
    const int i = pl.sp[r], c = pl.pat[r], j = key[std::make_pair(i, c)]; const double zr = slopes ? pl.z[r] : 0; const double* xr = &pl.X[r * p];
    for (int k = 0; k < K; ++k) { double t = pl.Y0[r * K + k] - pl.Uw[i * D + k]; if (slopes) t -= zr * pl.Uw[i * D + K + k];
      for (int x = 0; x < p; ++x) t -= xr[x] * b(k * p + x);
      av[k] = t; }
    const double* wi = &pl.wi[c * KK2];
    for (int k = 0; k < K; ++k) { double t = 0; for (int l = 0; l < K; ++l) t += wi[k + K * l] * av[l]; w[k] = t; }
    for (int k = 0; k < K; ++k) {
      a(k, i) += w[k]; gw[j * K + k] += w[k]; if (slopes) { a(K + k, i) += zr * w[k]; gzw[j * K + k] += zr * w[k]; }
      for (int l = 0; l < K; ++l) sww[c * KK2 + k + K * l] += w[k] * w[l];
      for (int x = 0; x < p; ++x) sxw[c * p * K + x + p * k] += xr[x] * w[k];
    }
  }
  // t = (tree correlations) a
  MatrixXd up = MatrixXd::Zero(D, I), dn = MatrixXd::Zero(D, I), t(D, S);
  for (int i = 0; i < S; ++i) up.col(pl.parent[pl.tipedge[i]] - 1 - S) += a.col(i) / pl.depth[i];
  for (int e = E - 1; e >= 0; --e) { const int c = pl.child[e] - 1 - S; if (c >= 0) up.col(pl.parent[e] - 1 - S) += up.col(c); }
  for (int e = 0; e < E; ++e) { const int c = pl.child[e] - 1 - S; if (c >= 0) dn.col(c) = dn.col(pl.parent[e] - 1 - S) + pl.len[e] * up.col(c); }
  for (int i = 0; i < S; ++i) { const int e = pl.tipedge[i]; const double d = pl.depth[i]; t.col(i) = (dn.col(pl.parent[e] - 1 - S) + pl.len[e] * a.col(i) / d) / d; }
  // columns: h = Z' W^-1 r of every species; crossproducts with themselves and with the fixed effects
  MatrixXd Vb = MatrixXd::Zero(nc, nc), Vx = MatrixXd::Zero(nc, m), Mb = MatrixXd::Zero(D * I, nc), R(D, oW), h(D, nc), hW = MatrixXd::Zero(D * S, nW), Q;
  for (int j = 0; j < pl.ng; ++j) {
    const int i = pl.gsp[j]; const double* wi = &pl.wi[pl.gpat[j] * KK2]; const double* g = &gw[j * K]; const double* gz = &gzw[j * K];
    for (int s = 0; s < nW; ++s) { const int k = w1[s], l = w2[s];
      for (int x = 0; x < K; ++x) { double v = wi[x + K * k] * g[l]; if (k != l) v += wi[x + K * l] * g[k]; hW(i * D + x, s) += v;
        if (slopes) { double u = wi[x + K * k] * gz[l]; if (k != l) u += wi[x + K * l] * gz[k]; hW(i * D + K + x, s) += u; } } }
  }
  for (int c = 0; c < np; ++c) {
    const double* wi = &pl.wi[c * KK2]; const double* s = &sww[c * KK2]; const double* sx = &sxw[c * p * K];
    for (int u = 0; u < nW; ++u) { const int k = w1[u], l = w2[u];
      for (int v = 0; v <= u; ++v) { const int x = w1[v], y = w2[v];
        double g = wi[k + K * x] * s[l + K * y]; if (k != l) g += wi[l + K * x] * s[k + K * y];
        if (x != y) { g += wi[k + K * y] * s[l + K * x]; if (k != l) g += wi[l + K * y] * s[k + K * x]; }
        Vb(oW + u, oW + v) += g; }
      for (int f = 0; f < K; ++f) for (int x = 0; x < p; ++x) { double g = wi[f + K * k] * sx[x + p * l]; if (k != l) g += wi[f + K * l] * sx[x + p * k]; Vx(oW + u, f * p + x) += g; } }
  }
  auto less = [&](const double* Cp, const double* hx) {           // take out what the node explains
    Q.noalias() = CM(Cp, D, D) * h;
    Vb.triangularView<Eigen::Lower>() -= h.transpose() * Q;
    Vx.noalias() -= Q.transpose() * CM(hx, D, m);
  };
  auto put = [&](int at, const MatrixXd& val, int i) { for (int s = 0; s < nD; ++s) { R.col(at + s).setZero(); R(k1[s], at + s) = val(k2[s], i); if (k1[s] != k2[s]) R(k2[s], at + s) = val(k1[s], i); } };
  for (int i = 0; i < S; ++i) {
    put(0, t, i); if (nS) put(oS, a, i);
    const CM Li(&pl.L[i * DD2], D, D); const double* hx = &pl.H[i * Dq];
    h.leftCols(oW).noalias() = Li * R; h.rightCols(nW) = hW.middleRows(i * D, D);
    Vb.topLeftCorner(oW, oW).triangularView<Eigen::Lower>() += R.transpose() * h.leftCols(oW);
    Vb.bottomLeftCorner(nW, oW).noalias() += h.rightCols(nW).transpose() * R;
    Vx.topRows(oW).noalias() += R.transpose() * CM(hx, D, m);
    less(&pl.tC[i * DD2], hx);
    Mb.middleRows((pl.parent[pl.tipedge[i]] - 1 - S) * D, D) += (h - Li * Q) / pl.depth[i];
  }
  for (int e = E - 1; e >= 0; --e) {
    const int c = pl.child[e] - 1 - S; if (c < 0) continue;
    h = Mb.middleRows(c * D, D); less(&pl.mC[e * DD2], &pl.M[c * Dq]);
    Mb.middleRows((pl.parent[e] - 1 - S) * D, D) += h - CM(&pl.P[c * DD2], D, D) * Q;
  }
  const MatrixXd A = CM(pl.V.data(), q, q).topLeftCorner(m, m); Eigen::LLT<MatrixXd> l(A);
  const MatrixXd T = l.matrixL().solve(Vx.transpose());
  Vb.triangularView<Eigen::Lower>() -= T.transpose() * T;
  AI = Vb.selfadjointView<Eigen::Lower>(); AI *= 0.5;
}
// scores of the matrices -> scores of the parameters (as in theta())
static void to_theta(const Mats& x, const int* dims, const MatrixXd* const* G4, double* g) {
  for (int i = 0; i < 4; ++i) if (dims[i]) back(x.pt[i], G4[i]->data(), g + x.at[i]);
}
// Minus the second derivatives of the log-likelihood in the unknowns t, the part of the data by its
// average information. chain(t, G, out): scores of the matrices -> scores of t, at t.
template<class F> static MatrixXd curvature(const MatrixXd& AI, const MatrixXd* const* G4, const int* dims, const double* t0, int n, F chain) {
  MatrixXd J(AI.rows(), n); std::vector<double> t(t0, t0 + n), g1(n), g2(n); int row = 0;           // d entry / d t
  MatrixXd Z[4]; for (int i = 0; i < 4; ++i) Z[i] = MatrixXd::Zero(dims[i], dims[i]);
  const MatrixXd* B[4] = { &Z[0], &Z[1], &Z[2], &Z[3] };
  for (int i = 0; i < 3; ++i) for (int l = 0; l < dims[i]; ++l) for (int k = l; k < dims[i]; ++k) {
    Z[i](k, l) = Z[i](l, k) = k == l ? 1 : 0.5; chain(t0, B, g1.data()); Z[i](k, l) = Z[i](l, k) = 0;
    for (int j = 0; j < n; ++j) J(row, j) = g1[j];
    ++row; }
  MatrixXd H = J.transpose() * AI * J, D(n, n);
  // the bend of the entries: scores of the matrices held, t moved
  for (int j = 0; j < n; ++j) { const double e = 1e-5 * std::max(1.0, std::fabs(t0[j]));
    t[j] = t0[j] + e; chain(t.data(), G4, g1.data()); t[j] = t0[j] - e; chain(t.data(), G4, g2.data()); t[j] = t0[j];
    for (int i = 0; i < n; ++i) D(i, j) = (g1[i] - g2[i]) / (2 * e); }
  H -= 0.5 * (D + D.transpose());
  return H;
}
}  // namespace

// Log-likelihood, scores and curvature at a parameter vector of .rm_par(). entries: also give the
// average information of the entries of the matrices.
// [[Rcpp::export]]
Rcpp::List row_info_cpp(SEXP plan, const Rcpp::NumericVector& th, const Rcpp::IntegerVector& dims, bool entries = false) {
  Rcpp::XPtr<RowPlan> ptr(plan); RowPlan& pl = *ptr; if (pl.G) Rcpp::stop("not with groups"); Rcpp::checkUserInterrupt();
  const int n = th.size(); const int* dm = dims.begin(); Mats x; mats(pl, th.begin(), dm, x);
  Out o; run(pl, x.S[0].data(), x.S[1].data(), x.S[2].data(), x.S[3], 3, o);
  if (!o.ok || !std::isfinite(o.ll)) return Rcpp::List::create(Rcpp::_["ll"] = R_NegInf);
  const MatrixXd* G4[4] = { &o.gP, &o.gS, &o.gW, &o.gG };
  Rcpp::NumericVector g(n); to_theta(x, dm, G4, g.begin());
  MatrixXd AI; average_info(pl, o.b, dims[1] > 0, AI);
  const MatrixXd H = curvature(AI, G4, dm, th.begin(), n, [&](const double* t, const MatrixXd* const* G, double* out) { Mats y; mats(pl, t, dm, y); to_theta(y, dm, G, out); });
  if (entries) return Rcpp::List::create(Rcpp::_["ll"] = o.ll, Rcpp::_["g"] = g, Rcpp::_["H"] = H, Rcpp::_["AI"] = AI, Rcpp::_["gP"] = o.gP, Rcpp::_["gS"] = o.gS, Rcpp::_["gW"] = o.gW);
  return Rcpp::List::create(Rcpp::_["ll"] = o.ll, Rcpp::_["g"] = g, Rcpp::_["H"] = H);
}

// The same for the log target of the draws: arguments and coordinates of row_target_cpp()
// [[Rcpp::export]]
Rcpp::List row_curve_cpp(SEXP plan, const Rcpp::NumericVector& v, const Rcpp::IntegerVector& dims,
                         const Rcpp::NumericVector& s0, const Rcpp::IntegerVector& A, const Rcpp::IntegerVector& B,
                         const Rcpp::IntegerVector& one, const Rcpp::NumericVector& sdy,
                         const Rcpp::IntegerVector& hold, const Rcpp::NumericVector& held) {
  Rcpp::XPtr<RowPlan> ptr(plan); RowPlan& pl = *ptr; if (pl.G) Rcpp::stop("not with groups"); Rcpp::checkUserInterrupt();
  const int n = v.size(); const int* dm = dims.begin(); const Rcpp::List none = Rcpp::List::create(Rcpp::_["lp"] = R_NegInf);
  double vv = 0; for (int i = 0; i < n; ++i) { if (!std::isfinite(v[i]) || std::fabs(v[i]) > 30) return none; vv += v[i] * v[i]; }
  Coord c(s0, A, B, one, hold, held); std::vector<double> x(n), g(n); c.to_par(v.begin(), x.data(), n);
  Mats m; mats(pl, x.data(), dm, m); if (!rows_apart(m.S[2], sdy.begin())) return none;
  Out o; run(pl, m.S[0].data(), m.S[1].data(), m.S[2].data(), m.S[3], 3, o);
  if (!o.ok || !std::isfinite(o.ll)) return none;
  const MatrixXd* G4[4] = { &o.gP, &o.gS, &o.gW, &o.gG };
  Rcpp::NumericVector h(n); to_theta(m, dm, G4, g.data()); c.score(v.begin(), g.data(), h.begin(), n); for (int i = 0; i < n; ++i) h[i] -= v[i];
  MatrixXd AI; average_info(pl, o.b, dims[1] > 0, AI);
  MatrixXd H = curvature(AI, G4, dm, v.begin(), n, [&](const double* t, const MatrixXd* const* G, double* out) {
    Mats y; c.to_par(t, x.data(), n); mats(pl, x.data(), dm, y); to_theta(y, dm, G, g.data()); c.score(t, g.data(), out, n); });
  H.diagonal().array() += 1;
  return Rcpp::List::create(Rcpp::_["lp"] = o.ll - vv / 2, Rcpp::_["g"] = h, Rcpp::_["H"] = H);
}
