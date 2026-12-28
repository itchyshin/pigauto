// [[Rcpp::depends(RcppEigen)]]
#define EIGEN_DONT_PARALLELIZE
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
  std::vector<int> gsp, gpat, ggrp; std::vector<double> gn, gz, gzz, gx, gzx, gy, gzy;  // sums of rows
  std::vector<int> parent, child, tipedge; std::vector<double> len, depth, prior;
  // work space
  std::vector<double> wi, ldw, L, H, V, P, M, Ch, mC, mF, tC, tF, xm, vv, Uw, UB, uv, um, Ec, gr, sw;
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
      av[k] = a;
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
  pl.Uw.resize(S * D); pl.UB.resize(S * D * m); pl.uv.resize(S * D * D); pl.um.resize(S * D * q); pl.Ec.resize(np * K * K); pl.gr.resize(K * m); pl.sw.resize(q);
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

// The log target of the draws and its slope in the coordinates of .rm_coord(), where the
// prior is N(0, I): .rm_target() without its R parts. s0: SD of the prior of each parameter;
// A, B: the tree SDs and the SDs paired with them; one: the other SDs (all from 1).
// [[Rcpp::export]]
Rcpp::List row_target_cpp(SEXP plan, const Rcpp::NumericVector& v, const Rcpp::IntegerVector& dims,
                          const Rcpp::NumericVector& s0, const Rcpp::IntegerVector& A, const Rcpp::IntegerVector& B,
                          const Rcpp::IntegerVector& one, const Rcpp::NumericVector& sdy, bool score) {
  Rcpp::XPtr<RowPlan> ptr(plan); RowPlan& pl = *ptr; const int n = v.size(), nA = A.size(), n1 = one.size(), K = pl.K;
  Rcpp::NumericVector g(score ? n : 0); Rcpp::checkUserInterrupt();
  const Rcpp::List none = score ? Rcpp::List::create(Rcpp::_["lp"] = R_NegInf, Rcpp::_["g"] = Rcpp::NumericVector(n)) : Rcpp::List::create(Rcpp::_["lp"] = R_NegInf);
  double vv = 0;
  for (int i = 0; i < n; ++i) { if (!std::isfinite(v[i]) || std::fabs(v[i]) > 30) return none; vv += v[i] * v[i]; }
  std::vector<double> x(v.begin(), v.end()), r(nA), s(nA), co(nA), hf(n1);
  for (int i = 0; i < nA; ++i) { const int a = A[i] - 1, b = B[i] - 1;
    r[i] = std::sqrt(-2 * R::pnorm(-v[a], 0, 1, 1, 1)); s[i] = std::sin(M_PI / 2 * R::pnorm(v[b], 0, 1, 1, 0)); co[i] = std::sin(M_PI / 2 * R::pnorm(-v[b], 0, 1, 1, 0));
    x[a] = s0[a] * r[i] * s[i]; x[b] = s0[b] * r[i] * co[i]; }
  for (int i = 0; i < n1; ++i) { const int j = one[i] - 1; hf[i] = -R::qnorm(R::pnorm(-v[j], 0, 1, 1, 1) - M_LN2, 0, 1, 1, 1); x[j] = s0[j] * hf[i]; }
  Mats m; mats(pl, x.data(), dims.begin(), m);
  // (the rest of the row of a trait, given the other traits, must have an SD above 1/10,000 of the trait)
  MatrixXd Ws(K, K); for (int a = 0; a < K; ++a) for (int b = 0; b < K; ++b) Ws(a, b) = m.S[2](a, b) / (sdy[a] * sdy[b]);
  Eigen::FullPivLU<MatrixXd> lu(Ws); if (!lu.isInvertible()) return none;
  const MatrixXd Wi = lu.inverse(); for (int a = 0; a < K; ++a) if (!(1 / Wi(a, a) > 1e-8)) return none;
  const double ll = theta(pl, m, dims.begin(), score, g.begin());
  if (!std::isfinite(ll)) return none;
  if (!score) return Rcpp::List::create(Rcpp::_["lp"] = ll - vv / 2);
  Rcpp::NumericVector h = Rcpp::clone(g);
  for (int i = 0; i < nA; ++i) { const int a = A[i] - 1, b = B[i] - 1; const double gA = g[a] * s0[a], gB = g[b] * s0[b];
    h[a] = (gA * s[i] + gB * co[i]) * std::exp(R::dnorm(v[a], 0, 1, 1) - R::pnorm(-v[a], 0, 1, 1, 1)) / r[i];
    h[b] = r[i] * (gA * co[i] - gB * s[i]) * M_PI / 2 * R::dnorm(v[b], 0, 1, 0); }
  for (int i = 0; i < n1; ++i) { const int j = one[i] - 1;
    h[j] = g[j] * s0[j] * std::exp(R::dnorm(v[j], 0, 1, 1) - R::dnorm(hf[i], 0, 1, 1) - M_LN2); }
  for (int i = 0; i < n; ++i) h[i] -= v[i];
  return Rcpp::List::create(Rcpp::_["lp"] = ll - vv / 2, Rcpp::_["g"] = h);
}
