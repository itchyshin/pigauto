// The walks of the tree of row_fast.cpp; see there. Included only by the files that compile them.
#ifndef PIGAUTO_ROW_FAST_WALK_H
#define PIGAUTO_ROW_FAST_WALK_H
#include "row_fast.h"

namespace rowfast {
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
// Up the tree. Returns ld plus the log determinants.
template<int DD> void up(RowPlan& pl, const double* SPp, const double* SSp, int what, double& ld) {
  typedef typename Types<DD>::Small Small; typedef typename Types<DD>::Vec Vec;
  typedef Eigen::Map<Vec> VM; typedef Eigen::Map<const Vec> CVM; typedef Eigen::Map<Small> SM;
  const int S = pl.S, D = pl.D, q = pl.q, E = pl.E, DD2 = D * D, Dq = D * q;
  double* L = pl.L.data(); double* H = pl.H.data(); double* V = pl.V.data();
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
  #undef DET
}
// Down the tree: scores of SP and SS, species values and their variances.
template<int DD> void down(RowPlan& pl, const Eff& e_, MatrixXd& oP, MatrixXd& oS) {
  typedef typename Types<DD>::Small Small; typedef typename Types<DD>::Vec Vec;
  typedef Eigen::Map<Vec> VM; typedef Eigen::Map<const Vec> CVM; typedef Eigen::Map<Small> SM;
  const int S = pl.S, D = pl.D, q = pl.q, nb = pl.nb, m = q - 1, E = pl.E, DD2 = D * D, Dq = D * q;
  double* L = pl.L.data(); double* H = pl.H.data(); double* P = pl.P.data(); double* M = pl.M.data();
  const double* bl = e_.BL.data(); double* sw = pl.sw.data(); for (int j = 0; j < m; ++j) sw[j] = -e_.b(j); sw[m] = 1;
  // down the tree
  Small gP = Small::Zero(D, D), gS = Small::Zero(D, D), Gm, v, tmp;
  double* xm = pl.xm.data(); double* vv = pl.vv.data(); double* s = pl.Ch.data();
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
    if (!pl.values_only) { score(Pc, v); gP += pl.len[e] * Gm; }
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
    if (!pl.values_only) { score(Li, v); gS += Gm; gP += (pl.len[e] / (d * d)) * Gm; }
  }
  oP = gP; oS = gS;
}
}  // namespace rowfast

#define ROW_FAST_SIZE(DD) \
  template void rowfast::up<DD>(rowfast::RowPlan&, const double*, const double*, int, double&); \
  template void rowfast::down<DD>(rowfast::RowPlan&, const rowfast::Eff&, Eigen::MatrixXd&, Eigen::MatrixXd&);
#endif
