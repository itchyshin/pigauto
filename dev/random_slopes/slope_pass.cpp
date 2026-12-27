// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace arma;
// Prototype, not package code. Species i: u_i = root-to-tip tree part (rate SP) + non-tree part (SS), D columns.
// Data enter as information: Lam (D x D x S), H (D x q x S). Edges in preorder (parent before child), tips 1..S.
struct Msg { mat C, F; double ld; };
static Msg op(const mat& T, const mat& P) {
  mat A = eye(P.n_rows, P.n_rows) + T * P; double s, l; log_det(l, s, A);
  Msg o; o.F = inv(A); o.C = o.F * T; o.C = 0.5 * (o.C + o.C.t()); o.ld = l; return o;
}
// what = 0: M'V^-1M correction and log determinant. 1: also posterior means (per column of H) and variances. 2: also one draw for eta = H * w.
// [[Rcpp::export]]
Rcpp::List slope_pass(const arma::cube& Lam, const arma::cube& H, const arma::mat& SP, const arma::mat& SS,
                      const arma::ivec& parent, const arma::ivec& child, const arma::vec& len, int what, const arma::vec& w) {
  int S = Lam.n_slices, D = Lam.n_rows, q = H.n_cols, E = child.n_elem, N = E + 1;
  cube P(D, D, N, fill::zeros), h(D, q, N, fill::zeros); mat Q(q, q, fill::zeros); double ld = 0;
  std::vector<Msg> tip(S), ed(E);
  for (int i = 0; i < S; i++) { Msg o = op(SS, Lam.slice(i)); mat L = Lam.slice(i), hh = H.slice(i);
    Q += hh.t() * o.C * hh; ld += o.ld; P.slice(i) = L - L * o.C * L; h.slice(i) = hh - L * o.C * hh; if (what) tip[i] = o; }
  for (int e = E - 1; e >= 0; e--) { int c = child(e) - 1, p = parent(e) - 1; Msg o = op(len(e) * SP, P.slice(c));
    Q += h.slice(c).t() * o.C * h.slice(c); ld += o.ld;
    P.slice(p) += P.slice(c) - P.slice(c) * o.C * P.slice(c); h.slice(p) += h.slice(c) - P.slice(c) * o.C * h.slice(c); if (what) ed[e] = o; }
  if (!what) return Rcpp::List::create(Rcpp::_["Q"] = Q, Rcpp::_["ld"] = ld);
  if (what == 1) {
    cube m(D, q, N, fill::zeros), v(D, D, N, fill::zeros), mu(D, q, S), vu(D, D, S);
    for (int e = 0; e < E; e++) { int c = child(e) - 1, p = parent(e) - 1;
      m.slice(c) = ed[e].F * m.slice(p) + ed[e].C * h.slice(c); v.slice(c) = ed[e].F * v.slice(p) * ed[e].F.t() + ed[e].C; }
    for (int i = 0; i < S; i++) { mu.slice(i) = tip[i].F * m.slice(i) + tip[i].C * H.slice(i); vu.slice(i) = tip[i].F * v.slice(i) * tip[i].F.t() + tip[i].C; }
    return Rcpp::List::create(Rcpp::_["Q"] = Q, Rcpp::_["ld"] = ld, Rcpp::_["mean"] = mu, Rcpp::_["var"] = vu);
  }
  mat z(D, N, fill::zeros), u(D, S);
  auto rn = [&](const mat& C) { vec d; mat V; eig_sym(d, V, C); vec r(D); for (int k = 0; k < D; k++) r(k) = R::rnorm(0, 1) * std::sqrt(std::max(d(k), 0.0)); return vec(V * r); };
  for (int e = 0; e < E; e++) { int c = child(e) - 1, p = parent(e) - 1; z.col(c) = ed[e].F * z.col(p) + ed[e].C * (h.slice(c) * w) + rn(ed[e].C); }
  for (int i = 0; i < S; i++) u.col(i) = tip[i].F * z.col(i) + tip[i].C * (H.slice(i) * w) + rn(tip[i].C);
  return Rcpp::List::create(Rcpp::_["u"] = u);
}
