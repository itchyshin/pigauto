// Parts that row_fast.cpp and row_ep.cpp share: fixed effects, parameters, coordinates and threads.
#ifndef PIGAUTO_ROW_FAST_PAR_H
#define PIGAUTO_ROW_FAST_PAR_H
#include "row_fast.h"
#include <atomic>
#include <thread>

namespace {
using rowfast::RowPlan; using rowfast::Eff; using rowfast::up; using rowfast::down;
static MatrixXd root_of(const MatrixXd& S) {
  if (!S.rows()) return S;
  Eigen::SelfAdjointEigenSolver<MatrixXd> e(S);
  return e.eigenvectors() * e.eigenvalues().cwiseMax(0.0).cwiseSqrt().asDiagonal();
}
struct Out { double ll; VectorXd b; MatrixXd Vb, gP, gS, gW, gG; bool ok; };
// Fixed and group effects, log likelihood.
static void effects(RowPlan& pl, const MatrixXd& SG, int what, double ld, Out& out, Eff& x) {
  const int K = pl.K, G = pl.G, q = pl.q, nb = pl.nb, m = q - 1;
  double* V = pl.V.data();
  // fixed and group effects: (beta, c) = B t with t of flat and unit precision
  for (int c = 0; c < q; ++c) for (int r = c + 1; r < q; ++r) V[c + q * r] = V[r + q * c];
  Eigen::Map<MatrixXd> Vm(V, q, q);
  const MatrixXd rg = G ? root_of(SG) : MatrixXd(); MatrixXd& B = x.B;
  if (G) { B = MatrixXd::Identity(m, m);
    for (int k = 0; k < K; ++k) for (int l = 0; l < K; ++l) for (int g = 0; g < G; ++g) B(nb + k * G + g, nb + l * G + g) = rg(k, l); }
  const auto V0 = Vm.topLeftCorner(m, m); const auto vy = Vm.col(m).head(m);
  MatrixXd A = G ? MatrixXd(B.transpose() * V0 * B) : MatrixXd(V0);
  for (int i = nb; i < m; ++i) A(i, i) += 1;
  Eigen::LLT<MatrixXd> l(A);
  if (l.info() != Eigen::Success) return;
  VectorXd& b = x.b;
  if (G) { const VectorXd t = l.solve(B.transpose() * vy); b = B * t; } else b = l.solve(vy);
  out.b = b; out.ok = true; x.ok = true;
  out.ll = -0.5 * (ld + 2 * l.matrixLLT().diagonal().array().log().sum() + Vm(m, m) - b.dot(vy));
  if (!what) return;
  // Lb Lb' = variance of the effects. Row i of BL is zero before column i (i < nb) or nb.
  x.BL = l.matrixU().solve(MatrixXd::Identity(m, m)); if (G) x.BL = (B * x.BL).eval();
}
// the walk of the tree for the size D
#define BY_SIZE(f, ...) switch (pl.D) { case 1: f<1>(__VA_ARGS__); break; case 2: f<2>(__VA_ARGS__); break; case 3: f<3>(__VA_ARGS__); break; \
    case 4: f<4>(__VA_ARGS__); break; case 5: f<5>(__VA_ARGS__); break; case 6: f<6>(__VA_ARGS__); break; case 8: f<8>(__VA_ARGS__); break; \
    default: f<Eigen::Dynamic>(__VA_ARGS__); }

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
#endif
