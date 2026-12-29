// [[Rcpp::depends(RcppEigen)]]
#include "coverage_build.h"
#include "row_fast_par.h"

// Expectation propagation for class traits with several rows per species, at many points at once: the target of
// .cl_target() in R/row_classes.R in compiled code. The passes over the tree are those of row_fast_walk.h; a class cell
// has a noise variance of its own, so the rows are taken one by one here. Without groups and without species slopes.

namespace {
// Moments of N(m, s^2) between lo and hi, as .tn_moments() in R/tree_reml2.R.
static void moments(double m, double s, double lo, double hi, double& logZ, double& mean, double& var) {
  const double a = (lo - m) / s, b = (hi - m) / s; const bool flip = (a + b) > 0;
  const double a2 = flip ? -b : a, b2 = flip ? -a : b;
  const double lpb = R::pnorm(b2, 0, 1, 1, 1), lpa = R::pnorm(a2, 0, 1, 1, 1);
  logZ = lpb + std::log1p(-std::min(std::exp(lpa - lpb), 1.0));
  const bool fa = std::isfinite(a2), fb = std::isfinite(b2);
  const double ra = fa ? std::exp(R::dnorm(a2, 0, 1, 1) - logZ) : 0, rb = fb ? std::exp(R::dnorm(b2, 0, 1, 1) - logZ) : 0;
  double d = ra - rb, v = 1 + (fa ? a2 * ra : 0) - (fb ? b2 * rb : 0) - d * d;
  if (!fa && b2 < -30) { d = b2 + 1 / b2; v = 1 / (b2 * b2); }
  if (!std::isfinite(d) || !std::isfinite(v)) { d = (std::max(a2, -1e8) + std::min(b2, 1e8)) / 2; v = 1e-8;
    if (fa && fb && b2 > a2 && !std::isfinite(logZ)) logZ = R::dnorm(d, 0, 1, 1) + std::log(b2 - a2); }   // (narrow: height times width)
  v = std::min(std::max(v, 1e-8), 1.0); mean = m + (flip ? -1 : 1) * s * d; var = s * s * v;
}
// cell: row and trait of every class cell (from 0) and its class (from 1); ncut: free cut points of every trait
struct Cells { int n; const int *row, *trait, *cls, *ncut; };
typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 0, 24, 24> KK;

// One pass: rows with values Y and noise E (both K x n, E = 0: none). Gives the log likelihood and, for the cells, mean
// and variance of the value behind it; with `score` also the scores of SP, SS and W.
struct Pass {
  RowPlan& pl; std::vector<double> Wi; std::vector<int> obs, nobs; double ll; MatrixXd gP, gS, gW; Eff x;
  Pass(RowPlan& pl_) : pl(pl_), Wi((size_t) pl_.n * pl_.K * pl_.K), obs((size_t) pl_.n * pl_.K), nobs(pl_.n) {
    for (int r = 0; r < pl.n; ++r) { int m = 0; for (int k = 0; k < pl.K; ++k) if (pl.code[pl.pat[r]] >> k & 1L) obs[r * pl.K + m++] = k; nobs[r] = m; }
  }
  bool operator()(const Mats& M, const double* Y, const double* E, bool score, double* zm, double* zv) {
    const int n = pl.n, K = pl.K, p = pl.p, D = pl.D, q = pl.q, m = q - 1, DD2 = D * D, Dq = D * q, Dm = D * m; const MatrixXd& W = M.S[2];
    double *L = pl.L.data(), *H = pl.H.data(), *V = pl.V.data(); double ld = 0;
    std::fill(pl.L.begin(), pl.L.end(), 0.0); std::fill(pl.H.begin(), pl.H.end(), 0.0); std::fill(pl.V.begin(), pl.V.end(), 0.0);
    for (int r = 0; r < n; ++r) {
      const int mo = nobs[r]; const int* o = &obs[r * K]; const double *y = Y + r * K, *e = E + r * K, *x_ = &pl.X[r * p]; double* w = &Wi[(size_t) r * K * K];
      KK A(mo, mo); for (int j = 0; j < mo; ++j) for (int i = j; i < mo; ++i) A(i, j) = W(o[i], o[j]) + (i == j ? e[o[i]] : 0.0);
      // inverse by its Cholesky factor, one triangle
      double det = 0;
      for (int j = 0; j < mo; ++j) { double d = A(j, j); for (int k = 0; k < j; ++k) d -= A(j, k) * A(j, k); if (!(d > 0)) return false; d = std::sqrt(d); det += std::log(d); A(j, j) = 1 / d;
        for (int i = j + 1; i < mo; ++i) { double t = A(i, j); for (int k = 0; k < j; ++k) t -= A(i, k) * A(j, k); A(i, j) = t / d; } }
      for (int j = 0; j < mo; ++j) for (int i = j + 1; i < mo; ++i) { double t = 0; for (int k = j; k < i; ++k) t -= A(i, k) * A(k, j); A(i, j) = t * A(i, i); }
      ld += 2 * det;
      for (int j = 0; j < mo; ++j) for (int i = j; i < mo; ++i) { double t = 0; for (int k = i; k < mo; ++k) t += A(k, i) * A(k, j); w[i + mo * j] = w[j + mo * i] = t; }
      const int s = pl.sp[r]; double *Li = L + s * DD2, *h = H + s * Dq;
      for (int i = 0; i < mo; ++i) { const int k = o[i]; double wy = 0; for (int j = 0; j < mo; ++j) wy += w[i + mo * j] * y[o[j]];
        h[k + D * m] += wy; V[m + q * m] += y[k] * wy; for (int a = 0; a < p; ++a) V[m + q * (k * p + a)] += x_[a] * wy;
        for (int j = 0; j < mo; ++j) { const double g = w[i + mo * j]; const int l = o[j]; Li[k + D * l] += g;
          for (int a = 0; a < p; ++a) { h[k + D * (l * p + a)] += g * x_[a]; for (int b = 0; b < p; ++b) V[k * p + a + q * (l * p + b)] += g * x_[a] * x_[b]; } } }
    }
    for (int k = 0; k < K; ++k) for (int a = 0; a < p; ++a) V[(k * p + a) * (q + 1)] += pl.prior[a];
    const double *SP = M.S[0].data(), *SS = M.S[1].data();
    BY_SIZE(up, pl, SP, SS, 1, ld)
    Out out; out.ok = false; x.ok = false; effects(pl, M.S[3], 1, ld, out, x); if (!x.ok) return false;
    ll = out.ll; if (!std::isfinite(ll)) return false;
    pl.values_only = !score; BY_SIZE(down, pl, x, gP, gS)
    if (score) gW = MatrixXd::Zero(K, K);
    const double* bl = x.BL.data(); double a_[24], wa[24]; KK T, C; MatrixXd G(K, m);
    for (int r = 0; r < n; ++r) {
      const int s = pl.sp[r], mo = nobs[r]; const int* o = &obs[r * K]; const double *y = Y + r * K, *e = E + r * K, *x_ = &pl.X[r * p], *w = &Wi[(size_t) r * K * K];
      const double *uw = &pl.Uw[s * D], *ub = &pl.UB[s * Dm], *uv = &pl.uv[s * DD2];
      // the rest a of the row and the part of its variance that comes from the species value and the effects
      for (int i = 0; i < mo; ++i) { const int k = o[i]; double t = y[k] - uw[k]; for (int c = 0; c < p; ++c) t -= x_[c] * x.b(k * p + c); a_[i] = t;
        for (int j = 0; j < m; ++j) G(i, j) = -ub[k + D * j];
        for (int c = 0; c < p; ++c) { const int row = k * p + c; for (int j = row; j < m; ++j) G(i, j) += x_[c] * bl[row + m * j]; } }
      T.resize(mo, mo); for (int j = 0; j < mo; ++j) for (int i = j; i < mo; ++i) { double t = uv[o[i] + D * o[j]]; for (int c = 0; c < m; ++c) t += G(i, c) * G(j, c); T(i, j) = T(j, i) = t; }
      const Eigen::Map<const MatrixXd> wm(w, mo, mo);
      for (int i = 0; i < mo; ++i) { double t = 0; for (int j = 0; j < mo; ++j) t += w[i + mo * j] * a_[j]; wa[i] = t; }
      C.noalias() = wm * T;
      if (score) { const KK Q = C * wm; for (int j = 0; j < mo; ++j) for (int i = 0; i < mo; ++i) gW(o[i], o[j]) += 0.5 * (wa[i] * wa[j] + Q(i, j) - w[i + mo * j]); }
      for (int i = 0; i < mo; ++i) { const int k = o[i]; const double v = e[k]; if (v == 0) continue; double spread = 0; for (int j = 0; j < mo; ++j) spread += C(i, j) * w[j + mo * i];
        zm[r * K + k] = y[k] - v * wa[i]; zv[r * K + k] = v - v * v * (w[i + mo * i] - spread); }
    }
    return true;
  }
};

// As .cl_ep(): sites tau, nu (s: 2 x cells) are updated until none moves by more than `near`. True when settled; then lZ, the scores in `run` and those of the cut points (gcut).
static bool settle(Pass& run, const Mats& M, const Cells& c, const std::vector<double>& lo, const std::vector<double>& hi, double* s, double near, int most, double& lZ, std::vector<double>& gcut, int& passes) {
  RowPlan& pl = run.pl; const int N = c.n, K = pl.K; const size_t nK = (size_t) pl.n * K;
  std::vector<double> Y(pl.Y0), E(nK, 0.0), zm(nK), zv(nK), lz(N); VectorXd w(2 * N), r(2 * N), mc(N), vc(N); Eigen::Map<VectorXd> st(s, 2 * N);
  std::vector<VectorXd> Z, F; double damp = 1, best = R_PosInf; bool last = false;
  for (int it = 0; ; ++it) {
    for (int i = 0; i < N; ++i) { const size_t at = (size_t) c.row[i] * K + c.trait[i]; Y[at] = st(N + i) / st(i); E[at] = 1 / st(i); }
    ++passes; if (!run(M, Y.data(), E.data(), last, zm.data(), zv.data())) return false;
    double size = 0;
    for (int i = 0; i < N; ++i) { const size_t at = (size_t) c.row[i] * K + c.trait[i]; const double prec = 1 / zv[at] - st(i);
      vc(i) = prec > 1e-8 ? 1 / prec : 1e8; mc(i) = vc(i) * (zm[at] / zv[at] - st(N + i));
      double mean, var; moments(mc(i), std::sqrt(vc(i)), lo[i], hi[i], lz[i], mean, var);
      r(i) = std::max(1 / var - 1 / vc(i), 1e-8) - st(i); r(N + i) = mean / var - mc(i) / vc(i) - st(N + i);
      w(i) = vc(i); w(N + i) = std::sqrt(vc(i));
      const double a = std::fabs(r(i) * w(i)), b = std::fabs(r(N + i) * w(N + i)); if (!std::isfinite(a) || !std::isfinite(b)) return false;
      size = std::max(size, std::max(a, b)); }
    // (the scores are made once, by the same pass again at the end)
    if (last) break;
    if (size < near) { last = true; continue; }
    if (it + 1 >= most) return false;
    if (size > 2 * best) { damp = std::max(damp / 2, 0.1); Z.clear(); F.clear(); best = size; } else best = std::min(best, size);
    Z.push_back(st); F.push_back(r); if (Z.size() > 5) { Z.erase(Z.begin()); F.erase(F.begin()); }
    VectorXd step = damp * r; const int k = (int) Z.size() - 1;
    if (k > 0) {
      MatrixXd dF(2 * N, k), dZ(2 * N, k); for (int j = 0; j < k; ++j) { dF.col(j) = F[j + 1] - F[j]; dZ.col(j) = Z[j + 1] - Z[j]; }
      const VectorXd co = MatrixXd(w.asDiagonal() * dF).colPivHouseholderQr().solve(r.cwiseProduct(w));
      if (co.allFinite()) step.noalias() -= (dZ + damp * dF) * co;
    }
    for (int i = 0; i < N; ++i) st(i) = std::max(std::max(st(i) + step(i), st(i) / 10), 1e-8);
    st.tail(N) += step.tail(N);
  }
  lZ = run.ll;
  for (int i = 0; i < N; ++i) { const double v = vc(i) + 1 / st(i), d = st(N + i) / st(i) - mc(i); lZ += lz[i] + 0.5 * std::log(v) + 0.5 * d * d / v; }
  std::fill(gcut.begin(), gcut.end(), 0.0); std::vector<int> from(K, 0); for (int k = 1; k < K; ++k) from[k] = from[k - 1] + c.ncut[k - 1];
  auto lam = [&](double x, int i) { const double sd = std::sqrt(vc(i)); return std::isfinite(x) ? std::exp(R::dnorm((x - mc(i)) / sd, 0, 1, 1) - lz[i]) / sd : 0.0; };
  for (int i = 0; i < N; ++i) { const int k = c.trait[i], y = c.cls[i];                // cut j (from 1) is the upper end of class j + 1
    if (y >= 2 && y - 1 <= c.ncut[k]) gcut[from[k] + y - 2] += lam(hi[i], i);
    if (y >= 3) gcut[from[k] + y - 3] -= lam(lo[i], i); }
  return std::isfinite(lZ);
}
}  // namespace

// The log target and its slope at every column of V (coordinates that are free, then the logs of the gaps between cut
// points), in up to `threads` threads. start: sites of every point (2 x cells; log of tau, then nu). A point that does not
// settle in `most` passes starts again from sites that say nothing (`cold`).
// [[Rcpp::export]]
Rcpp::List row_ep_cpp(SEXP plan, const Rcpp::NumericMatrix& V, const Rcpp::NumericMatrix& start, const Rcpp::IntegerVector& dims, const Rcpp::NumericVector& s0,
                      const Rcpp::IntegerVector& A, const Rcpp::IntegerVector& B, const Rcpp::IntegerVector& one, const Rcpp::IntegerVector& hold,
                      const Rcpp::NumericVector& held, const Rcpp::IntegerVector& free, const Rcpp::IntegerVector& row, const Rcpp::IntegerVector& trait,
                      const Rcpp::IntegerVector& cls, const Rcpp::IntegerVector& ncut, const Rcpp::NumericVector& near, int most, int threads) {
  Rcpp::XPtr<RowPlan> ptr(plan); if (ptr->G || ptr->slopes) Rcpp::stop("not with groups or slopes");
  const int n = V.nrow(), P = V.ncol(), nf = free.size(), np = s0.size(), ng = n - nf, N = row.size(), K = ptr->K; Rcpp::checkUserInterrupt();
  if (N > ptr->n * K) Rcpp::stop("sizes do not match");            // (then 2 * N fits in an int, see row_size.h)
  if (start.nrow() != 2 * N || start.ncol() != P || ncut.size() != K || near.size() != P) Rcpp::stop("sizes do not match");
  int cuts = 0; for (int k = 0; k < K; ++k) { if (ncut[k] < 0) Rcpp::stop("sizes do not match"); cuts += ncut[k]; }
  bool good = ng == cuts && trait.size() == N && cls.size() == N; for (int j = 0; j < nf; ++j) good = good && free[j] >= 1 && free[j] <= np;
  for (int j = 0; good && j < N; ++j) good = row[j] >= 0 && row[j] < ptr->n && trait[j] >= 0 && trait[j] < K && cls[j] >= 1;
  if (!good) Rcpp::stop("sizes do not match");
  Rcpp::NumericVector lp(P); Rcpp::NumericMatrix G(n, P), sites(2 * N, P); Rcpp::IntegerVector passes(P);
  double *l = lp.begin(), *g0 = G.begin(), *st0 = sites.begin(); int* ps = passes.begin(); const double *v0 = V.begin(), *in = start.begin(), *nr = near.begin(); const int *dm = dims.begin(), *fr = free.begin(), *nc = ncut.begin();
  const Cells c = { N, row.begin(), trait.begin(), cls.begin(), nc };
  share(P, threads, *ptr, Coord(s0, A, B, one, hold, held), [=](int i, RowPlan& pl, Coord& co) {
    const double* v = v0 + (size_t) n * i; double *g = g0 + (size_t) n * i, *s = st0 + (size_t) 2 * N * i; const double* s_in = in + (size_t) 2 * N * i;
    l[i] = R_NegInf; std::fill(g, g + n, 0.0); double vv = 0;
    for (int j = 0; j < n; ++j) { if (!std::isfinite(v[j]) || std::fabs(v[j]) > 12) return; vv += v[j] * v[j]; }
    std::vector<double> full(np, 0.0), x(np), gx(np), h(np), gap(ng), gcut(ng), lo(N), hi(N), cut(ng);
    for (int j = 0; j < nf; ++j) full[fr[j] - 1] = v[j];
    co.to_par(full.data(), x.data(), np); Mats M; mats(pl, x.data(), dm, M);
    std::vector<int> from(K, 0); for (int k = 1; k < K; ++k) from[k] = from[k - 1] + nc[k - 1];
    for (int k = 0; k < K; ++k) { double t = 0; for (int j = 0; j < nc[k]; ++j) { gap[from[k] + j] = std::exp(v[nf + from[k] + j]); cut[from[k] + j] = t += gap[from[k] + j]; } }
    for (int j = 0; j < N; ++j) { const int k = c.trait[j], y = c.cls[j];                 // class y: from cut y - 1 to cut y; the first cut is 0
      auto at = [&](int b) { return b == 0 ? R_NegInf : b == 1 ? 0.0 : b - 2 < nc[k] ? cut[from[k] + b - 2] : R_PosInf; }; lo[j] = at(y - 1); hi[j] = at(y); }
    Pass run(pl); double lZ = 0; bool ok = false;
    if (N && std::isfinite(s_in[0])) { for (int j = 0; j < N; ++j) { s[j] = std::max(std::exp(s_in[j]), 1e-8); s[N + j] = s_in[N + j]; } ok = settle(run, M, c, lo, hi, s, nr[i], most, lZ, gcut, ps[i]); }
    if (!ok) { for (int j = 0; j < N; ++j) { double z, m1, v1; moments(0, std::sqrt(3.0), lo[j], hi[j], z, m1, v1); s[j] = std::max(1 / v1 - 1.0 / 3, 1e-8); s[N + j] = m1 / v1; }
      ok = settle(run, M, c, lo, hi, s, nr[i], 500, lZ, gcut, ps[i]); }
    if (!ok) { std::fill(s, s + 2 * N, NA_REAL); return; }
    const MatrixXd* G4[3] = { &run.gP, &run.gS, &run.gW }; for (int k = 0; k < 3; ++k) if (dm[k]) back(M.pt[k], G4[k]->data(), gx.data() + M.at[k]);
    co.score(full.data(), gx.data(), h.data(), np);
    for (int j = 0; j < nf; ++j) g[j] = h[fr[j] - 1] - v[j];
    // (a gap moves its cut and all later ones of the trait)
    for (int k = 0; k < K; ++k) { double t = 0; for (int j = nc[k] - 1; j >= 0; --j) { t += gcut[from[k] + j]; g[nf + from[k] + j] = t * gap[from[k] + j] - v[nf + from[k] + j]; } }
    for (int j = 0; j < n; ++j) if (!std::isfinite(g[j])) { std::fill(g, g + n, 0.0); return; }
    l[i] = lZ - vv / 2; for (int j = 0; j < N; ++j) s[j] = std::log(s[j]);
  });
  return Rcpp::List::create(Rcpp::_["lp"] = lp, Rcpp::_["g"] = G, Rcpp::_["sites"] = sites, Rcpp::_["passes"] = passes);
}
