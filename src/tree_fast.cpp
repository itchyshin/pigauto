// [[Rcpp::depends(RcppEigen)]]
#define EIGEN_DONT_PARALLELIZE
#include "coverage_build.h"
#include <RcppEigen.h>
#include <vector>
#include <stdexcept>
#include <atomic>
#include <thread>
#include <cmath>
using Eigen::MatrixXd;
using Eigen::VectorXd;

// The likelihood and scores of reml2_score() in src/tree_reml2.cpp (one row per species:
// Var(vec Y) = Sigma_P (x) R + Sigma_E (x) I, with errors of cells, their covariances within
// a species, and a design of the means), the same numbers to rounding, in less time:
//   - the small matrices of a step by plain loops, unrolled for 1 to 8 traits (plain loops in
//     place of matrix-library expressions also keep compilation small);
//   - one triangle of the crossproduct of [y, design];
//   - the work space is kept between calls; one log per step.
// See reml2_score() for the algebra; names follow it.

namespace {
const int MAXK = 16;                 // (more traits: reml2_score())
#define SZ(KK, n) ((KK) > 0 ? (KK) : (n))

// Lower Cholesky factor of the q x q matrix M (column by column) and M^-1; returns the
// product of the diagonal of the factor, or -1 when M is not positive definite.
template<int QQ> inline double chol_inv(const double* M, double* Mi, int qd) {
  const int q = SZ(QQ, qd); double L[MAXK * MAXK], Li[MAXK * MAXK], det = 1;
  for (int j = 0; j < q; ++j) {
    double s = M[j + q * j]; for (int l = 0; l < j; ++l) s -= L[j + q * l] * L[j + q * l];
    if (s <= 0) return -1;
    const double r = std::sqrt(s), ir = 1 / r; L[j + q * j] = r; det *= r;
    for (int i = j + 1; i < q; ++i) { double u = M[i + q * j]; for (int l = 0; l < j; ++l) u -= L[i + q * l] * L[j + q * l]; L[i + q * j] = u * ir; }
  }
  // inverse of the factor (lower), then M^-1 = Li' Li
  for (int j = 0; j < q; ++j) {
    Li[j + q * j] = 1 / L[j + q * j];
    for (int i = j + 1; i < q; ++i) { double u = 0; for (int l = j; l < i; ++l) u -= L[i + q * l] * Li[l + q * j]; Li[i + q * j] = u / L[i + q * i]; }
  }
  for (int j = 0; j < q; ++j) for (int i = j; i < q; ++i) {
    double u = 0; for (int l = i; l < q; ++l) u += Li[l + q * i] * Li[l + q * j];
    Mi[i + q * j] = u; Mi[j + q * i] = u;
  }
  return det;
}

static double chol_inv_any(const double* M, double* Mi, int q) {
  switch (q) {
    case 1: return chol_inv<1>(M, Mi, q); case 2: return chol_inv<2>(M, Mi, q); case 3: return chol_inv<3>(M, Mi, q); case 4: return chol_inv<4>(M, Mi, q);
    case 5: return chol_inv<5>(M, Mi, q); case 6: return chol_inv<6>(M, Mi, q); case 7: return chol_inv<7>(M, Mi, q); default: return chol_inv<0>(M, Mi, q);
  }
}

// Work space, kept between passes: `home` for R's own thread; every other thread makes its own. (No thread_local:
// on Windows, R can crash when a thread ends that has such an object to clean up.)
// alone: R may be asked for a user's interrupt (from its own thread only).
struct Work { std::vector<double> store, inv, G, T, U, R, FS; std::vector<char> has; bool alone = true;
  void look() const { if (alone) Rcpp::checkUserInterrupt(); } };
static Work home;

struct Tree { int n, k, N, r_x; const double *y, *nz, *nf, *X, *edge, *depth; const int *parent, *child; };

// Returns minus the restricted log-likelihood; with !value also its scores for the factor A of the
// tree covariance and for the non-tree covariance E, and (mu, var not null) the means of the cells; with
// full also the variances of the hidden cells, as reml2_core() with predict (errors of cells apart).
template<int KK> static double core(const Tree& tr, const double* A, const double* E, bool value,
                                    double* gradA, double* gradE_out, VectorXd& beta, double* mu, double* var, bool full, Work& ws) {
  const int n = tr.n, k = SZ(KK, tr.k), N = tr.N, r_x = tr.r_x, km = k * r_x, p = km + 1, w = p + k, kk = k * k, kw = k * w;
  const bool block = tr.nf != 0;
  const double* yp = tr.y; const double* nz = tr.nz; const double* nf = tr.nf; const double* Xp = tr.X;
  const int* parent = tr.parent; const int* child = tr.child; const double* edge = tr.edge; const double* depth = tr.depth;
  double Sp[MAXK * MAXK];
  for (int j = 0; j < k; ++j) for (int i = 0; i < k; ++i) { double s = 0; for (int l = 0; l < k; ++l) s += A[i + k * l] * A[j + k * l]; Sp[i + k * j] = s; }
  ws.store.assign((size_t) (N - n) * kw, 0.0); ws.has.assign(N, 0); ws.G.assign((size_t) p * p, 0.0); ws.T.resize(kw);
  if (ws.inv.size() < (size_t) n * kk) ws.inv.resize((size_t) n * kk);
  double* store = ws.store.data(); double* G = ws.G.data(); double* T = ws.T.data(); double* inv = ws.inv.data(); char* has = ws.has.data();
  double logdet = 0, det = 1; int count = 0, q = 0, obs[MAXK], mis[MAXK];
  double M[MAXK * MAXK], Mi[MAXK * MAXK], FS[MAXK * MAXK], s[MAXK], My[MAXK], B[MAXK * MAXK], Bi[MAXK * MAXK];
  #define DET(x) { det *= (x); if (!(det > 1e-100 && det < 1e100)) { logdet += 2 * std::log(det); det = 1; } }
  ws.look();
  for (int e = N - 2; e >= 0; --e) {
    if (e % 4096 == 0) ws.look();
    const int a = parent[e] - 1, b = child[e] - 1;
    if (a < n || a >= N || b < 0 || b >= N || !(edge[e] >= 0)) throw std::runtime_error("Invalid tree edge");
    const double t = edge[e]; double* Ma = store + (size_t) (a - n) * kw;
    if (b < n) {
      const double d = depth[b], d2 = d * d;
      if (!(d > 0)) throw std::runtime_error("Invalid tip depth");
      q = 0; for (int j = 0; j < k; ++j) if (std::isfinite(yp[b + (size_t) n * j])) obs[q++] = j;
      if (!q) continue;
      for (int h = 0; h < q; ++h) {
        for (int i = 0; i < q; ++i) M[i + q * h] = d2 * E[obs[i] + k * obs[h]] + t * Sp[obs[i] + k * obs[h]];
        if (block) for (int i = 0; i < q; ++i) if (i != h) M[i + q * h] += d2 * nf[b + (size_t) n * (obs[i] + k * obs[h])];
        M[h + q * h] += d2 * nz[b + (size_t) n * obs[h]];
      }
      const double dl = (q == k) ? chol_inv<KK>(M, Mi, q) : chol_inv_any(M, Mi, q);
      if (dl < 0) throw std::runtime_error("Singular non-tree covariance");
      DET(dl); logdet -= 2 * q * std::log(d); count += q;
      std::copy(Mi, Mi + q * q, inv + (size_t) b * kk);
      for (int i = 0; i < q; ++i) s[i] = d * yp[b + (size_t) n * obs[i]];
      // FS = M^-1 F, F = rows of A of the measured traits
      for (int j = 0; j < k; ++j) for (int i = 0; i < q; ++i) { double u = 0; for (int h = 0; h < q; ++h) u += Mi[i + q * h] * A[obs[h] + k * j]; FS[i + q * j] = u; }
      double g00 = 0;
      for (int i = 0; i < q; ++i) { double u = 0; for (int h = 0; h < q; ++h) u += Mi[i + q * h] * s[h]; My[i] = u; g00 += s[i] * u; }
      G[0] += g00;
      for (int j = 0; j < k; ++j) { double u = 0; for (int i = 0; i < q; ++i) u += FS[i + q * j] * s[i]; Ma[j] += u; }
      double* Ja = Ma + k * p;
      for (int j2 = 0; j2 < k; ++j2) for (int j = 0; j < k; ++j) { double u = 0; for (int i = 0; i < q; ++i) u += A[obs[i] + k * j] * FS[i + q * j2]; Ja[j + k * j2] += u; }
      for (int i = 0; i < q; ++i) for (int c = 0; c < r_x; ++c) {
        const int at = 1 + obs[i] * r_x + c; const double x = d * Xp[b + (size_t) n * c];
        double* col = Ma + k * at; for (int j = 0; j < k; ++j) col[j] += x * FS[i + q * j];
        G[at] += x * My[i];
        for (int h = 0; h < q; ++h) for (int c2 = 0; c2 < r_x; ++c2) G[at + (size_t) p * (1 + obs[h] * r_x + c2)] += x * d * Xp[b + (size_t) n * c2] * Mi[i + q * h];
      }
      has[a] = 1;
    } else if (has[b]) {
      double* Mb = store + (size_t) (b - n) * kw; const double* Jb = Mb + k * p;
      for (int j = 0; j < kk; ++j) B[j] = t * Jb[j];
      for (int j = 0; j < k; ++j) B[j * (k + 1)] += 1;
      const double dl = chol_inv<KK>(B, Bi, k);
      if (dl < 0) throw std::runtime_error("Singular branch covariance");
      DET(dl);
      for (int c = 0; c < w; ++c) { const double* x = Mb + k * c; double* o = T + k * c;      // (sums of columns: Bi is symmetric)
        for (int i = 0; i < k; ++i) o[i] = 0;
        for (int l = 0; l < k; ++l) { const double f = x[l]; const double* bl = Bi + k * l; for (int i = 0; i < k; ++i) o[i] += f * bl[i]; } }
      for (int c = 0; c < p; ++c) { const double* tc = T + k * c; double* g = G + (size_t) p * c;
        for (int r = c; r < p; ++r) { const double* hr = Mb + k * r; double u = 0; for (int i = 0; i < k; ++i) u += hr[i] * tc[i]; g[r] -= t * u; } }
      for (int j = 0; j < kw; ++j) { Mb[j] = T[j]; Ma[j] += T[j]; }
      has[a] = 1;
    }
  }
  logdet += 2 * std::log(det);
  // The means. (Of the crossproduct, column 0 and the triangle below the diagonal are complete.)
  MatrixXd Gb(km, km); VectorXd g0(km);
  for (int c = 0; c < km; ++c) { g0(c) = G[1 + c]; for (int r = c; r < km; ++r) { Gb(r, c) = G[1 + r + (size_t) p * (1 + c)]; Gb(c, r) = Gb(r, c); } }
  for (int j = 0; j < k; ++j) for (int c = 1; c < r_x; ++c) Gb(j * r_x + c, j * r_x + c) += 1 / 6.25;
  Eigen::LLT<MatrixXd> cG(Gb);
  if (cG.info() != Eigen::Success) throw std::runtime_error("Unidentified trait means");
  beta = cG.solve(g0);
  logdet += 2 * cG.matrixLLT().diagonal().array().log().sum();
  const double objective = .5 * (logdet + G[0] - g0.dot(beta) + (count - km) * std::log(2 * std::acos(-1.0)));
  if (value) return objective;
  // c c' + V = turn turn', V the covariance of the means. Column 0 of turn is (1, -beta);
  // below row 0 its other columns are the inverse of the upper factor: zero below the diagonal.
  MatrixXd turn_ = MatrixXd::Zero(p, p);
  turn_(0, 0) = 1; turn_.col(0).tail(km) = -beta;
  turn_.bottomRightCorner(km, km) = MatrixXd(cG.matrixU().solve(MatrixXd::Identity(km, km)));
  const double* turn = turn_.data();
  double score[MAXK * MAXK], gradE[MAXK * MAXK], gradP[MAXK * MAXK], KJ[MAXK * MAXK], Jb[MAXK * MAXK];
  for (int j = 0; j < kk; ++j) score[j] = gradE[j] = gradP[j] = 0;
  if (mu) { std::copy(yp, yp + (size_t) n * k, mu); std::fill(var, var + (size_t) n * k, 0.0); }
  ws.U.resize((size_t) k * p); ws.R.resize((size_t) k * p); ws.FS.resize(kw);
  double* U = ws.U.data(); double* R = ws.R.data(); double* FSa = ws.FS.data();
  // Downward: each block becomes [responses, turned | conditional covariance].
  std::fill(store, store + kw, 0.0);
  for (int e = 0; e < N - 1; ++e) {
    if (e % 4096 == 0) ws.look();
    const int a = parent[e] - 1, b = child[e] - 1; const double t = edge[e];
    const double* Sa = store + (size_t) (a - n) * kw;
    if (b >= n) {
      double* Mb = store + (size_t) (b - n) * kw;
      if (!has[b]) { std::copy(Sa, Sa + kw, Mb); for (int j = 0; j < k; ++j) Mb[k * p + j * (k + 1)] += t; continue; }
      std::copy(Mb + k * p, Mb + kw, Jb);
      // U = responses of b turned
      { const double* h0 = Mb; double* u0 = U;
        for (int i = 0; i < k; ++i) u0[i] = h0[i];
        for (int r = 1; r < p; ++r) { const double f = turn[r]; const double* hr = Mb + k * r; for (int i = 0; i < k; ++i) u0[i] += f * hr[i]; }
        for (int c = 1; c < p; ++c) { double* uc = U + k * c; for (int i = 0; i < k; ++i) uc[i] = 0;
          const double* tc = turn + (size_t) p * c;
          for (int r = 1; r <= c; ++r) { const double f = tc[r]; const double* hr = Mb + k * r; for (int i = 0; i < k; ++i) uc[i] += f * hr[i]; } } }
      // T = Jb Sa
      for (int c = 0; c < w; ++c) { const double* x = Sa + k * c; double* o = T + k * c;
        for (int i = 0; i < k; ++i) o[i] = 0;
        for (int l = 0; l < k; ++l) { const double f = x[l]; const double* jl = Jb + k * l; for (int i = 0; i < k; ++i) o[i] += f * jl[i]; } }
      for (int j = 0; j < k * p; ++j) U[j] -= T[j];
      const double* TJ = T + k * p;
      for (int j = 0; j < k; ++j) { double* o = KJ + k * j; for (int i = 0; i < k; ++i) o[i] = 0;
        for (int l = 0; l < k; ++l) { const double f = Jb[l + k * j]; const double* tl = TJ + k * l; for (int i = 0; i < k; ++i) o[i] += f * tl[i]; } }
      for (int c = 0; c < p; ++c) { const double* uc = U + k * c; for (int j = 0; j < k; ++j) { const double f = t * uc[j]; for (int i = 0; i < k; ++i) score[i + k * j] += f * uc[i]; } }
      for (int j = 0; j < kk; ++j) score[j] += t * (KJ[j] - Jb[j]);
      for (int j = 0; j < k * p; ++j) Mb[j] = Sa[j] + t * U[j];
      double* Jn = Mb + k * p; const double* SJ = Sa + k * p;
      for (int j = 0; j < k; ++j) for (int i = 0; i < k; ++i) Jn[i + k * j] = SJ[i + k * j] - t * (TJ[i + k * j] + TJ[j + k * i]) + (t * t) * (KJ[i + k * j] - Jb[i + k * j]);
      for (int j = 0; j < k; ++j) Jn[j * (k + 1)] += t;
      continue;
    }
    q = 0; int m = 0; for (int j = 0; j < k; ++j) if (std::isfinite(yp[b + (size_t) n * j])) obs[q++] = j; else mis[m++] = j;
    const double d = depth[b];
    if (q) {
      // Residual of the measured cells given the parent, its second moment, and the score for M:
      // 1/2 (M^-1 - M^-1 Q M^-1). R and FS: q rows, row i at [i + q * column].
      for (int c = 0; c < w; ++c) { const double* x = Sa + k * c; double* o = FSa + q * c;
        for (int i = 0; i < q; ++i) { double u = 0; const int oi = obs[i]; for (int l = 0; l < k; ++l) u += A[oi + k * l] * x[l]; o[i] = u; } }
      for (int c = 0; c < p; ++c) { double* rc = R + q * c; const double* tc = turn + (size_t) p * c; const double* fc = FSa + q * c;
        for (int i = 0; i < q; ++i) { double u = 0; const int base = 1 + obs[i] * r_x;
          for (int x = 0; x < r_x; ++x) u += Xp[b + (size_t) n * x] * tc[base + x];
          rc[i] = d * u - fc[i]; } }
      for (int i = 0; i < q; ++i) R[i] += d * yp[b + (size_t) n * obs[i]];
      // Mi = R R' + FS[, J] Z'
      for (int h = 0; h < q; ++h) for (int i = 0; i < q; ++i) { double u = 0; const double* fj = FSa + q * p; const int oh = obs[h];
        for (int l = 0; l < k; ++l) u += fj[i + q * l] * A[oh + k * l]; Mi[i + q * h] = u; }
      for (int c = 0; c < p; ++c) { const double* rc = R + q * c; for (int h = 0; h < q; ++h) { const double f = rc[h]; for (int i = 0; i < q; ++i) Mi[i + q * h] += f * rc[i]; } }
      const double* Mv = inv + (size_t) b * kk;
      // g = Mi M^-1; Mi <- .5 M^-1 - .5 M^-1 g
      for (int h = 0; h < q; ++h) for (int i = 0; i < q; ++i) { double u = 0; for (int l = 0; l < q; ++l) u += Mi[i + q * l] * Mv[l + q * h]; M[i + q * h] = u; }
      for (int h = 0; h < q; ++h) for (int i = 0; i < q; ++i) { double u = 0; for (int l = 0; l < q; ++l) u += Mv[i + q * l] * M[l + q * h]; Mi[i + q * h] = .5 * Mv[i + q * h] - .5 * u; }
      for (int i = 0; i < q; ++i) { double u = 0; for (int l = 0; l < q; ++l) u += Mv[i + q * l] * R[l]; s[i] = u; }
      for (int h = 0; h < q; ++h) for (int i = 0; i < q; ++i) { gradE[obs[i] + k * obs[h]] += d * d * Mi[i + q * h]; gradP[obs[i] + k * obs[h]] += t * Mi[i + q * h]; }
      if (mu) for (int i = 0; i < q; ++i) {
        const double v = nz[b + (size_t) n * obs[i]];
        if (!(v > 0)) continue;
        // y minus the conditional mean of its error; Nb = covariance of the errors of this species.
        double e1 = 0, e2 = 0;
        for (int h = 0; h < q; ++h) {
          const double nh = h == i ? v : (block ? nf[b + (size_t) n * (obs[i] + k * obs[h])] : 0.0); if (nh == 0) continue;
          e1 += nh * s[h];
          for (int l = 0; l < q; ++l) { const double nl = l == i ? v : (block ? nf[b + (size_t) n * (obs[i] + k * obs[l])] : 0.0); if (nl != 0) e2 += nh * nl * (2 * Mi[h + q * l] + s[h] * s[l]); }
        }
        mu[b + (size_t) n * obs[i]] = yp[b + (size_t) n * obs[i]] - d * e1;
        var[b + (size_t) n * obs[i]] = v - d * d * e2;
      }
    }
    if (mu && full && m) {
      // Variance of the hidden cells (as in reml2_core()): the state of the tip given everything has covariance
      // Jb = t B + B Ja B', B = I - t F' M^-1 F, and turned responses Sa + t F' M^-1 R. A hidden trait is its mean +
      // state / depth + the regression of its error on the errors of the measured traits of the species.
      const double d2 = d * d; const double* Ja = Sa + k * p; const double* Mv = inv + (size_t) b * kk;
      double T1[MAXK * MAXK], Bb[MAXK * MAXK], T2[MAXK * MAXK], Jb2[MAXK * MAXK], Si[MAXK * MAXK], Bm[MAXK * MAXK], Qr[MAXK];
      for (int j = 0; j < k; ++j) for (int i = 0; i < q; ++i) { double u = 0; for (int h = 0; h < q; ++h) u += Mv[i + q * h] * A[obs[h] + k * j]; T1[i + q * j] = u; }
      for (int j2 = 0; j2 < k; ++j2) for (int j = 0; j < k; ++j) { double u = 0; for (int i = 0; i < q; ++i) u += A[obs[i] + k * j] * T1[i + q * j2]; Bb[j + k * j2] = (j == j2 ? 1.0 : 0.0) - t * u; }
      for (int j = 0; j < k; ++j) for (int i = 0; i < k; ++i) { double u = 0; for (int l = 0; l < k; ++l) u += Bb[i + k * l] * Ja[l + k * j]; T2[i + k * j] = u; }
      for (int j = 0; j < k; ++j) for (int i = 0; i < k; ++i) { double u = t * Bb[i + k * j]; for (int l = 0; l < k; ++l) u += T2[i + k * l] * Bb[j + k * l]; Jb2[i + k * j] = u; }
      if (q) {
        for (int h = 0; h < q; ++h) { for (int i = 0; i < q; ++i) M[i + q * h] = d2 * E[obs[i] + k * obs[h]]; M[h + q * h] += d2 * nz[b + (size_t) n * obs[h]]; }
        if (chol_inv_any(M, Si, q) < 0) throw std::runtime_error("Singular non-tree covariance");
        for (int h = 0; h < q; ++h) for (int i = 0; i < m; ++i) { double u = 0; for (int l = 0; l < q; ++l) u += E[mis[i] + k * obs[l]] * Si[l + q * h]; Bm[i + m * h] = d2 * u; }
      }
      for (int i = 0; i < m; ++i) {
        const int j = mis[i]; double cii = E[j + k * j], quad = 0, s2 = 0;
        for (int l = 0; l < k; ++l) { double u = A[j + k * l]; for (int h = 0; h < q; ++h) u -= Bm[i + m * h] * A[obs[h] + k * l]; Qr[l] = u; }
        for (int h = 0; h < q; ++h) cii -= Bm[i + m * h] * E[obs[h] + k * j];
        for (int l2 = 0; l2 < k; ++l2) { double u = 0; for (int l = 0; l < k; ++l) u += Jb2[l + k * l2] * Qr[l]; quad += u * Qr[l2]; }
        for (int c = 1; c < p; ++c) {
          const double* tc = turn + (size_t) p * c; double val = 0, xj = 0;
          for (int l = 0; l < k; ++l) { double hb = Sa[l + k * c]; for (int i2 = 0; i2 < q; ++i2) hb += t * T1[i2 + q * l] * R[i2 + q * c]; val += Qr[l] * hb; }
          for (int x = 0; x < r_x; ++x) xj += Xp[b + (size_t) n * x] * tc[1 + j * r_x + x];
          for (int h = 0; h < q; ++h) { double xh = 0; for (int x = 0; x < r_x; ++x) xh += Xp[b + (size_t) n * x] * tc[1 + obs[h] * r_x + x]; xj -= Bm[i + m * h] * xh; }
          val = val / d - xj; s2 += val * val;
        }
        var[b + (size_t) n * j] = cii + quad / d2 + s2;
      }
    }
    if (mu) for (int i = 0; i < m; ++i) {
      const int j = mis[i]; double u = 0;
      for (int l = 0; l < k; ++l) u += A[j + k * l] * Sa[l];
      u /= d;
      for (int c = 0; c < r_x; ++c) u += Xp[b + (size_t) n * c] * beta(j * r_x + c);
      for (int h = 0; h < q; ++h) u += (d * E[j + k * obs[h]] + t / d * Sp[j + k * obs[h]]) * s[h];
      mu[b + (size_t) n * j] = u;
    }
  }
  // grad = 2 gradP A - A'^-1 score (A lower triangular: solve from the last row up)
  for (int j = 0; j < k; ++j) for (int i = k - 1; i >= 0; --i) {
    double u = score[i + k * j]; for (int l = i + 1; l < k; ++l) u -= A[l + k * i] * score[l + k * j];
    score[i + k * j] = u / A[i + k * i]; }
  for (int j = 0; j < k; ++j) for (int i = 0; i < k; ++i) { double u = 0; for (int l = 0; l < k; ++l) u += gradP[i + k * l] * A[l + k * j]; gradA[i + k * j] = 2 * u - score[i + k * j]; }
  std::copy(gradE, gradE + kk, gradE_out);
  return objective;
}
static double core_any(const Tree& tr, const double* A, const double* E, bool value, double* gradA, double* gradE, VectorXd& beta, double* mu, double* var, bool full, Work& ws) {
  switch (tr.k) {
    case 1: return core<1>(tr, A, E, value, gradA, gradE, beta, mu, var, full, ws); case 2: return core<2>(tr, A, E, value, gradA, gradE, beta, mu, var, full, ws);
    case 3: return core<3>(tr, A, E, value, gradA, gradE, beta, mu, var, full, ws); case 4: return core<4>(tr, A, E, value, gradA, gradE, beta, mu, var, full, ws);
    case 5: return core<5>(tr, A, E, value, gradA, gradE, beta, mu, var, full, ws); case 6: return core<6>(tr, A, E, value, gradA, gradE, beta, mu, var, full, ws);
    case 7: return core<7>(tr, A, E, value, gradA, gradE, beta, mu, var, full, ws); case 8: return core<8>(tr, A, E, value, gradA, gradE, beta, mu, var, full, ws);
    default: return core<0>(tr, A, E, value, gradA, gradE, beta, mu, var, full, ws);
  }
}
}  // namespace

// As tree_reml2_score_cpp(), for up to 16 traits. With full (and no nfull) also the variances of the hidden cells:
// then mu and var are those of tree_reml2_design_cpp() with predict.
// [[Rcpp::export]]
Rcpp::List tree_score_fast_cpp(Eigen::Map<Eigen::MatrixXd> y, Eigen::Map<Eigen::MatrixXd> A, Eigen::Map<Eigen::MatrixXd> E,
                               Eigen::Map<Eigen::MatrixXd> noise, Eigen::Map<Eigen::MatrixXd> nfull, Eigen::Map<Eigen::MatrixXd> X,
                               Rcpp::IntegerVector parent, Rcpp::IntegerVector child, Rcpp::NumericVector edge, Rcpp::NumericVector depth,
                               bool value = false, bool full = false) {
  const int n = y.rows(), k = y.cols(), N = child.size() + 1; const bool block = nfull.rows() > 0;
  if (full && block) Rcpp::stop("the variances of hidden cells are not written for errors that go together");
  if (k > MAXK) Rcpp::stop("too many traits");
  if (n < 2 || k < 1 || N <= n || A.rows() != k || A.cols() != k || E.rows() != k || E.cols() != k || noise.rows() != n || noise.cols() != k ||
      (block && (nfull.rows() != n || nfull.cols() != k * k)) || X.rows() != n || X.cols() < 1 || parent.size() != N - 1 || edge.size() != N - 1 || depth.size() != n)
    Rcpp::stop("Invalid tree likelihood dimensions");
  const Tree tr = {n, k, N, (int) X.cols(), y.data(), noise.data(), block ? nfull.data() : 0, X.data(), edge.begin(), depth.begin(), parent.begin(), child.begin()};
  VectorXd beta;
  if (value) return Rcpp::List::create(Rcpp::_["nll"] = core_any(tr, A.data(), E.data(), true, 0, 0, beta, 0, 0, false, home));
  Rcpp::NumericMatrix gA(k, k), gE(k, k), mu(n, k), var(n, k);
  const double nll = core_any(tr, A.data(), E.data(), false, gA.begin(), gE.begin(), beta, mu.begin(), var.begin(), full, home);
  return Rcpp::List::create(Rcpp::_["nll"] = nll, Rcpp::_["grad_A"] = gA, Rcpp::_["grad_E"] = gE, Rcpp::_["beta"] = beta,
                            Rcpp::_["mu"] = mu, Rcpp::_["var"] = var);
}

// ---- the target of the draws of the covariances, in C++ ----------------------------------
// What at_v() of .joint_pmm_tree_draws() computes with R code (coordinates, the two factors,
// the tree pass, the priors of .joint_pmm_tree(), the chain rule back): the same numbers.
// For measured traits (no classes), which is where every point is one tree pass.
namespace {
struct Target {
  int n, K, N, r_x, np; bool block, star;
  std::vector<double> y, nz, nf, X, edge, depth; std::vector<int> parent, child;
  // priors
  std::vector<int> pi, pj, inp; std::vector<double> way, off;     // pairs i < j
  int mode_a, mode_b;                  // total: 0 wide, 1 one spread, 2 mixture per pair; difference: 0 fixed SD, 1 one spread, 2 mixture
  double m_t, df_t, sd_gap, df_d, ridge, dfn, wb;
  std::vector<double> tau_t, tau_d, spreads, mix_tau, mix_w; MatrixXd weight;
  Tree tree() const { Tree t = {n, K, N, r_x, y.data(), nz.data(), block ? nf.data() : 0, X.data(), edge.data(), depth.data(), parent.data(), child.data()}; return t; }
};
inline int at_low(int i, int j, int K) { return j * K - j * (j - 1) / 2 + (i - j); }     // element (i, j), i >= j, of a lower triangle

// psi() of .joint_pmm_tree(): minus log density of e, value and derivative
static double psi(const VectorXd& e, const std::vector<double>& tau, double sd, double df, VectorXd& d) {
  const int m = e.size(); d.resize(m); double v = 0; bool na = false;
  for (size_t i = 0; i < tau.size(); ++i) if (ISNAN(tau[i])) na = true;
  for (int i = 0; i < m; ++i) {
    const double t = tau.size() == 1 ? tau[0] : tau[i];
    if (na) { v += e(i) * e(i) / (2 * sd * sd); d(i) = e(i) / (sd * sd); }
    else if (!R_FINITE(df)) { v += e(i) * e(i) / (2 * t * t); d(i) = e(i) / (t * t); }
    else { const double t2 = df * t * t; v += 0.5 * (df + 1) * log1p(e(i) * e(i) / t2); d(i) = (df + 1) * e(i) / (t2 + e(i) * e(i)); }
  }
  return v;
}
struct Zm { VectorXd d, z; MatrixXd r; };
static void zmat(const MatrixXd& S, const Target& T, Zm& o) {
  const int K = T.K; o.d = S.diagonal().array().sqrt(); o.r.resize(K, K); o.z.resize(T.pi.size());
  for (int j = 0; j < K; ++j) for (int i = 0; i < K; ++i) o.r(i, j) = std::min(std::max(S(i, j) / (o.d(i) * o.d(j)), -1 + 1e-10), 1 - 1e-10);
  for (size_t h = 0; h < T.pi.size(); ++h) o.z(h) = atanh(o.r(T.pi[h], T.pj[h]));
}
static MatrixXd zgrad(const Zm& zm, const VectorXd& dz, const Target& T) {
  const int K = T.K; MatrixXd W = MatrixXd::Zero(K, K), G(K, K);
  for (size_t h = 0; h < T.pi.size(); ++h) { const double r = zm.r(T.pi[h], T.pj[h]); W(T.pi[h], T.pj[h]) = W(T.pj[h], T.pi[h]) = dz(h) / (1 - r * r); }
  for (int j = 0; j < K; ++j) for (int i = 0; i < K; ++i) G(i, j) = 0.5 * W(i, j) / (zm.d(i) * zm.d(j));
  for (int i = 0; i < K; ++i) { double s = 0; for (int j = 0; j < K; ++j) s += W(i, j) * zm.r(i, j); G(i, i) = -s / (2 * zm.d(i) * zm.d(i)); }
  return G;
}
static bool off_edge(const MatrixXd& S, const Zm& zm, double ridge, double df, double& v, MatrixXd& g) {
  const int K = S.rows(); Eigen::LLT<MatrixXd> l(S); if (l.info() != Eigen::Success) return false;
  const MatrixXd Si = l.solve(MatrixXd::Identity(K, K)); const VectorXd d2 = zm.d.array().square(), di = Si.diagonal();
  v = 0; for (int i = 0; i < K; ++i) v += ridge * d2(i) * di(i) + df * std::log(d2(i) * di(i));
  g = -ridge * (Si * d2.asDiagonal() * Si) - df * (Si * di.cwiseInverse().asDiagonal() * Si);
  for (int i = 0; i < K; ++i) g(i, i) += ridge * di(i) + df / d2(i);
  return true;
}
// Minus log prior and its derivatives with respect to the two covariances: prior() of .joint_pmm_tree().
static bool prior(const Target& T, const MatrixXd& Sp, const MatrixXd& Sr, double& v, MatrixXd& gp, MatrixXd& gr) {
  const int K = T.K; v = 0; gp = MatrixXd::Zero(K, K); gr = gp;
  if (K < 2) return true;
  Zm zp, zr, zt; zmat(Sp, T, zp); zmat(Sr, T, zr); zmat(Sp + Sr, T, zt);
  const int np = T.pi.size(); int m = 0; for (int h = 0; h < np; ++h) m += T.inp[h];
  VectorXd ea(m), eb(m), da, db; std::vector<int> at(m);
  for (int h = 0, i = 0; h < np; ++h) if (T.inp[h]) {
    at[i] = h; eb(i) = zp.z(h) - zr.z(h);
    ea(i) = T.mode_a == 0 ? zt.z(h) : T.way[h] * zt.z(h) - T.off[h] - (T.mode_a == 1 ? T.m_t : 0.0); ++i; }
  double va = 0, vb = 0;
  if (T.mode_a == 0) { da = ea; va = 0.5 * ea.squaredNorm(); }
  else if (T.mode_a == 1) va = psi(ea, T.tau_t, 1.0, T.df_t, da);
  else {                                        // psi_pairs(): a mixture of normals for every pair
    const int S = T.spreads.size(); da.resize(m);
    for (int i = 0; i < m; ++i) {
      double top = R_NegInf, l[16], sq = 0, sd = 0;
      for (int s = 0; s < S; ++s) { l[s] = std::log(T.weight(i, s)) - std::log(T.spreads[s]) - ea(i) * ea(i) / (2 * T.spreads[s] * T.spreads[s]); if (l[s] > top) top = l[s]; }
      for (int s = 0; s < S; ++s) { const double q = std::exp(l[s] - top); sq += q; sd += q / (T.spreads[s] * T.spreads[s]); }
      va -= top + std::log(sq); da(i) = ea(i) * sd / sq;
    }
  }
  if (T.mode_b == 0) { std::vector<double> na(1, NA_REAL); vb = psi(eb, na, T.sd_gap, T.df_d, db); }
  else if (T.mode_b == 1) vb = psi(eb, T.tau_d, 0.5, T.df_d, db);
  else {                                        // psi_all(): one spread for all pairs, averaged over
    const int S = T.mix_tau.size(); std::vector<double> l(S); std::vector<VectorXd> d(S); double top = R_NegInf, sq = 0;
    for (int s = 0; s < S; ++s) { std::vector<double> t(1, T.mix_tau[s]); const double vs = psi(eb, t, 1.0, T.df_d, d[s]);
      l[s] = std::log(T.mix_w[s]) - m * std::log(T.mix_tau[s]) - vs; if (l[s] > top) top = l[s]; }
    db = VectorXd::Zero(m);
    for (int s = 0; s < S; ++s) { const double q = std::exp(l[s] - top); sq += q; db += q * d[s]; }
    vb = -top - std::log(sq); db /= sq;
  }
  VectorXd dzt = VectorXd::Zero(np), dzd = VectorXd::Zero(np);
  for (int i = 0; i < m; ++i) { dzt(at[i]) = (T.mode_a == 0 ? 1.0 : T.way[at[i]]) * da(i); dzd(at[i]) = db(i); }
  double v1, v2; MatrixXd g1, g2;
  if (!off_edge(Sp, zp, T.ridge, T.dfn, v1, g1) || !off_edge(Sr, zr, T.ridge, T.dfn, v2, g2)) return false;
  const MatrixXd gt = zgrad(zt, dzt, T);
  v = va + vb + v1 + v2; gp = gt + zgrad(zp, dzd, T) + g1; gr = gt + zgrad(zr, -dzd, T) + g2;
  return true;
}
// Log target at v (and its slope into g, when not null); R_NegInf where it is not defined.
// For the curvature: froz (not null) holds the scores of the likelihood for the two covariances (K x K each),
// and the likelihood is then taken as linear in the covariances with these scores, without a tree pass;
// cov (not null) receives the lower triangles of the two covariances, sc their scores from the tree pass.
static double target(const Target& T, const double* v, double* g, const double* froz = 0, double* cov = 0, double* sc = 0, Work& ws = home) {
  const int K = T.K, np = T.np, P = 2 * np; const double hp = 2 * std::atan(1.0);        // pi / 2
  double y[2 * MAXK * (MAXK + 1) / 2], x[2 * MAXK * (MAXK + 1) / 2], ls[MAXK], lc[MAXK], jac = 0;
  for (int i = 0; i < P; ++i) y[i] = v[i];
  for (int k = 0; k < K; ++k) {
    const int iP = at_low(k, k, K), iE = np + iP; const double t = v[iP], q = v[iE];
    ls[k] = std::log(std::sin(hp * R::pnorm(q, 0, 1, 1, 0))); lc[k] = std::log(std::sin(hp * R::pnorm(-q, 0, 1, 1, 0)));
    y[iP] = t / 2 + ls[k]; y[iE] = t / 2 + lc[k]; jac += R::dnorm(q, 0, 1, 1) - ls[k] - lc[k];
  }
  // rows of the two factors: log length and asinh(element / diagonal) to the elements
  double ssq[2 * MAXK];
  for (int part = 0; part < 2; ++part) for (int k = 0; k < K; ++k) {
    const int dgk = part * np + at_low(k, k, K); double s = 0, lch = 0;
    for (int j = 0; j < k; ++j) { const double u = y[part * np + at_low(k, j, K)], w = std::sinh(u); s += w * w; lch += std::log(std::cosh(u)); }
    const double d = y[dgk] - log1p(s) / 2; ssq[part * K + k] = s;
    jac += k * d + lch; x[dgk] = d;
    for (int j = 0; j < k; ++j) { const int o = part * np + at_low(k, j, K); x[o] = std::sinh(y[o]) * std::exp(d); }
  }
  for (int i = 0; i < P; ++i) if (!R_FINITE(x[i])) return R_NegInf;
  for (int part = 0; part < 2; ++part) for (int j = 0; j < K; ++j) for (int i = j; i < K; ++i) {
    const double u = x[part * np + at_low(i, j, K)];
    if (i == j ? (u < -15 || u > 6) : (u < -100 || u > 100)) return R_NegInf; }
  MatrixXd A = MatrixXd::Zero(K, K), C = A;
  for (int j = 0; j < K; ++j) for (int i = j; i < K; ++i) {
    A(i, j) = i == j ? std::exp(x[at_low(i, j, K)]) : x[at_low(i, j, K)]; C(i, j) = i == j ? std::exp(x[np + at_low(i, j, K)]) : x[np + at_low(i, j, K)]; }
  const MatrixXd Sp = A * A.transpose(), Sr = C * C.transpose();
  MatrixXd gA(K, K), gE(K, K); VectorXd beta; double nll;
  if (cov) for (int j = 0; j < K; ++j) for (int i = j; i < K; ++i) { cov[at_low(i, j, K)] = Sp(i, j); cov[np + at_low(i, j, K)] = Sr(i, j); }
  if (froz) {
    Eigen::Map<const MatrixXd> GP(froz, K, K), GE(froz + K * K, K, K);
    nll = (GP.array() * Sp.array()).sum() + (GE.array() * Sr.array()).sum(); gA = 2 * GP * A; gE = GE;
  } else {
    try { nll = core_any(T.tree(), A.data(), Sr.data(), g == 0, gA.data(), gE.data(), beta, 0, 0, false, ws); } catch (std::exception& e) { return R_NegInf; }
  }
  if (!R_FINITE(nll)) return R_NegInf;
  if (sc && g) { Eigen::Map<MatrixXd> GP(sc, K, K), GE(sc + K * K, K, K);
    GP = 0.5 * gA * A.inverse(); GP = (0.5 * (GP + GP.transpose())).eval(); GE = 0.5 * (gE + gE.transpose()); }
  double pv; MatrixXd gp, gr;
  if (!prior(T, Sp, Sr, pv, gp, gr)) return R_NegInf;
  double f = nll + pv, lref = 0;
  for (int k = 0; k < K; ++k) f += T.wb * (2 * std::log(Sp(k, k) + Sr(k, k)) - std::log(Sp(k, k)) - std::log(Sr(k, k)));
  for (int k = 0; k < K; ++k) lref -= k * (x[at_low(k, k, K)] + x[np + at_low(k, k, K)]);
  const bool one = K == 1 && !T.star; double e2 = 0;
  if (one) { e2 = std::exp(2 * x[0]) + std::exp(2 * x[1]); lref += x[0] + x[1] - std::log(e2); }
  if (!R_FINITE(f)) return R_NegInf;
  const double lp = -f + lref + jac;
  if (!g) return lp;
  for (int k = 0; k < K; ++k) { const double dp = Sp(k, k), dr = Sr(k, k); gp(k, k) += T.wb * (2 / (dp + dr) - 1 / dp); gr(k, k) += T.wb * (2 / (dp + dr) - 1 / dr); }
  const MatrixXd GA = gA + 2 * gp * A, GC = 2 * (gE + gr) * C;
  double gx[2 * MAXK * (MAXK + 1) / 2];
  for (int j = 0; j < K; ++j) for (int i = j; i < K; ++i) {
    const int h = at_low(i, j, K);
    gx[h] = -(i == j ? GA(i, j) * A(i, i) : GA(i, j)); gx[np + h] = -(i == j ? GC(i, j) * C(i, i) : GC(i, j));
    if (i == j) { gx[h] -= i; gx[np + h] -= i; } }
  if (one) { gx[0] += 1 - 2 * std::exp(2 * x[0]) / e2; gx[1] += 1 - 2 * std::exp(2 * x[1]) / e2; }
  for (int i = 0; i < P; ++i) if (!R_FINITE(gx[i])) return R_NegInf;
  // slope in y (score_y()), then in v (.share_score())
  for (int part = 0; part < 2; ++part) for (int k = 0; k < K; ++k) {
    const int dgk = part * np + at_low(k, k, K); double along = gx[dgk] + k;
    for (int j = 0; j < k; ++j) { const int o = part * np + at_low(k, j, K); along += x[o] * gx[o]; }
    for (int j = 0; j < k; ++j) { const int o = part * np + at_low(k, j, K); const double w = std::sinh(y[o]), ch = std::cosh(y[o]);
      g[o] = std::exp(x[dgk]) * ch * gx[o] - along * w * ch / (1 + ssq[part * K + k]) + std::tanh(y[o]); }
    g[dgk] = along;
  }
  for (int k = 0; k < K; ++k) {
    const int iP = at_low(k, k, K), iE = np + iP; const double q = v[iE], d = hp * R::dnorm(q, 0, 1, 0), s = std::exp(ls[k]), c = std::exp(lc[k]);
    const double gP = g[iP], gE2 = g[iE];
    g[iP] = (gP + gE2) / 2; g[iE] = d * (gP * c / s - gE2 * s / c) - q - d * (c / s - s / c);
  }
  return lp;
}
}  // namespace

// The data and priors of the target, read once. a: a list (see .joint_pmm_tree_draws()).
// [[Rcpp::export]]
SEXP tree_target_plan_cpp(Rcpp::List a) {
  Rcpp::NumericMatrix y = a["y"], nz = a["noise"], nf = a["nfull"], X = a["X"], w = a["weight"];
  Rcpp::IntegerVector parent = a["parent"], child = a["child"]; Rcpp::NumericVector edge = a["edge"], depth = a["depth"];
  Target* T = new Target; Rcpp::XPtr<Target> out(T, true);
  T->n = y.nrow(); T->K = y.ncol(); T->N = child.size() + 1; T->r_x = X.ncol(); T->block = nf.nrow() > 0; T->np = T->K * (T->K + 1) / 2;
  const int n = T->n, K = T->K;
  if (K > MAXK || n < 2 || K < 1 || T->N <= n || nz.nrow() != n || nz.ncol() != K || (T->block && (nf.nrow() != n || nf.ncol() != K * K)) || X.nrow() != n || T->r_x < 1 ||
      parent.size() != T->N - 1 || edge.size() != T->N - 1 || depth.size() != n) Rcpp::stop("Invalid tree likelihood dimensions");
  T->y.assign(y.begin(), y.end()); T->nz.assign(nz.begin(), nz.end()); T->nf.assign(nf.begin(), nf.end()); T->X.assign(X.begin(), X.end());
  T->parent.assign(parent.begin(), parent.end()); T->child.assign(child.begin(), child.end()); T->edge.assign(edge.begin(), edge.end()); T->depth.assign(depth.begin(), depth.end());
  T->star = Rcpp::as<bool>(a["star"]);
  for (int j = 1; j < K; ++j) for (int i = 0; i < j; ++i) { T->pi.push_back(i); T->pj.push_back(j); }
  const size_t npair = T->pi.size();
  T->inp = Rcpp::as<std::vector<int> >(a["inp"]); T->way = Rcpp::as<std::vector<double> >(a["way"]); T->off = Rcpp::as<std::vector<double> >(a["off"]);
  T->mode_a = Rcpp::as<int>(a["mode_a"]); T->mode_b = Rcpp::as<int>(a["mode_b"]);
  T->m_t = Rcpp::as<double>(a["m_t"]); T->df_t = Rcpp::as<double>(a["df_t"]); T->sd_gap = Rcpp::as<double>(a["sd_gap"]); T->df_d = Rcpp::as<double>(a["df_d"]);
  T->ridge = Rcpp::as<double>(a["ridge"]); T->dfn = Rcpp::as<double>(a["dfn"]); T->wb = Rcpp::as<double>(a["wb"]);
  T->tau_t = Rcpp::as<std::vector<double> >(a["tau_t"]); T->tau_d = Rcpp::as<std::vector<double> >(a["tau_d"]);
  T->spreads = Rcpp::as<std::vector<double> >(a["spreads"]); T->mix_tau = Rcpp::as<std::vector<double> >(a["mix_tau"]); T->mix_w = Rcpp::as<std::vector<double> >(a["mix_w"]);
  T->weight = Rcpp::as<MatrixXd>(w);
  size_t m = 0; for (size_t h = 0; h < T->inp.size(); ++h) m += T->inp[h] != 0;
  if (T->inp.size() != npair || T->way.size() != npair || T->off.size() != npair || (T->tau_t.size() != 1 && T->tau_t.size() != m) || (T->tau_d.size() != 1 && T->tau_d.size() != m) ||
      (T->mode_a == 2 && ((size_t) T->weight.rows() != m || (size_t) T->weight.cols() != T->spreads.size() || T->spreads.size() > 16)) || (T->mode_b == 2 && (T->mix_tau.empty() || T->mix_tau.size() != T->mix_w.size())))
    Rcpp::stop("Invalid priors of the target");
  return out;
}
// Log target at v and, with slope, its slope.
// [[Rcpp::export]]
Rcpp::List tree_target_cpp(SEXP plan, Rcpp::NumericVector v, bool slope = true) {
  Rcpp::XPtr<Target> T(plan);
  if (v.size() != 2 * T->np) Rcpp::stop("Invalid point");
  if (!slope) return Rcpp::List::create(Rcpp::_["lp"] = target(*T, v.begin(), 0));
  Rcpp::NumericVector g(v.size());
  const double lp = target(*T, v.begin(), g.begin());
  if (!R_FINITE(lp)) return Rcpp::List::create(Rcpp::_["lp"] = R_NegInf);
  return Rcpp::List::create(Rcpp::_["lp"] = lp, Rcpp::_["g"] = g);
}
// Log target at every row of V.
// [[Rcpp::export]]
Rcpp::NumericVector tree_target_many_cpp(SEXP plan, Rcpp::NumericMatrix V) {
  Rcpp::XPtr<Target> T(plan); const int m = V.nrow(), P = V.ncol();
  if (P != 2 * T->np) Rcpp::stop("Invalid points");
  Rcpp::NumericVector out(m); std::vector<double> v(P);
  for (int i = 0; i < m; ++i) {
    if (i % 64 == 0) Rcpp::checkUserInterrupt();
    for (int j = 0; j < P; ++j) v[j] = V(i, j);
    const double lp = target(*T, v.data(), 0); out[i] = R_FINITE(lp) ? lp : R_NegInf;
  }
  return out;
}

// Has the user asked to stop? Asked from R's own thread, without a jump out of the code around it.
static void ask(void*) { R_CheckUserInterrupt(); }
static bool stop_asked() { return R_ToplevelExec(ask, NULL) == FALSE; }

// One turn of Hamiltonian steps for every column of Z, in the coordinates z of v = m + C z.
// free    places of m in the coordinates of the plan (from 0); the others stay at 0
// d, B    added to the log target: d'z + z'Bz / 2 (no elements: nothing)
// Q, e, L momentum, step size and number of steps of every column; G: slope at Z (no columns: find it)
// Returned: z, q, slope g and log target lp at the end (-Inf when the way left the region where it is defined).
// The random numbers come from R, so the number of threads does not change the result.
// [[Rcpp::export]]
Rcpp::List tree_walk_cpp(SEXP plan, Rcpp::IntegerVector free, const Eigen::Map<Eigen::VectorXd> m, const Eigen::Map<Eigen::MatrixXd> C, Rcpp::NumericMatrix Z,
                         Rcpp::NumericMatrix Q, Rcpp::NumericVector e, Rcpp::IntegerVector L, Rcpp::NumericMatrix G,
                         const Eigen::Map<Eigen::VectorXd> d, const Eigen::Map<Eigen::MatrixXd> B, int threads) {
  Rcpp::XPtr<Target> ptr(plan); const Target& T = *ptr; const int p = m.size(), N = Z.ncol(), P = 2 * T.np;
  if (free.size() != p || C.rows() != p || C.cols() != p || Z.nrow() != p || Q.nrow() != p || Q.ncol() != N || e.size() != N || L.size() != N || (G.ncol() && (G.nrow() != p || G.ncol() != N)) ||
      (d.size() && (d.size() != p || B.rows() != p || B.cols() != p))) Rcpp::stop("sizes do not match");
  for (int i = 0; i < p; ++i) if (free[i] < 0 || free[i] >= P) Rcpp::stop("Invalid point");
  if (G.ncol()) for (int i = 0; i < N; ++i) if (L[i] < 1) Rcpp::stop("one step or more");      // (no value of the target without one)
  Rcpp::NumericMatrix z1(p, N), q1(p, N), g1(p, N); Rcpp::NumericVector lp(N);
  const int* fr = free.begin(); const int* Lp = L.begin(); const double *z0 = Z.begin(), *q0 = Q.begin(), *g0 = G.ncol() ? G.begin() : 0, *ep = e.begin();
  double *zo = z1.begin(), *qo = q1.begin(), *go = g1.begin(), *lo = lp.begin();
  std::atomic<int> next(0); std::atomic<bool> failed(false), halt(false);
  auto work = [&](bool own) { try { Work ws; ws.alone = false;
    std::vector<double> v(P, 0.0), h(P); VectorXd z, q, g(p), w(p), u(p);
    auto at = [&]() { w.noalias() = m + C * z; for (int i = 0; i < p; ++i) v[fr[i]] = w(i);
      const double l = target(T, v.data(), h.data(), 0, 0, 0, ws); if (!std::isfinite(l)) { g.setZero(); return -std::numeric_limits<double>::infinity(); }
      for (int i = 0; i < p; ++i) u(i) = h[fr[i]]; g.noalias() = C.transpose() * u;
      if (!d.size()) return l;
      w.noalias() = B * z; g += d + w; return l + z.dot(d) + z.dot(w) / 2; };
    for (int i; !failed && !halt && (i = next++) < N; ) {
      if (own && stop_asked()) { halt = true; break; }
      const size_t a = (size_t) p * i; z = Eigen::Map<const VectorXd>(z0 + a, p); q = Eigen::Map<const VectorXd>(q0 + a, p); double l = 0;
      if (g0) g = Eigen::Map<const VectorXd>(g0 + a, p); else l = at();
      for (int s = 0; s < Lp[i] && std::isfinite(l); ++s) { q += ep[i] / 2 * g; z += ep[i] * q; l = at(); q += ep[i] / 2 * g; }
      std::copy(z.data(), z.data() + p, zo + a); std::copy(q.data(), q.data() + p, qo + a); std::copy(g.data(), g.data() + p, go + a); lo[i] = l;
    } } catch (...) { failed = true; } };
  std::vector<std::thread> t; for (int k = 1; k < std::min(threads, N); ++k) { try { t.emplace_back(work, false); } catch (...) { break; } }
  work(true); for (auto& k : t) k.join();
  if (halt) throw Rcpp::internal::InterruptedException();
  if (failed) Rcpp::stop("the draws ran out of memory");
  return Rcpp::List::create(Rcpp::_["z"] = z1, Rcpp::_["q"] = q1, Rcpp::_["g"] = g1, Rcpp::_["lp"] = lp);
}

// (in ep_sweep.cpp)
void tn_moments(double m, double s, double lo, double hi, double& logZ, double& mean, double& var);

// The sweeps of ep_sweeps_cpp() (src/ep_sweep.cpp: the same steps, and the meaning of the arguments) for several covariances
// at once, each in a thread of its own: A, E: one matrix for each, column by column; tau, nu: a column of sites for each.
// Nothing is shared between the points, so the number of threads does not change the result. Up to 16 traits.
// Returned for each: nll (NA when the sites did not settle), grad_A and grad_E (a column each), tau, nu, passes.
// [[Rcpp::export]]
Rcpp::List ep_sweeps_many_cpp(const Eigen::Map<Eigen::MatrixXd> y, const Eigen::Map<Eigen::MatrixXd> A, const Eigen::Map<Eigen::MatrixXd> E,
                              const Eigen::Map<Eigen::MatrixXd> noise, const Eigen::Map<Eigen::MatrixXd> nfull, const Eigen::Map<Eigen::MatrixXd> X,
                              Rcpp::IntegerVector parent, Rcpp::IntegerVector child, Rcpp::NumericVector edge, Rcpp::NumericVector depth,
                              Rcpp::IntegerVector cell, Rcpp::NumericVector lo, Rcpp::NumericVector hi,
                              const Eigen::Map<Eigen::MatrixXd> tau, const Eigen::Map<Eigen::MatrixXd> nu,
                              int sweeps, double damp0, int keep, double near, int threads) {
  const int n = y.rows(), k = y.cols(), N = child.size() + 1, S = cell.size(), P = A.cols(); const bool block = nfull.rows() > 0;
  if (k > MAXK) Rcpp::stop("too many traits");
  if (n < 2 || k < 1 || N <= n || A.rows() != k * k || E.rows() != k * k || E.cols() != P || noise.rows() != n || noise.cols() != k ||
      (block && (nfull.rows() != n || nfull.cols() != k * k)) || X.rows() != n || X.cols() < 1 || parent.size() != N - 1 || edge.size() != N - 1 || depth.size() != n)
    Rcpp::stop("Invalid tree likelihood dimensions");
  if (lo.size() != S || hi.size() != S || tau.rows() != S || nu.rows() != S || tau.cols() != P || nu.cols() != P) Rcpp::stop("Invalid sites");
  for (int i = 0; i < S; ++i) if (cell[i] < 1 || cell[i] > n * (double) k) Rcpp::stop("Invalid sites");
  const int *cl = cell.begin(), *pa = parent.begin(), *ch = child.begin(); const double *lw = lo.begin(), *up = hi.begin(), *ed = edge.begin(), *de = depth.begin();
  Rcpp::NumericVector nll(P, NA_REAL); Rcpp::IntegerVector passes(P); Rcpp::NumericMatrix gA(k * k, P), gE(k * k, P), t_(S, P), q_(S, P);
  double *nl = nll.begin(), *ga = gA.begin(), *ge = gE.begin(), *to = t_.begin(), *qo = q_.begin(); int* ps = passes.begin();
  std::atomic<int> next(0); std::atomic<bool> failed(false), halt(false);
  auto work = [&](bool own) { try {
    Work ws; ws.alone = false; MatrixXd Y = y, V = noise, mu(n, k), var(n, k); VectorXd x(2 * S), fr(2 * S), w(2 * S), m(S), v(S), z(S), beta;
    const Tree tr = {n, k, N, (int) X.cols(), Y.data(), V.data(), block ? nfull.data() : 0, X.data(), ed, de, pa, ch};
    for (int h; !failed && !halt && (h = next++) < P; ) {
      x.head(S) = tau.col(h); x.tail(S) = nu.col(h); double damp = damp0, best = std::numeric_limits<double>::infinity();
      std::vector<VectorXd> Z, F;                      // the last sites and their steps
      for (int sweep = 0; sweep < sweeps && !halt; ++sweep) {
        if (own && stop_asked()) { halt = true; break; }
        for (int i = 0; i < S; ++i) { Y(cl[i] - 1) = x(S + i) / x(i); V(cl[i] - 1) = 1 / x(i); }
        ++ps[h]; double l;
        try { l = core_any(tr, A.data() + (size_t) k * k * h, E.data() + (size_t) k * k * h, false, ga + (size_t) k * k * h, ge + (size_t) k * k * h, beta, mu.data(), var.data(), false, ws); }
        catch (std::runtime_error&) { break; }
        double size = 0; bool finite = true;
        for (int i = 0; i < S; ++i) {
          const double t = x(i), q = x(S + i), vi = var(cl[i] - 1), tc = 1 / vi - t; const bool ok = std::isfinite(tc) && tc > 1e-8;    // the cell without its own site
          v(i) = ok ? 1 / tc : 1; m(i) = ok ? v(i) * (mu(cl[i] - 1) / vi - q) : 0;
          double mean, va; w(i) = v(i); w(S + i) = std::sqrt(v(i)); tn_moments(m(i), w(S + i), lw[i], up[i], z(i), mean, va);
          const double tn = 1 / va - 1 / v(i); fr(i) = (tn < 1e-8 ? 1e-8 : tn) - t; fr(S + i) = mean / va - m(i) / v(i) - q;
          const double a = std::fabs(fr(i) * w(i)), b = std::fabs(fr(S + i) * w(S + i));
          if (!std::isfinite(a) || !std::isfinite(b)) finite = false;
          size = std::max(size, std::max(a, b));
        }
        if (!finite) break;
        if (size < near) {
          long double gain = 0; for (int i = 0; i < S; ++i) gain += z(i) - R::dnorm(x(S + i) / x(i), m(i), std::sqrt(v(i) + 1 / x(i)), 1);
          nl[h] = l - (double) gain; break;
        }
        if (size > 2 * best) { Z.clear(); F.clear(); best = size; damp = std::max(damp / 2, 0.05); } else best = std::min(best, size);
        Z.push_back(x); F.push_back(fr); if ((int) Z.size() > keep) { Z.erase(Z.begin()); F.erase(F.begin()); }
        VectorXd step = damp * fr; const int c = (int) Z.size() - 1;
        if (c > 0) {
          MatrixXd dF(2 * S, c), dZ(2 * S, c); for (int j = 0; j < c; ++j) { dF.col(j) = F[j + 1] - F[j]; dZ.col(j) = Z[j + 1] - Z[j]; }
          Eigen::ColPivHouseholderQR<MatrixXd> qr(w.asDiagonal() * dF); qr.setThreshold(1e-7);
          const VectorXd a = qr.solve(fr.cwiseProduct(w)); step.noalias() -= (dZ + damp * dF) * a;
        }
        // (precisions stay positive: at least a tenth of the last one)
        for (int i = 0; i < S; ++i) x(i) = std::max(std::max(x(i) + step(i), x(i) / 10), 1e-8);
        x.tail(S) += step.tail(S);
      }
      std::copy(x.data(), x.data() + S, to + (size_t) S * h); std::copy(x.data() + S, x.data() + 2 * S, qo + (size_t) S * h);
    } } catch (...) { failed = true; } };
  std::vector<std::thread> t; for (int j = 1; j < std::min(threads, P); ++j) { try { t.emplace_back(work, false); } catch (...) { break; } }
  work(true); for (auto& j : t) j.join();
  if (halt) throw Rcpp::internal::InterruptedException();
  if (failed) Rcpp::stop("the draws ran out of memory");
  return Rcpp::List::create(Rcpp::_["nll"] = nll, Rcpp::_["grad_A"] = gA, Rcpp::_["grad_E"] = gE, Rcpp::_["tau"] = t_, Rcpp::_["nu"] = q_, Rcpp::_["passes"] = passes);
}

// What the curvature of the target at v is made of (see .tree_target_curve() in R/tree_reml2.R):
//   D   how the two covariances (lower triangles, one below the other) move with each coordinate of v, the
//       argument D of tree_reml2_info_cpp(), which then gives the average information of the likelihood in v;
//   R   the second derivatives of the log target with the likelihood taken as linear in the covariances
//       (its scores held fixed): the priors, the coordinates, and the second derivatives of the covariances;
//   A, E  the factor of the tree covariance and the non-tree covariance at v.
// D and R by central differences of exact values and slopes, without a tree pass (one pass in all).
// [[Rcpp::export]]
Rcpp::List tree_target_curve_cpp(SEXP plan, Rcpp::NumericVector v, double h = 1e-5) {
  Rcpp::XPtr<Target> T(plan); const int K = T->K, np = T->np, P = 2 * np;
  if (v.size() != P) Rcpp::stop("Invalid point");
  std::vector<double> g(P), ga(P), gb(P), ca(P), cb(P), c0(P), sc(2 * K * K), x(v.begin(), v.end());
  if (!R_FINITE(target(*T, x.data(), g.data(), 0, c0.data(), sc.data()))) return Rcpp::List::create(Rcpp::_["ok"] = false);
  Rcpp::NumericMatrix D(P, P), R(P, P), A(K, K), E(K, K);
  for (int j = 0; j < P; ++j) {
    x[j] = v[j] + h; const double la = target(*T, x.data(), ga.data(), sc.data(), ca.data());
    x[j] = v[j] - h; const double lb = target(*T, x.data(), gb.data(), sc.data(), cb.data());
    x[j] = v[j];
    if (!R_FINITE(la) || !R_FINITE(lb)) return Rcpp::List::create(Rcpp::_["ok"] = false);
    for (int i = 0; i < P; ++i) { D(i, j) = (ca[i] - cb[i]) / (2 * h); R(i, j) = (ga[i] - gb[i]) / (2 * h); }
  }
  for (int j = 0; j < K; ++j) for (int i = 0; i < K; ++i) {
    const int lo = at_low(std::max(i, j), std::min(i, j), K); E(i, j) = c0[np + lo]; }
  // the factor of the tree covariance: its Cholesky factor (the rows of A are those of the target)
  { MatrixXd Sp(K, K); for (int j = 0; j < K; ++j) for (int i = 0; i < K; ++i) Sp(i, j) = c0[at_low(std::max(i, j), std::min(i, j), K)];
    Eigen::LLT<MatrixXd> l(Sp); if (l.info() != Eigen::Success) return Rcpp::List::create(Rcpp::_["ok"] = false);
    const MatrixXd L = l.matrixL(); for (int j = 0; j < K; ++j) for (int i = 0; i < K; ++i) A(i, j) = L(i, j); }
  Rcpp::NumericVector sc_(sc.begin(), sc.end());
  return Rcpp::List::create(Rcpp::_["ok"] = true, Rcpp::_["D"] = D, Rcpp::_["R"] = R, Rcpp::_["A"] = A, Rcpp::_["E"] = E, Rcpp::_["scores"] = sc_);
}

// The sums of .relatives_sum() (R/joint_latent_baseline.R): for every tip, the rows of x of all other tips,
// each times the product of the branch weights on the path between the two. One pass up the tree and one
// down. parent and child are the edges of a tree in cladewise order (.tree2_topology()), nodes numbered from 1
// with the tips first; x has one row per tip; weight is one number per edge.
// [[Rcpp::export]]
Rcpp::NumericMatrix relatives_sum_cpp(Rcpp::IntegerVector parent, Rcpp::IntegerVector child,
                                      Rcpp::NumericVector weight, Rcpp::NumericMatrix x) {
  const int n = x.nrow(), m = x.ncol(), edges = parent.size(), nodes = edges + 1;
  if (child.size() != edges || weight.size() != edges || n > nodes) Rcpp::stop("Invalid tree");
  for (int e = 0; e < edges; ++e)
    if (parent[e] < 1 || parent[e] > nodes || child[e] < 1 || child[e] > nodes) Rcpp::stop("Invalid tree");
  Rcpp::NumericMatrix out(n, m);
  std::vector<double> up(nodes), down(nodes);
  for (int j = 0; j < m; ++j) {
    std::fill(up.begin(), up.end(), 0.0); std::fill(down.begin(), down.end(), 0.0);
    for (int i = 0; i < n; ++i) up[i] = x(i, j);
    for (int e = edges - 1; e >= 0; --e) up[parent[e] - 1] += weight[e] * up[child[e] - 1];
    for (int e = 0; e < edges; ++e) {
      const int i = child[e] - 1, p = parent[e] - 1;
      down[i] = weight[e] * (down[p] + up[p] - weight[e] * up[i]);
    }
    for (int i = 0; i < n; ++i) out(i, j) = down[i];
  }
  return out;
}
