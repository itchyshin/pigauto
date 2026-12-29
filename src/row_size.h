#ifndef PIGAUTO_ROW_SIZE_H
#define PIGAUTO_ROW_SIZE_H
#include <algorithm>
#include <climits>

// The compiled model for several rows per species counts places in its tables with int. Is every
// table small enough for that? The sizes are worked out as double, before any memory is taken.
// n: rows; K: traits; p: columns of the design; G: groups; S: species; N: nodes of the tree;
// patterns: sets of traits measured together.
// (.rm_plan() in R/row_model.R knows this error by the words "too large for this model")
inline void row_size(double n, double K, double p, double G, bool slopes, double S, double N, double patterns = 1) {
  const double D = slopes ? 2 * K : K, q = K * p + K * G + 1, wide = std::max(K, p);
  const double top = std::max({ 2 * n * K, n * p, q * q, N * D * D, std::max(S, N - S) * D * q, N * q, patterns * wide * wide });
  if (top > INT_MAX)
    Rcpp::stop("The table is too large for this model, the one for several rows per species: %.0f rows, %.0f species, %.0f trait columns, "
               "%.0f covariate columns and %.0f groups. Use fewer covariates, traits or groups.", n, S, K, p - 1, G);
}

// Are the places in the tables all inside them? sp, grp: species and group of a row, from 0; parent, child: from 1.
inline void row_places(int n, const Rcpp::IntegerVector& sp, int S, const Rcpp::IntegerVector& grp, int G,
                       const Rcpp::IntegerVector& parent, const Rcpp::IntegerVector& child, double len, double depth) {
  const int E = child.size(), N = E + 1;
  if (sp.size() != n || (G && grp.size() != n) || parent.size() != E || len != E || depth < S || S > N) Rcpp::stop("sizes do not match");
  for (int r = 0; r < n; ++r) if (sp[r] < 0 || sp[r] >= S || (G && (grp[r] < 0 || grp[r] >= G))) Rcpp::stop("species or group out of range");
  for (int e = 0; e < E; ++e) if (child[e] < 1 || child[e] > N || parent[e] < 1 || parent[e] > N) Rcpp::stop("node out of range");
}
#endif
