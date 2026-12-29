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
#endif
