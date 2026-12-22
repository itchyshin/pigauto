# Audit code-2 / m3-fit (read-only review)

Scope: baseline fitting, gate calibration and conformal scoring.
Checkout: origin/main df5547a3, version 0.11.2.9000.

## Files

Read fully: R/fit_baseline.R, R/fit_helpers.R, R/calibration_three_way.R.

Read in part (calibration and conformal sections only): R/fit_pigauto.R
(roxygen for calibration args, gnn = FALSE branch, GNN-path calibration,
post-refine floor, conformal call, `.pigauto_calibration_val_idx`,
`split_val_cal_conf`, `compute_safety_floor_means`). Skimmed: R/impute.R
baseline calls, tests/testthat/test-rng-preservation.R.

Checked and found clean: conformal quantile index and finite-sample level
(`min(ceiling((1-alpha)(n+1))/n, 1)` with type-7 quantile is conservative,
>= the k-th order statistic); r_cal = 0 always selectable (reference corner,
half-B fallback, post-check, median guard); per-trait vs per-latent-column
indexing for categorical/multi_proportion in calibration; route
choice/score split units (row/species) and the 38-unit rule; dispatch
fallbacks (no NA in mu/se on mixed, zi_count, multi_proportion probes).
Preservation of the caller RNG by `fit_pigauto(seed=)` was checked and holds.

## Findings

### M3-1  zi_count gate calibration ignores observed-zero validation rows

- File: R/fit_helpers.R:268-276 (`calibrate_gates`, `truth_ok`); inconsistent
  with R/fit_pigauto.R:1459 (post-refine floor rows).
- Defect: for a multi-latent trait `truth_ok` requires every latent column of
  `X_truth_r` to be finite. For zi_count the magnitude column is NA exactly
  where the count is zero, so every observed-zero validation row is dropped.
  `compute_corner_loss()` has a branch for zero truth (`truth_ev = 0`) that is
  therefore unreachable from `calibrate_gates()`. The loss that picks the
  gate/blend weights is the expected-value MSE on non-zero rows only, so a
  predictor that says "always non-zero" is never penalised for zeros. The
  `n_val` shown in the small-validation warning is also the non-zero count.
- Scenario: zi_count trait, ~50% zeros, 120 gate validation rows (57 zeros).
  Baseline = oracle gate, noisy magnitude; "GNN" = always non-zero gate,
  exact magnitude. Loss on all rows: BM 2.62, GNN 177.3. Loss on non-zero rows
  (what calibration sees): BM 4.99, GNN 4.7e-05. `calibrate_gates()` returns
  `r_cal_gnn = 1` for both latent columns.
- Mitigation in the GNN path: the post-refine floor (fit_pigauto.R:1459) uses
  rows with a finite gate value (zeros included) and strict discrete
  tolerance, so it can close a harmful blend to a corner afterwards. A mixed
  weight that is good on non-zeros but poor on zeros is closed, not tuned.
  Under `gnn = FALSE` delta = baseline, so only the safety-floor mean corner
  choice is affected.
- Regime: zi_count traits, single or repeated observations, all
  `gate_method`s, default `safety_floor = FALSE` and `TRUE`; GNN on (weights
  chosen on a biased subset) and, via the mean corner, `gnn = FALSE` with
  `safety_floor = TRUE`.
- Origin: long-standing (line from 1872031e9, 2026-04-11).
- Severity: wrong results (calibrated weights), partly masked.
- Repro: M3-1.R (scratchpad copy listed in the structured result).

### M3-2  `conformal_split_val = TRUE` does not separate calibration and scoring rows for zi_count

- File: R/fit_pigauto.R:1813-1850 (`split_val_cal_conf`).
- Defect: the cal/conf split is drawn independently per latent column.
  `calibrate_gates()` reads column `lc[1]` (gate) of `val_mask_cal`;
  `compute_conformal_scores()` reads column `lc[2]` (magnitude) of
  `val_mask_conf`. For zi_count the two columns have the same held-out rows
  but different random halves, so about half of the calibration rows are also
  conformal scoring rows. The documented purpose (avoid post-selection on the
  same cells) is not met for zi_count.
- Scenario: n = 400, 144 val rows in each column; cal rows 72, conformal rows
  72, overlap 34 (disjoint expected).
- Regime: zi_count only, opt-in `conformal_split_val = TRUE`, GNN on or off.
- Origin: since the C.3 split (2026-04-28).
- Severity: edge case (optimistic conformal score for one trait type, opt-in).
- Repro: M3-2.R.

### M3-3  `fit_baseline(model = )` is documented but ignored; message is misleading

- File: R/fit_baseline.R:1020-1023 (roxygen `@param model`).
- Defect: `model` is not used anywhere except an `if (model == "OU")` message
  saying "Install Rphylopars for OU support". With Rphylopars installed
  nothing changes. Any other string (e.g. "nonsense") is accepted silently.
- Scenario: `fit_baseline(pd, tree, model = "OU")` returns exactly the BM
  result (identical `mu`); `model = "nonsense"` also identical, no message.
- Regime: all trait types, all routes.
- Origin: long-standing (ea86564c9, 2026-04-11).
- Severity: edge case.
- Repro: M3-3.R.

### M3-4  `fit_baseline(seed = )` overwrites the caller's RNG stream

- File: R/fit_baseline.R:1521 (`.pigauto_split_route_score`,
  `set.seed(seed + 29L + i)`).
- Defect: the exported `fit_baseline()` calls `set.seed()` when it splits a
  trait's validation units (>= 38 units, routes differ) and does not restore
  the caller's state. `fit_pigauto()` and `impute()` scope their seeds, so
  only direct `fit_baseline()` callers (and `multi_impute_trees`, `evaluate`,
  `simulate_benchmark` callers) are hit. Same class as C3/C4, different place.
- Scenario: n = 300, two traits, 61/65 route units. After
  `fit_baseline(pd, tree, sp, seed = 1)` two callers that started from
  different streams (seeds 100 and 200) end in an identical RNG state.
- Regime: `predict_method = "auto"` (default), >= 38 held-out units on at
  least one trait, non-NULL `seed`.
- Severity: edge case.
- Repro: M3-4.R.

## Not reported (suspected, not confirmed or by design)

- Verification-failed fallback with `safety_floor = TRUE` picks the mean
  corner on a half-B tie (`<=`), while the final check says BM wins ties.
  Opt-in path, marginal.
- `calibrate_gates()` conformal-unreachable warning also lists
  multi_proportion traits, which get no conformal score. Cosmetic.
