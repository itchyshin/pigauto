# Code correctness audit — pigauto 0.11.2.9000 (origin/main df5547a3)

Date: 2026-12-21. Reviewer: emmy (read-only; no package files edited; no
test suite / R CMD check run). Confirmation runs were single-threaded
`Rscript` snippets with `pkgload::load_all()`, `gnn = FALSE`, n = 40
`ape::rtree()` tips, each under 60 s. Scripts are in the session
scratchpad; the snippets below reproduce them.

Ranked most severe first.

---

## C1 — Numeric 0/1 column declared `binary`: completed data holds factor codes, or the run crashes

- **Where:** `R/impute.R:869-890` (`build_completed()`, integer and
  numeric branches), together with `R/preprocess_traits.R:687-688`
  (`.validate_declared_trait_type()` accepts numeric 0/1 for `binary`) and
  `R/preprocess_traits.R:884-891` (levels become `sort(unique(x))`).
- **Defect:** for a numeric/integer 0/1 column typed
  `trait_types = c(b = "binary")`, `pred$imputed$b` is a factor with levels
  `c("0","1")`. `build_completed()` then writes `as.numeric(factor)` (codes
  1/2) into a double column, or calls `round()` on a factor for an integer
  column.
- **Failure scenario:**
  - double 0/1 column → predicted class "0" is written as **1**, and
    predicted class "1" as **2**, in `result$completed`. No error or warning.
  - integer 0/1 column (e.g. from `rbinom()` or `read.csv()`) →
    `impute()` aborts with `'round' not meaningful for factors`.
  - The same `build_completed()` call is used by `multi_impute()` (both draw
    methods), `.conformal_draws()` (also called by `multi_impute_trees()`),
    `draws_conditional.R` and `mi_posterior.R`. All of them get the same
    wrong values.
- **Evidence: CONFIRMED.**
  ```r
  set.seed(1); tr <- ape::rtree(40)
  df <- data.frame(x = rnorm(40), b = as.numeric(rbinom(40,1,0.5)), row.names = tr$tip.label)
  df$x[1:5] <- NA; df$b[c(3,6:10)] <- NA
  r <- impute(df, tr, trait_types = c(b = "binary"), verbose = FALSE, seed = 1)
  m <- r$imputed_mask[, "b"]
  data.frame(predicted_class = as.character(r$prediction$imputed[rownames(df)[m], "b"]),
             completed = r$completed$b[m])
  #>   predicted_class completed
  #> 1               0         1      (x6 rows)
  # Integer column (b = rbinom(...)):
  #> Error in Math.factor(...): 'round' not meaningful for factors
  #> Calls: impute -> build_completed -> Math.factor
  ```
- **Introduced:** recently. Commit 606930bb (2026-10-04, "Fail fast on bad
  inputs…") made `binary` accept numeric 0/1. The `build_completed()`
  branches date from 1f9d4a6d (2026-04-08) and were not updated.
- **Regime:** any n, single- and multi-obs; only binary traits given as
  numeric/integer 0/1 with an explicit `trait_types` override. Factor,
  logical and character binary inputs work.
- **Severity:** wrong results (double) / crash (integer).

## C2 — Partly missing `multi_proportion` row: completed composition does not sum to 1

- **Where:** `R/impute.R:846-901` (`build_completed()` fills cell by cell),
  with `R/preprocess_traits.R:1107-1118` (a partly missing row is encoded
  as fully missing).
- **Defect:** the encoder treats a row that is missing any component as
  wholly missing. `build_completed()` then overwrites only the NA
  components with the model's composition and keeps the observed components.
  The result mixes two compositions, so the row is no longer on the simplex.
- **Failure scenario:** a 3-part composition with `a` missing and `b`, `c`
  observed. The completed row sums to 1.078. Downstream compositional
  analysis (CLR, ilr) gets an invalid composition, and there is no warning.
- **Evidence: CONFIRMED.**
  ```r
  set.seed(2); tr <- ape::rtree(40)
  P <- matrix(rexp(120), 40); P <- P / rowSums(P)
  df <- data.frame(x = rnorm(40), a = P[,1], b = P[,2], c = P[,3], row.names = tr$tip.label)
  df$a[1] <- NA; df[2, c("a","b","c")] <- NA
  r <- impute(df, tr, multi_proportion_groups = list(comp = c("a","b","c")), verbose = FALSE, seed = 1)
  rowSums(r$completed[1:2, c("a","b","c")])
  #>      t19       t9
  #> 1.078068 1.000000
  ```
- **Introduced:** pre-existing since 1cc22da6 (2026-04-15, v0.7.0
  `multi_proportion`). The roxygen at `preprocess_traits.R:82-84` documents
  that a partly missing row is treated as missing. It does not say that the
  completed row stops being a valid composition.
- **Regime:** any `multi_proportion` group with a partly observed row,
  single-obs (multi-obs goes through the same code).
- **Severity:** wrong results (edge case: needs partly missing rows).

## C3 — `multi_impute_trees(draws_method = "conformal", seed = )` overwrites the caller's global RNG state (#316 still open here)

- **Where:** `R/multi_impute_trees.R:482` and `:695` →
  `.conformal_draws()` → `R/multi_impute.R:835`
  (`set.seed(seed_i)`). `multi_impute_trees()` never calls
  `withr::local_preserve_seed()`. `impute()` and `multi_impute()` do.
- **Failure scenario:** `set.seed(999); multi_impute_trees(..., seed = 5,
  draws_method = "conformal"); runif(1)` returns a different value from
  `set.seed(999); runif(1)`. The caller's RNG stream has been replaced by
  pigauto's internal stream.
- **Evidence: CONFIRMED.** The default `mc_dropout` route preserves the
  state, because its seeded work runs inside `impute()`. The `conformal`
  route does not:
  ```r
  set.seed(999); a <- runif(1); set.seed(999)
  mi <- multi_impute_trees(df, trs, m_per_tree = 2L, seed = 5, verbose = FALSE,
                           draws_method = "conformal")
  identical(a, runif(1))
  #> FALSE      (TRUE with the default draws_method = "mc_dropout")
  ```
- **Introduced:** 1b1a1eda (2026-08-17, conformal draws threaded into
  `multi_impute_trees`).
- **Regime:** all trait types, any n; only when `seed` is supplied and
  `draws_method = "conformal"`.
- **Severity:** side-effect defect (silently changes the user's later random
  numbers). This is issue #316 territory, and the issue is not fully closed.

## C4 — `multi_impute_analysis(seed = )` overwrites the caller's global RNG state (#316 still open here)

- **Where:** `R/multi_impute_analysis.R:407`, `:436`, `:471`
  (`set.seed(seed)` in the `lm`, `glm` (smcfcs) and `lmer` (jomo) engines).
  The exported function at `:74` does not preserve the caller's seed.
- **Failure scenario / Evidence: CONFIRMED** (`model = "lm"` route):
  ```r
  set.seed(11); dat <- data.frame(y = rnorm(30), x = rnorm(30), z = rnorm(30)); dat$x[1:5] <- NA
  set.seed(999); before <- runif(1); set.seed(999)
  mi <- multi_impute_analysis(dat, y ~ x + z, missing = "x", model = "lm", m = 3, seed = 12)
  identical(before, runif(1))
  #> FALSE
  ```
  I did not run the `glm` and `lmer` routes. They contain the same
  unguarded `set.seed()`, so I expect the same result (PLAUSIBLE).
- **Introduced:** 1bdf8832 (2026-07-21, "Fix CRAN reviewer corrections for
  0.10.0").
- **Severity:** side-effect defect. Same class as C3 / #316.

## C5 — Unseeded `predict()` on a `gnn = FALSE` fit gives identical "random" draws on every call

- **Where:** `R/predict_pigauto.R:748-761`. The `gnn_off` branch always
  saves `.Random.seed` and restores it on exit, but it only calls
  `set.seed()` when `cfg$seed` is non-NULL. With `seed = NULL` the draws use
  the current stream, and then the stream is rewound.
- **Failure scenario:** `r <- impute(df, tr)` (seed NULL), then
  `predict(r$fit, n_imputations = 3)` called twice gives identical
  `imputed_datasets`. The roxygen says that a NULL seed "uses the current
  RNG stream", so separate calls should differ. Any user loop over
  `predict()` calls to collect more diagnostic draws gets exact
  duplicates. I suspect that per-tree `predict()` calls in
  `multi_impute_trees(share_gnn = TRUE, seed = NULL)` reuse the same
  perturbation matrix across trees; I have not run that (PLAUSIBLE).
- **Evidence: CONFIRMED.**
  ```r
  r <- impute(df, tr, verbose = FALSE)          # seed = NULL, gnn = FALSE
  p1 <- predict(r$fit, n_imputations = 3L); p2 <- predict(r$fit, n_imputations = 3L)
  #> draws vary within call: TRUE
  #> two unseeded calls give identical draws: TRUE
  ```
- **Introduced:** 92edc738 (2026-09-19, `gnn = FALSE` pipeline, #180).
- **Regime:** `gnn = FALSE` (the default), `n_imputations > 1`, seed NULL.
  The draws are labelled prediction diagnostics, not MI. Severity: edge case
  that gives wrong behaviour (draws that are not independent).

## C6 — zi_count magnitude loss trains on baseline-filled values at observed zeros

- **Where:** `R/utils_torch.R:184-196` (`compute_mixed_loss()`, zi_count
  branch), fed `truth = t_X` built from `X_fill` at
  `R/fit_pigauto.R:884-885, 918`.
- **Defect:** the magnitude MSE is meant to cover non-zero cells only
  (`finite_mask <- m_mag & torch_isfinite(truth_mag)`). But `X_fill`
  already replaced every NA, including the structurally-NA magnitude of an
  observed zero count, with the baseline `MU`. So `isfinite` is always
  TRUE. Trait-level corruption (`fit_pigauto.R:1108-1118`) corrupts `lc[2]`
  whenever the gate `lc[1]` is observed. As a result, every corrupted
  zero-count row adds a "predict the baseline magnitude" target to the
  magnitude loss.
- **Failure scenario:** in a zi_count trait with 60 % zeros, about 60 % of
  the magnitude-loss cells are baseline values rather than truth. The GNN
  magnitude head is shrunk toward the baseline, and the gate-calibrated GNN
  benefit on that column falls. Final predictions stay safe because
  calibration can fall back to `r_cal = 0`. The defect lowers GNN
  performance; it does not by itself produce wrong output.
- **Evidence: PLAUSIBLE.** The code makes it certain (`X_fill` has no NA
  by construction at line 885), but I did not run it. I did not measure the
  effect size.
- **Introduced:** pre-existing. The loss is from ea86564c (2026-04-11); the
  `X_fill` construction is from b7d7b3a2.
- **Regime:** `gnn = TRUE`, zi_count traits only, single- and multi-obs.
- **Severity:** wrong training target (degrades the GNN; does not break the
  `r_cal = 0` fallback).

---

## Areas I read and found clean (one line each)

- `pool_mi()` Rubin arithmetic (`R/pool_mi.R:249-483`): T = W + (1+1/M)B,
  r, λ, classical and Barnard–Rubin df, and fmi all match Rubin (1987) /
  Barnard & Rubin (1999). The W = 0 / B = 0 limits are handled. The
  provenance refusal guards are intact. **Clean.**
- Encode/decode symmetry for continuous (log/z), count (log1p/z), ordinal
  (0-based int/z), binary, categorical (one-hot/softmax), proportion
  (clamped logit/z), zi_count (gate + log1p-z) and multi_proportion
  (CLR/z → sum-zero → softmax) in `preprocess_traits.R` /
  `decode_from_latent()`: **clean**, apart from C1.
- `calibrate_gates()` (`R/fit_helpers.R:213-520`): pure-baseline reference
  `(1,0,0)` is always a candidate. Half-B verification falls back to it, and
  the degenerate median falls back to a corner. The `r_cal = 0` fallback
  holds. **Clean.**
- Hold-out leakage in GNN training: training input, validation evaluation
  and calibration all use `t_X_eval` (val/test cells replaced by baseline);
  `t_X` truth enters only as the loss target on train-observed corrupted
  cells. **Clean** (apart from C6).
- `predict()` blending, multi-obs `MU`/`bse` expansion by `obs_to_sp`, and
  conformal back-transforms per type (ordinal bounds are documented as
  0-based indices; zi_count is documented as conditional on non-zero):
  **clean.**
- #315 (species_col SE): `predict_pigauto.R:965-981` sets numeric SEs to NA
  for repeated species rows and sets `se_note`, as the issue requires.
  `.sample_conformal_draw()` refuses rather than substituting zero.
  Status: **implemented on main**.
- #316: fixed for `impute()`, `multi_impute()`, `fit_pigauto()`,
  `cross_validate()`, `make_missing_splits()`, `simulate_*()`, and
  `fit_baseline()` (checked by a run). **Still open** for
  `multi_impute_trees(draws_method = "conformal")` (C3) and
  `multi_impute_analysis()` (C4).

## Noted, not raised as findings (lower confidence or by design)

- `.sample_conformal_draw()` centres count/continuous/ordinal draws on the
  *decoded* point estimate. For counts and ordinals that estimate has
  already been rounded, so the draw centre is not the latent mean. This
  slightly biases the draws for small counts. It is a design choice within
  a heuristic, not a clear defect.
- `aggregate_to_species()` (`joint_threshold_baseline.R`, multi-obs) takes
  species-level val/test cells from the first `n_val_sp` held-out cells in
  column-major order, not from where the obs-level val/test cells actually
  were. There is no leakage, because all held cells are NA. The val/test
  labels in species space are arbitrary, so any species-level route scoring
  that reads `splits_species$val_idx` scores a column-biased subset. I did
  not trace it to a wrong output.

## Files read fully vs skimmed

- Read fully (the relevant functions): `R/pool_mi.R` (lines 200-709),
  `R/predict_pigauto.R` (690-1310), `R/impute.R` (466-905),
  `R/preprocess_traits.R` (380-430, 676-1150), `R/multi_impute.R`
  (600-1000), `R/fit_helpers.R` (`calibrate_gates`, 213-520),
  `R/utils_torch.R` (`compute_mixed_loss`), `R/fit_pigauto.R` (880-1000,
  1105-1180), `R/joint_threshold_baseline.R` (`aggregate_to_species`).
- Skimmed or grep-only: `R/fit_pigauto.R` (calibration block at 1283-1500,
  gnn-off block at 600-780), `R/multi_impute_trees.R`,
  `R/multi_impute_analysis.R`, `R/draws_conditional.R`,
  `R/mi_posterior.R`, `R/cross_validate.R`, `R/fit_baseline.R`
  (dispatch and seed only).
- Not reviewed: `R/bm_internal.R`, `R/joint_mvn_solver.R`,
  `R/ovr_categorical.R`, `R/liability.R`, `R/model_residual_dae.R`,
  `R/graph_transformer_block.R`, `R/active_impute.R`, `R/plot.R`,
  `R/report.R`, `R/evaluate*.R`, `R/with_imputations.R`,
  `R/compute_conformal_scores` internals. The baseline kernels (item 2 of
  the brief) are **not covered** by this audit.
