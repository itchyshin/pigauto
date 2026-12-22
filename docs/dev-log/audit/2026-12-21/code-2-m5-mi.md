# Audit code-2 / m5-mi: multiple-imputation draws

Scope: `R/mi_posterior.R`, `R/draws_conditional.R`, `R/pmm.R`, `R/with_imputations.R`, `R/multi_impute.R` (origin/main df5547a3, 0.11.2.9000). Read-only review.

## Files

- Read fully: `R/mi_posterior.R`, `R/draws_conditional.R`, `R/pmm.R`, `R/with_imputations.R`, `R/multi_impute.R`.
- Also read for context: `R/pool_mi.R` (guard section), `R/predict_pigauto.R` (PMM call site).
- Checked and clean: R-hat / bulk ESS arithmetic (matches `posterior::rhat` / `ess_bulk` on iid and AR(1) chains, odd n, one chain), parameter-name/trace ordering, posterior row alignment with shuffled rows and tree tips absent from `traits`, observed cells unchanged, original-scale back-transform of log traits, plug-in refusal guards, conformal draws for binary/categorical/ordinal/continuous with repeated observations (observed cells never perturbed).
- `draw_conditional_bm()` is unused outside tests (internal prototype); it calls `set.seed()` on the caller stream but is not reachable from an exported function, so not reported.

## Findings

### M5-1  posterior route overwrites the caller RNG when `posterior_control$seed` is set
- `R/mi_posterior.R:1024` (`set.seed(ctl$seed)`), `:631` (`set.seed(seed)` per chain), `:644` (`assign(".Random.seed", ...)` on resume).
- `multi_impute()` only calls `withr::local_preserve_seed()` when the top-level `seed` is non-NULL (`R/multi_impute.R:605`). `posterior_control$seed` is documented as an independent control ("Integer or NULL. Defaults to `seed`"), and the top-level `seed` documents "the default NULL uses the current RNG stream", yet a call with `seed = NULL, posterior_control = list(seed = 7)` leaves the caller's stream reset.
- Scenario: `set.seed(99); multi_impute(..., posterior_control = list(seed = 7L))` then `runif(1)` gives the same value as after `set.seed(5)`: 0.2566655 in both. A simulation loop that seeds once and calls this repeatedly draws identical "random" numbers afterwards.
- Script: `M5-1.R`. Output line: `two callers with different seeds get identical next draw after the call: TRUE 0.2566655 0.2566655`.
- Regime: `draws_method = "posterior"` (also reached through `"auto"`), continuous traits, single observation, `posterior_control$seed` set and top-level `seed` NULL; tested with 30 tips, 2 chains. Same family as C3/C4 but a different call site and argument.
- Origin: recent (commits 74215f3ba / d176e98a3, 2026-09-24).
- Severity: edge case (reproducibility of the caller's later random draws).

### M5-2  PMM donors are matched on observed values, not on predicted values of observed cells
- `R/pmm.R:49-64`, fed from `R/predict_pigauto.R:904-919`.
- Documented (`pmm.R` header, `predict()` docs): find the K observed cells whose *predicted values* are closest to the missing cell's prediction. In `predict()` the decoded `imputed` at observed cells is the observed value itself (latent observed cells are re-inserted with `torch_where(observed_mask, observed_values, ...)`), so `obs_pred` equals `obs_truth` and the match is on raw observed values.
- Effect: the imputed value is the prediction snapped to one of the K nearest observed values, ignoring how well the model predicts at those donors; this is nearest-value substitution, not predictive mean matching (Little 1988). With a prediction-error structure (donors with large residuals) the donor choice is not the mice behaviour the docs cite.
- Script: `M5-2.R`. Output: `max |imputed - observed| at observed cells (a): 0` and `pmm donors are observed values: TRUE`, so the donor distance uses observed values.
- Regime: opt-in `predict(match_observed = "pmm")` / `impute(match_observed = "pmm")`, log-transformed continuous, count, proportion, zi_count; single obs; 40 tips, gnn = FALSE. PMM-eligible types only.
- Origin: long-standing (feature added 2026-05-01, e3a51294).
- Severity: edge case (documented method not implemented as described; output still lies within the observed range). PLAUSIBLE as to impact on accuracy; CONFIRMED as to the mismatch.

### M5-3  conformal draws for `count` traits are centred on the rounded integer, not the latent prediction
- `R/multi_impute.R:945-948` (`z_mu` from `imp[[nm]]`, the rounded integer decode). Ordinal (`:953`) has the same pattern but its decode is a class anyway (PLAUSIBLE, not tested).
- Continuous/proportion/zi_count reconstruct the centre exactly (or use `pred$imputed_latent`); count does not. For low counts the rounding shifts the draw centre by up to 0.5 count and makes every cell with the same rounded value share one centre.
- Scenario: Poisson counts with phylogenetic signal, 60 tips, 8 missing. Latent predictions imply count means 0.18, 0.70, 0.60, 0.74, 2.08, 2.18, 0.53, 2.43; the mean over 400 `multi_impute(draws_method = "conformal")` draws is 0.22, 1.20, 1.21, 1.22, 2.40, 2.32, 1.19, 2.32 (about +0.5 to +0.7 for cells whose prediction rounds up). Centre in z units differs from the latent prediction by -0.31 to +0.51.
- Script: `M5-3.R`.
- Regime: opt-in `draws_method = "conformal"` (diagnostic route only, not poolable), count traits (integer columns), single observation, gnn = FALSE; the same code runs with a GNN.
- Origin: long-standing (d262243d5 / 83a2cd0d0, 2026-04-13).
- Severity: wrong results in the diagnostic draws (biased location for small counts).
