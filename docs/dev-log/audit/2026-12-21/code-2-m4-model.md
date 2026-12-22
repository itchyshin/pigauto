# Audit code-2 / m4-model (read-only review, 2026-12-21)

Files read fully: R/model_residual_dae.R, R/graph_transformer_block.R, R/build_phylo_graph.R, R/utils_torch.R, R/mask_missing.R.
Skimmed (for callers only): R/impute.R, R/evaluate.R, R/fit_pigauto.R, R/preprocess_traits.R.

Checked and found sound: scatter_mean / index_select shapes (species vs observation level, including species with no observations), the forward pass in single-obs and multi-obs with cov injection and trait attention (ran both), D_sq attention bias (a tree-height rescale of 1 to 100 did not collapse attention, because nearest relatives stay close), per-column gate shape, multi_proportion and categorical row masking (lc[1] row mask matches whole-row corruption), pigauto.device handling (get_device is the only consumer in fit/predict, matches the vignette), RNG preservation in make_missing_splits when a seed is given.

## M4-1  make_missing_splits returns test_idx = NA when the holdout count is 0

- File: R/mask_missing.R:145 (per-latent-column path) and :201 (trait_map path).
- Defect: `test_idx <- miss[(n_val + 1L):length(miss)]`. When `floor(missing_frac * n_eligible) == 0`, `miss` is empty, `n_val = 0`, and `(1L):0L` is `c(1, 0)`, so the index is `miss[c(1, 0)]`, which is `NA`.
- Scenario: X with 3 observed cells, default missing_frac = 0.25: floor(0.75) = 0. Result: `val_idx = integer(0)`, `test_idx = NA_integer_` (length 1). The mask is silently all TRUE (NA index with a scalar replacement value is accepted). The trait-level path gives `test_trait = NA` and `expand_trait_idx_to_latent(NA, ...)` then indexes `trait_map[[NA]]`.
- Snippet and output: wf/m4-model/M4-1.R printed `$ val_idx : int(0)`, `$ test_idx: int NA`, mask all TRUE.
- Regime: any trait types, single or repeated observations, default MCAR and all mechanisms; needs fewer than 4 eligible observed units at missing_frac 0.25 (or a very small missing_frac, e.g. 0.01 with fewer than 100 cells). impute() uses val_frac = 0.5 and missing_frac default, so tiny data sets only. Edge case.
- Origin: long-standing (commit c1346e7e0, 2026-04-06, unchanged since).
- Severity: edge case (silent NA index rather than an error or an empty split).

## Not reported (below the bar or unconfirmed)

- stats::median(D) in build_phylo_graph includes the n zero diagonal entries, so sigma is slightly below the median of off-diagonal distances (the roxygen text says "median(D)", so it matches the code; effect is largest for tiny trees). Not a defect against the documentation.
- spectral_features_from_D error text says "Use k_eigen < n - 1" but k = n - 1 is accepted by the check (cosmetic).
- make_missing_splits(mechanism = "MAR_phylo") without rownames(X) assumes rows follow tree$tip.label; multi-obs X_scaled has no rownames, so clade rows would be mis-assigned. PLAUSIBLE only, not run (MAR_phylo is not used by any internal caller, which use MCAR).
