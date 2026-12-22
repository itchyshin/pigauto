# code-2 / M6 surface review (read-only)

Scope label: m6-surface. Checkout at origin/main df5547a3 (0.11.2.9000). No file under R/, tests/, man/, vignettes/ was changed.

## Files

Read fully: R/evaluate.R, R/evaluate_imputation.R, R/cross_validate.R, R/active_impute.R, R/check_pigauto.R, R/report.R, R/read_traits.R, R/read_tree.R, R/save_load.R, R/result_accessors.R, R/simulate_traits.R, R/simulate_benchmark.R, R/gbif_centroids.R, R/worldclim_covariates.R, R/utils.R, R/plot_missingness.R, R/plot_pigauto.R.

Skimmed (lighter touch, as asked): R/plot.R (read the pred/scatter/interval/probability/forest code; not the history panel).

## Checked and found correct (no defect)

- evaluate() vs evaluate_imputation(): for continuous, count, ordinal, proportion, binary, categorical, zi_count and multi_proportion on a 60-tip gnn = FALSE fit, every shared metric and n agree to 0 difference (probe p_types.R). Multi-observation fit: obs-level indexing and the species-level baseline expansion agree with a hand RMSE (p_mo.R).
- bm_variance_reduction(): matches a brute-force "re-solve with the candidate observed" variance drop to 3e-10 (p_vr.R). Sherman-Morrison formula and roxygen agree.
- cross_validate(holdout = "species" / "clade"): runs on a trait_map with a multi_proportion group in the middle, folds partition species, per-fold scaling comes from training rows (p_cv.R, p_cv2.R).
- compare_methods(seeds=) preserves the caller RNG stream.
- save_pigauto()/load_pigauto() with gnn = FALSE: predictions and SEs identical after round trip. The GNN path could not be exercised: the Metal (MPS) backend on this host raised "command buffer exited with error status" (environment, not triaged), so GNN round trip is UNTESTED.
- read_tree() on NEXUS (one tree and two trees) returns phylo / multiPhylo.
- suggest_next_observation(): suggested species for binary/zi/categorical/continuous cells equal the rows that were set to NA (p_act.R).

## Findings

All three CONFIRMED findings are edge cases in optional helper code; none touches the default impute() path. Scripts run from the repository root.

### M6-1  GBIF "centroid" longitude is a plain median (R/gbif_centroids.R:60-61)

Defect: `.gbif_centroid_one()` takes `median(decimalLongitude)` and `median(decimalLatitude)` independently. Longitude is circular, so a species whose records straddle the antimeridian gets a centroid near 0 degrees.
Scenario: four records at lon 179.5, 179.9, -179.8, -179.6 (Fiji, lat about -17.7) return centroid_lon = -0.05, about 180 degrees from every record.
Snippet and output: `M6-1.R` prints `centroid_lat -17.75, centroid_lon -0.05`.
Regime: pull_gbif_centroids() for any species with records on both sides of +/-180 (Fiji, Tonga, Chukotka, Aleutians, many Pacific taxa); the wrong longitude then enters impute(covariates = ...) with no warning. Cached results carry it forward.
Origin: long-standing; present since the helper was added (7e1919fc, 2026-04-23).
Severity: edge case, silent wrong covariate.

### M6-2  Negative WorldClim extracts are cached permanently (R/worldclim_covariates.R:131, 152, 164)

Defect: when the GBIF cache file for a species is absent (or holds no points), `.wc_extract_one()` writes an all-NA extract (`reason = "no_gbif_cache"`) to the per-species cache. A later call finds that file first and returns it; the GBIF cache is never re-read unless `refresh_cache = TRUE`. The roxygen only warns about resolution and about points refetches, not about this.
Scenario: `pull_worldclim_per_species()` run with a mistyped `gbif_cache_dir`, or before `pull_gbif_centroids()`; every species gets NA bioclim and `n_extracted = 0`. After the GBIF cache is fixed, a rerun still returns `n_extracted = 0` with no message.
Snippet and output: `M6-2.R` prints `first call n_extracted: 0` then `second call n_extracted: 0  all NA: TRUE` although a valid GBIF cache with 3 points now exists.
Regime: pull_worldclim_per_species() with cache reuse (the default); terra not needed to reproduce.
Origin: long-standing (192d576f, 2026-04-24).
Severity: edge case, silently stale NA covariates (impute() then rejects NA covariates, so it is usually caught, but the cause is misleading).

### M6-3  plot_uncertainty() overlays `truth` by position, not by species (R/plot_pigauto.R:172)

Defect: `truth_j[idx]` assumes `truth` has the same row order as `pred_result$imputed`; no row-name matching, unlike plot.pigauto_pred(), which aligns by species name via `.pigauto_align_observed()`.
Scenario: `imputed` rows a, b, c = 10, 12, 15; `truth` is the identical data frame with rows reordered c, b, a. The plotted truth points become 15, 12, 10 against predictions 10, 12, 15 (a perfect fit looks like a wrong one).
Snippet and output: `M6-3.R` prints the plotted layer data: ordered truth gives pred/truth 10/10, 12/12, 15/15; reordered truth gives 10/15, 12/12, 15/10.
Regime: plot_uncertainty() with `truth` supplied as a named data.frame or matrix in a different row order, any trait type except binary/categorical.
Origin: long-standing (88438d2c, 2026-04-07 scaffold).
Severity: edge case, silently wrong plot.

### M6-4  GBIF name match not restricted to species rank (R/gbif_centroids.R:113)  PLAUSIBLE

Defect: `rgbif::name_backbone(name = sp)` is used without `rank`/strict matching, and only `is.null(usageKey)` is tested. GBIF returns a HIGHERRANK match (genus or family key) for an unmatched binomial, so occurrences for the whole genus would be fetched and averaged into one species' centroid. `matchType` is stored in the cache but never checked.
Not confirmed: needs live GBIF access, which I did not use. Regime: species names with no species-level backbone match (synonyms, typos, undescribed taxa).
Origin: long-standing.

## Not reported (judged out of scope or by design)

- Internal simulate_*_traits() helpers call set.seed(seed) without preserving the caller RNG; they are @noRd and only reached from benchmark scripts/tests, and simulate_benchmark() preserves the stream itself.
- print()/summary() of benchmark objects average RMSE across different trait types; descriptive only.
- fit_pigauto(gnn = TRUE) crashed in two tiny mixed-type probes (torch shape-mismatch errors) on an MPS host; the backend also produced Metal errors, so this is likely environmental and was not triaged. fit_pigauto is outside this scope.
