# AGENTS.md

## LOAD-FIRST manifest
<!-- Brain dossier manifest (refresh: python3 ~/shinichi-brain/tools/route.py pigauto). Top = salience; drift-checked by route.py. -->
- Compute is a default condition — for multi-seed imputation benchmarks ask *"Totoro or DRAC?"* (fast CPU ≤150 cores → Totoro; replicated / GPU → DRAC arrays); scale out, never laptop-scale. Playbook: `~/shinichi-brain/projects/COMPUTE-PLAYBOOK.md`.
- Trust recovery-to-truth (recovery + prediction) over a single diagnostic; run data-size and seed ladders.
- Diff main before building and keep prediction-path correctness as the first audit lane.
- Load `r-package-engineer`, `validation-harness`, and the repo instructions below.
- Preserve `r_cal = 0` as a valid fallback and keep uncertainty propagation first-class.

Shared agent instructions for `pigauto`. Read by Codex natively and by
Claude Code via the `@AGENTS.md` import in `CLAUDE.md`.

## How to be useful here (added 2026-04-29)

Before recommending changes or framing findings, hold yourself to these standards:

1. **Distinguish what was measured from what was claimed.** When citing a result, state the regime: which DGP, which n, which λ, which trait types, single-obs vs multi-obs, how many reps. Do not generalise from a 27-cell single-obs continuous-only smoke to a recommendation about "the baseline" globally. If a finding holds only in a narrow regime, label it as such.

2. **Pigauto's actual architectural advantages.** The package's unique selling points, in order:
   (a) unified mixed-type imputation in one model (continuous, binary, categorical, ordinal, count, proportion, zi_count, multi_proportion);
   (b) calibrated conformal prediction intervals tied to validation residuals;
   (c) multi-tree posterior prediction-sensitivity workflow;
   (d) multi-obs covariate refinement via the obs_refine MLP;
   (e) active-imputation guidance via `suggest_next_observation()` (added 2026-04-30 evening): closed-form expected variance reduction (continuous BM via Sherman-Morrison) and entropy reduction (binary/categorical via LP) over all currently-missing cells per candidate observation. To my knowledge no other phylogenetic-imputation package exposes a sampling-design helper.
   Recommendations that compromise any of these need an explicit case for why the trade-off is worth it. Suggesting "replace pigauto's BM baseline with phylolm" is wrong on its face because phylolm is monotype continuous and would dismantle (a). Suggesting "use Rphylopars" is similarly wrong unless you can show the proposal preserves all five.

3. **BM baseline is a kernel, not a method.** `R/bm_internal.R::bm_impute_col` plugs into Phase 2 joint MVN, Phase 3 threshold-joint (binary/ordinal), Phase 6 OVR categorical, the liability E-step, and the GNN's gated residual baseline. Modifications to this kernel touch all of the above. Estimate effort accordingly — and when in doubt, scope the change as "add a parameter, default off" rather than "replace."

4. **Avoid superlatives without evidence.** "Highest leverage", "best of best", "definitive", "the next strategic move" — do not use these unless you've compared against alternatives. If the user has used the phrase first, do not echo it back as if it were ground truth.

5. **When proposing a change, scope it precisely.** Name the file paths, what's in scope, what's out of scope, what tests change, what benches need re-running, expected wall-time. "1-2 days" without a file-level breakdown is a guess, not an estimate.

6. **Pre-existing limitations vs new bugs.** Distinguish "this code path was always like this" from "this code path regressed recently." The strict val-floor type-restriction (April 2026 bug) was a new bug. The BM-fixed-at-λ=1 baseline (since v0.5) is a pre-existing design choice. Both might be worth changing, but the framing differs.

7. **Compare against pigauto's existing benches before claiming novelty.** Before claiming "pigauto loses to X", check whether pigauto already has a bench against X and what it shows. Do not run a new comparison and report it as the headline finding without first reading what is already known.

8. **Honest scope when the user asks "what could we do more?"** Answer with two or three defensible items, not ten plausible-sounding ones. Each item should have a measurement that motivates it, not a hunch.

When in doubt, prefer the smallest defensible claim and ask before extrapolating.

## Project

`pigauto` is an R package for phylogenetic trait imputation. Its default fit uses a phylogenetic baseline with estimated Pagel's lambda and no GNN (`gnn = FALSE`). With `gnn = TRUE`, an attention-based graph neural network can contribute through a calibrated per-trait gate. Continuous/count/ordinal baselines use Brownian motion (via the phylogenetic correlation matrix `R = cov2cor(vcv(tree))`; see `R/bm_internal.R`); binary/categorical paths include phylogenetic label propagation. User covariates are used by the GNN and by the per-column numeric BM baseline, which works with the GNN on or off. The joint baselines omit them. See `README.md` for the user-facing API; this file documents the internals.

<!-- This preamble intentionally states no current version number: this file is
     re-read every session and cannot be kept current, so it must make no current-state
     claims. `DESCRIPTION` (`Version:` field) and `NEWS.md` (topmost heading) are the
     ground-truth version ledgers. Historical feature markers like "(v0.6.0+)" or
     "v0.8.0-alpha" below describe when a feature appeared and remain valid. -->

**A note on "residual"**: the internal torch class is named `ResidualPhyloDAE` because its GNN layers use ResNet-style residual skip connections. The GNN output `delta` is **not** a statistical residual `y - baseline` — it is a full per-cell prediction trained end-to-end via type-appropriate loss (MSE / BCE / cross-entropy) on the blend, not on `y - baseline`. Do not re-introduce user-facing prose that describes the GNN as "learning a residual from the baseline".

## Common commands

```r
# First-time setup (after a fresh clone or torch upgrade)
devtools::install()
torch::install_torch()

# Normal dev loop
devtools::load_all()
devtools::test()                                  # all tests
devtools::test(filter = "fit-predict")            # one file
testthat::test_file("tests/testthat/test-mixed-types.R")  # single file, no reload
devtools::check()                                 # R CMD check before commits
devtools::document()                              # regenerate NAMESPACE/man after roxygen edits
```

Tests live in `tests/testthat/` (testthat 3rd edition). There is no linter or formatter configured — match surrounding style.

## Architecture

### The core formulation

Every prediction is

    pred = (1 - r_cal) * BM_baseline + r_cal * GNN_delta

where `r_cal` is a **per-latent-column gate** (vector of length `p_latent`) that is:

1. **Learned** during training as `sigmoid(res_raw) * gate_cap` with an L2 penalty `lambda_gate` pushing it toward zero.
2. **Re-calibrated** on the validation set after training via grid search per trait (`fit_pigauto.R`; see the `gate_method` argument, default `"cv_folds"`). For discrete traits the calibration uses 0-1 loss with an absolute cell floor (min 2 cells on half A, 1 on half B) and a split-validation cross-check to prevent the GNN from degrading baseline accuracy.
3. Enforced so that `r_cal = 0` is always a valid fallback. When the baseline is already optimal the calibrated gate closes and the GNN becomes a no-op. **Do not remove this safety without understanding why it exists** — without it the GNN degrades discrete accuracy on high-phylo-signal data.

### The model (`R/model_residual_dae.R`)

`ResidualPhyloDAE` is an internal `torch::nn_module`. The "Residual" in the class name refers to the ResNet-style skip connections inside the GNN layers, not to a statistical residual.

- **Input**: `x` (`n_obs × p_latent` with corrupted cells replaced by a learnable mask token), `coords` (`n_species × k_eigen` spectral features from the Laplacian), `covs` (`n_obs × cov_dim` — baseline mean + NA-mask indicator, plus any user covariates; see the observation-level refinement section below), `adj` (`n_species × n_species` symmetric-normalised Gaussian kernel).
- **Encoder**: 2 linear layers + ReLU + dropout, concatenating `x`, `coords`, `covs`.
- **Message passing**: `n_gnn_layers` (default 2) graph layers. `use_attention = TRUE` (default) uses scaled dot-product attention with a learnable log-adjacency bias, so the model starts close to the phylogenetic prior and learns deviations. Each layer has its own learnable alpha gate, LayerNorm, and ResNet-style skip connection.
- **Decoder**: 2 linear layers → `delta` (`n_obs × p_latent`). Note: `delta` is a full per-cell prediction, not `y - baseline`.
- **Output**: `(1 - rs) * baseline_mu + rs * delta`, where `rs` is the per-column sigmoid gate bounded in `(0, gate_cap)`.

### Data flow

**Primary user entry point**: `impute(traits, tree)` in `R/impute.R`. Everything below is what it calls internally.

```
preprocess_traits()  →  build_phylo_graph()  →  fit_baseline()  →  fit_pigauto()  →  predict()  →  evaluate()
   (trait_map)          (coords, adj)          (mu, se)            (model + cal)      (pigauto_pred)
```

`impute()` chains all of these in one call and returns a `pigauto_result` containing `completed` (the user's dataframe with NAs filled), `imputed_mask`, `prediction`, and the intermediate objects.

### Key S3 classes

| Class | Produced by | Contains |
|---|---|---|
| `pigauto_data` | `preprocess_traits()` | `X_scaled`, `trait_map`, `obs_to_species`, species/trait names |
| `pigauto_fit` | `fit_pigauto()` | `model_state`, `model_config`, calibrated gates, conformal scores, splits |
| `pigauto_pred` | `predict.pigauto_fit()` | `imputed`, `imputed_latent`, `se`, `probabilities`, conformal intervals |
| `pigauto_result` | `impute()` | wraps the above plus `completed` and `imputed_mask` |
| `pigauto_benchmark` | `simulate_benchmark()` | multi-scenario results data.frame |
| `pigauto_cv` | `cross_validate()` | per-fold metrics |
| `pigauto_mi` | `multi_impute()` | `datasets` (list of M; only posterior draws are admitted for pooling, conformal and MC-dropout draws are prediction diagnostics), `m`, `pooled_point`, `se`, `imputed_mask`, `fit`, `tree` |
| `pigauto_analysis_mi` | `multi_impute_analysis()` | analysis-aware datasets admitted to `with_imputations()` |
| `pigauto_mi_fits` | `with_imputations()` | list of M downstream fits (or `pigauto_mi_error` for failed draws) |
| `pigauto_pooled` | `pool_mi()` | tidy data.frame with Rubin's-rules pooled coefficients (`estimate`, `std.error`, `df`, `fmi`, `riv`, ...) |

`evaluate_imputation()` returns a wide-format data.frame. Most types populate `rmse` / `pearson_r` / `mae` / `accuracy` / `brier` / `spearman_rho`. `multi_proportion` additionally populates three compositional-specific columns: `aitchison` (Euclidean distance in CLR space — the natural compositional metric), `rmse_clr` (RMSE on z-scored CLR latent, comparable to continuous RMSE), and `simplex_mae` (mean abs error on the decoded proportions). Other types carry `NA` in these columns.

The pipeline functions are for fine-grained control and for writing benchmarks. For the supported multiple-imputation → downstream-inference workflow, see `R/multi_impute.R` (posterior draws) or `R/multi_impute_analysis.R` → `R/with_imputations.R` → `R/pool_mi.R` (Rubin 1987; Barnard & Rubin 1999; Nakagawa & Freckleton 2008, 2011). User-facing tutorial: `vignettes/mixed-types.Rmd` (rendered as `articles/mixed-types.html` on the pkgdown site) is the recommended walk-through on the bundled AVONET 300 mixed-type dataset. An older static HTML walk-through covering Paths A/B/C explicitly lived at `pkgdown/assets/pigauto_workflow_mixed.html` but was retired in 2026-05 to `dev/archive/` because version badges and BACE-comparison wording had gone stale; see `useful/pkgdown_page_rethink.md`.

### Trait-type handling

All eight types live in a single latent matrix:

| R class    | pigauto type | Latent cols | Loss          | Baseline                                  |
|------------|-------------|-------------|---------------|-------------------------------------------|
| numeric    | continuous  | 1 (z-score, optional log) | MSE | Internal phylogenetic BM                  |
| integer    | count       | 1 (log1p + z) | MSE          | Internal phylogenetic BM                  |
| ordered    | ordinal     | 1 (integer + z) | MSE        | Internal phylogenetic BM                  |
| factor(2)  | binary      | 1 (0/1)     | BCE           | Phylogenetic label propagation            |
| factor(>2) | categorical | K (one-hot) | cross-entropy | Phylogenetic label propagation            |
| numeric(0–1) | proportion | 1 (logit + z) | MSE       | Internal phylogenetic BM                  |
| integer(ZI) | zi_count   | 2 (gate 0/1 + log1p-z) | BCE + cond. MSE | LP (gate) + BM (magnitude) |
| K numeric cols summing to 1 | multi_proportion | K (CLR + per-component z) | MSE (CLR) | Per-component BM on CLR |

Proportion and zi_count require explicit `trait_types` overrides — they are not auto-detected. ZI count uses two latent columns: column 1 is a binary gate (0=zero, 1=non-zero), column 2 is the log1p-z magnitude (NA when observed value is zero). Expected value prediction: `E[X] = P(non-zero) * E[count | non-zero]`.

**multi_proportion is declared differently from the others.** Not via `trait_types`, but via a separate `multi_proportion_groups` argument on `preprocess_traits()`, `impute()`, and `multi_impute()`:

```r
impute(df, tree, multi_proportion_groups = list(
  colour = c("black", "blue", "red", ..., "yellow")))
```

Zero handling: small `epsilon = 1e-6` added before `log()` so `log(0)` is safe; rows are re-normalised so the composition is preserved. Decoding: CLR values projected to sum-zero, then softmax → simplex. Row-level masking: on the latent scale the entire K-column composition is either observed or missing, so DAE corruption and val/test splits operate on whole rows. A partly observed input row is treated as missing for fitting; on completion its observed components are kept and the missing ones share the remainder in the predicted proportions. The K input columns are excluded from per-column type detection and replaced by ONE group entry in `trait_map` (key = group name, `input_cols = c(...)`, `levels = c(...)`, `mean`/`sd` as K-vectors).

`trait_map` (list of descriptors) is the single source of truth for type, latent-column range, levels, mean, sd, and log-transform flag. `preprocess_traits()` builds it; `fit_baseline()`, `fit_pigauto()`, `predict()`, and `evaluate()` all use it. **When touching encoding or decoding, change the encoder and decoder in sync and update every consumer of `trait_map`**.

Critical: because categorical traits expand to K latent columns, `length(trait_names)` and `ncol(X_scaled)` differ. Always use `colnames(data$X_scaled)` (latent names) when dealing with latent matrices, not `data$trait_names`.

### Multi-observation per species

When `preprocess_traits(traits, tree, species_col = "species")` is used, `data$X_scaled` has `n_obs` rows and `data$obs_to_species` maps each row to a species index. The GNN operates at species level: `scatter_mean(h, obs_to_species, n_species)` aggregates before message passing, and `index_select(1L, obs_to_species)` broadcasts back after. The baseline `mu` is species-level and is expanded to observation level in `fit_pigauto` before blending.

**Observation-level refinement** (v0.6.0+): when `covariates` are supplied in multi-obs mode, the model creates an `obs_refine` MLP (`nn_sequential(linear(hidden + n_user_cov, hidden), relu, linear(hidden, hidden))`) that re-injects user covariates after the species-level broadcast via a residual connection: `h = h + obs_refine(cat(h, user_covs))`. This allows different observations of the same species to receive different predictions based on their covariate context (e.g., CTmax at 20°C vs 30°C acclimation). The refinement is controlled by `n_user_cov` in model_config; when 0, no refinement MLP is created. The bundled `ctmax_sim` dataset + `tree300` exercises this code path. Benchmark: `script/bench_multi_obs.R`.

### Liability encoding (Phase 1 of Level C — shipped; first written for v0.8.0-alpha)

`R/liability.R` formalises the liability interpretation of each trait type
as the foundation for a future joint multivariate-BM baseline. Continuous
types ARE their liability (identity / log1p / logit / CLR on the
preprocessed latent scale). Binary uses a 1D threshold at 0. Ordinal uses
K-1 thresholds. Categorical uses K liabilities with an argmax constraint
(plug-in approximation; exact Gibbs in Phase 6 EM).

`estep_liability(tm, observed, mu_prior, sd_prior)` is the single dispatcher
that all Phase 2+ code should call to compute per-cell posterior mean/var
of a liability given an observation. One non-obvious detail: for `ordinal`,
`observed` comes z-scored from `X_scaled`, so the dispatcher un-z-scores
before recovering the integer class index. Do not bypass this step when
calling `estep_liability_ordinal()` directly.

`fit_baseline()` now consumes this module through the threshold-joint and
OVR categorical paths (`R/joint_threshold_baseline.R`, `R/fit_baseline.R`);
`R/phylo_signal.R` uses it too.

### Joint multivariate baseline (Phase 2 of Level C — v0.8.0-alpha)

`R/joint_mvn_baseline.R` replaces per-column BM with a single joint MVN
fit across all BM-eligible latent columns (continuous, count, ordinal,
proportion, zi_count magnitude) via the in-house solver
`fit_mvn_bm_inhouse()` (`joint_solver = "inhouse"`, the default;
`joint_solver = "rphylopars"` is optional and needs that package). Captures
cross-trait phylogenetic correlation in the baseline — pigauto's gate
now closes onto a strictly better floor. Dispatch lives in
`fit_baseline.R`:

- Requires `length(bm_cols) >= 2L`, no `multi_proportion` traits, a `lambda_mode`
  other than `"cv"` / `"bayes"`, and that the threshold-joint route below was not
  chosen. If neither joint route is chosen, falls back to the per-column path. Multi-obs input is aggregated to
  species first (Phase 10, below).
- `joint_mvn_available()` is the gate; `fit_joint_mvn_baseline()` is the
  delegate.
- Single-trait data reproduces the per-column result within 1e-3.

Bench: `script/bench_joint_baseline.R` shows 33.7% RMSE lift on correlated
simulated BM data.

### Binary via threshold-joint baseline (Phase 3 of Level C — shipped; first written for v0.8.0-alpha)

`R/joint_threshold_baseline.R` extends the joint MVN baseline to binary
traits. Pipeline:

1. `build_liability_matrix()` applies `estep_liability(tm, observed,
   mu_prior = 0, sd_prior = 1)` to every observed binary cell (dispatcher
   routes to `estep_liability_binary`), leaving the posterior mean in a
   continuous liability column. Continuous cells pass through unchanged.
   Split-masked and missing cells are NA. Multi-obs input is aggregated to
   species first (Phase 10, below).
2. `fit_joint_threshold_baseline()` filters columns with fewer than 2
   observations and passes the rest to the selected joint solver as one
   combined liability matrix.
3. `decode_binary_liability()` converts posterior `N(mu, se^2)` back to
   `logit(pnorm(mu / sqrt(1 + se^2)))`, clipped to [0.01, 0.99],
   matching the LP path's output convention.

The dispatcher in `fit_baseline()` chooses threshold-joint when there is at
least one binary, ordinal or `zi_count` gate column, at least one BM-eligible
column (an ordinal column counts), and no `multi_proportion` trait; otherwise the Phase-2 continuous-only joint or the original per-column
paths fire. Unpopulated cols (filtered by the <2-obs guard) fall
through to the per-column BM / LP paths via `setdiff`, giving per-column
graceful fallback. B3 adds ordinal to the threshold-joint path via `estep_liability_ordinal`
(interval-truncated Gaussian). Ordinal liability is decoded back to
z-scored integer class via `decode_ordinal_liability()` for GNN
compatibility.

Nothing in `fit_pigauto()` / GNN changed: the baseline's `mu` for
binary cols is still logit-scale, so BCE and gate math are transparent.

The plug-in prior `N(0, 1)` is a standard first-iteration choice for
threshold models and remains the default (`em_iterations = 0L` in
`impute()`). Setting `em_iterations >= 2L` iterates the liability prior;
see `?impute` for what the iterated prior uses.

### Categorical via OVR K-fits (Phase 6 of Level C — shipped; first written for v0.8.0-alpha)

`R/ovr_categorical.R` is the stable categorical path. For each K-class
categorical trait, pigauto runs K independent `fit_joint_threshold_baseline()`
calls, each on a synthetic "is_class_k vs rest" binary column (the other
K-1 categorical cols are dropped from that fit's data). This is BACE's
OVR (one-vs-rest) strategy, which lifted their AVONET Trophic.Level
accuracy from ~42% to 72%.

Why not the single-fit path: putting all K one-hot categorical columns
into one joint fit is rank-(K-1) (the columns sum to 1 or sum-zero
post E-step). Even with column drops, the Rphylopars solver used when this was
written routinely hit singular-matrix errors on realistic data. Each OVR fit has
only 1 categorical-related column, so the joint fit stays well-conditioned.

Pipeline (all in `fit_baseline()`):

1. The continuous/binary/zi_gate joint threshold baseline runs first
   (Phase 2/3/5 path, unchanged).
2. For each categorical trait, `fit_ovr_categorical_fits()` builds K
   reduced pigauto_data objects and calls `fit_joint_threshold_baseline()`
   K times. Returns an `n x K` probability matrix.
3. `decode_ovr_categorical()` normalises the K independent probabilities
   into a row-stochastic distribution (clamp at 0.01, renormalise, return
   log-probs). Output matches the LP baseline's log-probability convention,
   so downstream BCE / cross-entropy and gate math is transparent.
4. If a single class-k fit fails (solver error), that column is left
   NA and `decode_ovr_categorical()` redistributes its share. If ALL K
   fits fail, the trait falls through to LP via the per-trait guard.

Cost: K joint-solver calls per categorical trait. For n <= 1000 and K <= 10
this is still fast relative to GNN training. For larger K consider LP.

The `include_categorical` / `cat_encoding` arguments from Phase 4 are
retired — OVR K-fits is the one path and there is no knob.

### Multi-obs support in Level-C baselines (Phase 10 — shipped in v0.9.0)

As of Phase 10, the joint MVN (Phase 2), threshold-joint (Phase 3),
and OVR categorical (Phase 6) paths all accept multi-obs input via
a private `aggregate_to_species()` helper in
`R/joint_threshold_baseline.R`. The helper collapses obs-level
`X_scaled` to species-level with per-type semantics:

- continuous / count / ordinal / proportion / zi_magnitude: species
  mean of non-NA observations
- binary / zi_gate: species mean, threshold at 0.5 (modal class)
- categorical: argmax of species-mean K-one-hot, written as one-hot
- multi_proportion: falls through to per-column path (unchanged)

Splits are masked in obs space BEFORE aggregation so leakage is
impossible; species-level splits are re-derived from the NA pattern
post-aggregation vs the originally-observed mask. Single-obs data
passes through unchanged, with obs-level masking preserved.

The four `!multi_obs` guards that previously blocked these paths
(two in the dispatch conditions, one in the OVR loop, one in
`build_liability_matrix`'s `stopifnot`) are removed in Phase 10.
`fit_baseline()` still returns species-level `mu`/`se` and the
downstream `fit_pigauto()` expansion via `obs_to_species` is
unchanged.

Because aggregation is lossy for discrete types (a 6/10 class-1
species becomes a single class-1 observation), users with strong
within-species discrete-trait variability should prefer single-obs
mode with a user-computed species summary.

### Soft-liability E-step for multi-obs aggregation (B1 — v0.9.0.9000-dev)

Phase 10's `aggregate_to_species()` threshold-at-0.5 / argmax-one-hot
rules lose evidence strength — a 6/10 class-1 species becomes a hard
class-1, identical to a 10/10. B1 adds an opt-in soft path via:

- `estep_liability_binary_soft(p, mu_prior, sd_prior)`: Rao-Blackwell
  convex combination `p * E[L|L>0] + (1-p) * E[L|L<0]`. Reduces to
  `estep_liability_binary` at `p ∈ {0, 1}`.
- `estep_liability_categorical_soft(p_vec, mu_prior, sd_prior)`:
  convex combination of K hard-E-step outputs; preserves sum-zero.

Activated via `multi_obs_aggregation = "soft"` on `impute()` /
`fit_baseline()`. Default remains `"hard"` for v0.9.0 back-compat.

Bench: binary accuracy consistently +1.4–2.4pp across all signal
regimes when using soft aggregation. Categorical mixed (helps high
signal, neutral/slight hurt at moderate).

### GNN-off arm (`gnn = FALSE` — 0.11.x dev, 2026-09-18)

`impute()` / `fit_pigauto()` / `multi_impute()` / `multi_impute_trees()` take
a `gnn` argument, `FALSE` by default. With `gnn = FALSE` no GNN is built and **the whole path makes
zero `torch::` calls** (the `impute()` preflight skips its device probe via
`probe_runtime = FALSE`; `fit_pigauto()` returns before `get_device()`;
`predict()` fills `latent_runs` in plain R). Invariants (the ones marked
[T] are asserted in `tests/testthat/test-gnn-off.R`; the rest are
contract clauses checked by review, not by a test):

- [T] Zero torch calls for `impute()`, `predict()`, `multi_impute_trees()`
  under `gnn = FALSE`; no-split fallback is pure baseline; covariates warn.
- Arms differ only in the GNN term: calibration runs `calibrate_gates()` with
  `delta_cal = mu_cal`, then `r_cal_bm += r_cal_gnn; r_cal_gnn[] <- 0`.
  `safety_floor` / `phylo_signal_gate` semantics are shared. The pure
  traditional-stats arm is `gnn = FALSE, safety_floor = FALSE,
  phylo_signal_gate = FALSE`.
- [T] `fit$baseline` (val/test-masked) feeds every scorer — `evaluate()`,
  `cross_validate()`, `summary()` — never `fit$baseline_full`.
  `fit$baseline_full` (`splits = NULL`, computed in `impute()` before
  `graph$D <- NULL`) is used by `predict()` only in production mode
  (no `baseline_override`, no `.mask_observed_idx`). Do not route a scorer to
  `baseline_full`; that is test-cell leakage.
- `predict()` stores the raw blend at every cell in `latent_runs` (as the
  GNN-on path does); observed cells are not overwritten there.
- With `gnn = FALSE`, user covariates can still enter the per-column numeric BM
  baseline (GLS mean, `R/fit_baseline.R`; averaged within species for repeated
  rows). The joint MVN, threshold-joint and one-versus-rest baselines omit them.
  `obs_refine` and `cov_linear` need `gnn = TRUE`. `gnn` must be a single TRUE/FALSE.
- Fit slots: `model_state = list()`, `model_config$gnn = FALSE`,
  `history` 0-row, `val_rmse`/`test_rmse` numeric (never NULL),
  `baseline$path` and `baseline_full$path` name the dispatch per trait. Both
  paths build the fit through the shared internal `build_pigauto_fit()`.
- Contract and acceptance ledger for the change:
  `docs/dev-log/arc/2026-09-18-gnn-off-contract.md`.

### Graph Transformer backbone (Phase 9 + B2 — v0.9.0)

`R/graph_transformer_block.R` defines `GraphTransformerBlock`, a
standard transformer-encoder block adapted for graph inputs:
multi-head attention with learnable per-head phylogenetic bias, FFN,
pre-norm, two residual skips. FFN output projection initialises to
zero so each block starts near-identity — preserves the gate-closed-
at-init safety when blocks are stacked.

**B2 rate-aware attention**: the attention bias is a per-head Gaussian
computed from raw squared cophenetic distances (`D_sq`):
`bias_h = -D_sq / (2 * softplus(log_bw_h)^2)`. Each head learns its
own bandwidth — one head can attend tightly (fast-evolving traits)
while another attends broadly (conserved traits). This is the
multi-scale attention pattern from Graphormer (Ying et al. 2021).
`build_phylo_graph()` returns `D_sq` alongside `adj`; `D_sq` persists
through training (not freed like `D`). Pre-B2 saved fits have
`D_sq = NULL` and fall back to the old `log(adj)` path.

`ResidualPhyloDAE` accepts three new hyperparams (defaults in parens):
- `use_transformer_blocks = TRUE` (new default)
- `n_heads = 4L`
- `ffn_mult = 4L`

When `use_transformer_blocks = TRUE`, the `n_gnn_layers` attention
layers are replaced by `n_gnn_layers` `GraphTransformerBlock`
instances. When `FALSE`, the legacy 2-layer single-head attention
stack runs unchanged. Both paths coexist — switching is cheap and
pre-Phase-9 saved `pigauto_fit` objects reconstruct via the legacy
path (via `cfg$use_transformer_blocks %||% FALSE` in
`predict.pigauto_fit`).

Runtime cost of the transformer path is ~25–30% slower per fit at
n=200 / 100 epochs. Benchmark (`bench_discriminative_phase9.R`):
transformer shows small RMSE lift in moderate/low signal scenarios
where the gate stays partly open; transformer and legacy produce
identical predictions in high-signal scenarios because the calibrated
gate closes and the delta contribution is zero regardless of arch.

Future work: self-supervised pretraining on a large tree corpus
(strategic roadmap option B) is expected to unlock bigger transformer
gains. Phase 9 ships the architecture; ceiling lift is future.

### Post-training (`fit_pigauto.R`)

After the training loop:
1. Val-set grid search picks a per-trait calibrated gate (continuous: MSE; discrete: 0-1 loss with absolute cell floor and half-A/half-B cross-check).
2. Conformal scores are computed from validation residuals (continuous/count/ordinal) → stored in the fit and used at prediction time for 95% coverage intervals.

## Repository layout

- `R/` — package source. Everything with an `@export` tag is user-facing.
- `tests/testthat/` — testthat 3rd edition. On 21 December 2026 there were 1,224 `test_that()` blocks in 143 `test-*.R` files (count them with `grep -rho 'test_that(' tests/testthat | wc -l` before quoting a number). The oldest files cover one broad area each (preprocess, graph, masking, fit-predict, mixed-types, multi-impute, multi-proportion, new-features); newer files are named after the behaviour or issue they pin.
- `BACE/` — a **separate, self-contained R package** (Bayesian phylogenetic imputation via MCMCglmm) used as a reference implementation and comparison baseline. It is **not tracked in this repository**: `.gitignore` lists `BACE/`, so it exists only as a local copy in some checkouts (the primary author's) and is absent from a fresh clone or worktree. Where it is present it has its own `R/`, `tests/`, `vignettes/`, and `DESCRIPTION`, and `Grep` and `Glob` results for generic terms (`impute`, `phylo`, `trait`) will include BACE files — always check the path prefix. BACE is comparator-only: pigauto has no installed bridge, `Suggests` dependency, export, or help page for it. `^BACE$` is in `.Rbuildignore`, and BACE's own tests are not part of pigauto's test suite. Do not modify BACE as part of pigauto work.
- `script/`: benchmark drivers, logs, and HTML/RDS outputs. Ignored by `R CMD build`. Key entries: `validate_avonet_full.{R,log,md,rds}` (full-scale validation), `bench_scaling_v031.{R,log,rds}` (scaling benchmark), `bench_avonet_missingness.{R,rds,md}` + `make_avonet_missingness_html.R` (missingness sweep), and the per-type benchmark suite: `bench_{continuous,binary,ordinal,count,categorical,proportion,zi_count,multi_proportion,missingness_mechanism}.R` (drivers) + `make_bench_*_html.R` (HTML generators). Historical generated pages were removed from `pkgdown/assets/dev/` for 0.11.0 and preserved under `dev/archive/cran-011-public-pages/` with a hash manifest; do not rerun a generator into the public asset directory without a new source and claim review. Anything named `bench_v2.*`, `bench_v3.*`, `bench_v4.*`, or `benchmark_*` is a stale snapshot from earlier phases.
- `dev/` — scratch experiments. Ignored by `R CMD build`.
- `avonet/`, `data/`, `data-raw/` — the bundled AVONET 300-species dataset and its build scripts.

## Uncertainty quantification design

pigauto reports **four distinct uncertainty quantities**; do not conflate them:

### 1. Baseline SE (analytic, BM conditional MVN)
Source: `R/bm_internal.R` → `bm_impute_col()`.
For continuous/count/ordinal/proportion traits: standard conditional-MVN formula,
`SE = sqrt(σ² (1 - h_i))` where `h_i = diag(R_mo R_oo⁻¹ R_om)`.
**Validity**: exact under Brownian motion; model-dependent (assumes BM is the true process).
**Used in**: `pred$se` for these trait types in single-observation mode (after delta-method back-transformation). With `species_col`, numeric `se` and all `se_latent` entries are `NA`: species-summary uncertainty omits within-species variation and uncertainty in the species mean. `coverage_95` is consequently unavailable. Do not replace these missing scales with zero or pool diagnostic draws.

### 2. Conformal prediction intervals (distribution-free, empirically calibrated)
Source: `R/fit_helpers.R` → `compute_conformal_scores()`.
After training, on the held-out validation set: `score_j = quantile(|truth - blended_pred|, ⌈(1−α)(1+1/n)⌉/n)`.
**Validity**: a nominal marginal prediction-interval target under exchangeable calibration and scored cells; clade-structured missingness can violate that condition. No Gaussian model is needed. The package has not certified 95% coverage across its supported regimes.
**Used in**: `pred$conformal_lower`, `pred$conformal_upper`. These are prediction bounds for individual cells, not confidence intervals for model parameters.

### 3. Multiple-imputation draws (`multi_impute()`)
The default `draws_method = "auto"` selects posterior draws for all-continuous traits with one row per species and no covariates or compositional groups. Otherwise it stops with the unsupported-input reason; diagnostics require explicit opt-in. Check `mi$draws_method` before fitting a downstream model.
- **`"posterior"`**: Posterior predictive imputations in the documented continuous-trait regime. Software eligibility does not establish inferential calibration; read the registered validation results. `with_imputations()` and `pool_mi()` admit these draws for the analyses described in the help page.
- **`"conformal"`**: Prediction-diagnostic draws centred on the fitted values, using the conformal residual quantile divided by 1.96 as a Normal standard deviation when available. This conversion does not make them proper multiple imputations.
- **`"mc_dropout"`**: Prediction-diagnostic independent latent-cell Gaussian perturbations scaled by baseline SD, combined with stochastic GNN passes when `gnn = TRUE`. These are not joint Brownian posterior draws. Conformal and MC-dropout draws are refused by `with_imputations()` and must not be pooled. The separate `multi_impute_analysis()` backend admits its own narrow analysis-aware regime.

### 4. `pred$se` for discrete types — uncertainty scores, not SEs
Binary: `min(p, 1-p)` — probability of being wrong (0 = certain, 0.5 = maximally uncertain).
Categorical: `1 - max(p_k)` — margin from certainty (0 = certain, (K-1)/K = maximally uncertain).
**These are not standard errors in the Gaussian sense.** Do not use them in Rubin's rules arithmetic. They are uncertainty scores for ranking/reporting. For MI draws, binary/categorical always use Bernoulli/Categorical sampling from the probability vector, not Normal draws.

### What NOT to do
- Do not use `pred$se` for binary/categorical as if it were a Normal SE.
- Do not back-calculate a "±1.96×SE" interval for discrete types.
- Do not use BM SE alone as a 95% interval. Inspect the conformal prediction bounds for a nominal held-out diagnostic, subject to their calibration assumptions.

## Tree uncertainty — prediction sensitivity

`multi_impute_trees(traits, trees = trees300, m_per_tree = 5L)` runs pigauto on each posterior tree, producing `T × m_per_tree` completed datasets. Each completion is conditional on a tree and `mi$tree_index[i]` records that tree. Use these outputs descriptively to assess prediction sensitivity across the tree sample. Neither tree-draw mechanism is validated for downstream fitting or pooling, and `with_imputations()` / `pool_mi()` refuse them.

**Compute cost grows with T.** Earlier GNN-on planning estimates were n=300 × T=50 ≈ 25–50 min, n=5,000 × T=50 ≈ 4–8 hr, and n=10,000 × T=50 ≈ 17–33 hr. They are not measurements of the current GNN-off default. Estimate the actual tree/sample setting before a campaign.

**Implemented tree sharing:** `share_gnn = TRUE` trains one GNN on the reference tree when `gnn = TRUE`, then recomputes the baseline per tree. The default `gnn = FALSE` trains no GNN. All tree completions are descriptive prediction-sensitivity outputs and are refused by downstream pooling.

## Non-obvious gotchas

### `.Rbuildignore` is wide

`BACE/`, `script/`, `dev/`, `useful/`, `avonet/`, `checkpoints*`, `data-raw/`, and a few others are excluded from the built package. New files placed in those directories will not ship. If you need something in the installed package, put it in `R/`, `inst/`, `data/`, `man/`, `vignettes/`, or `tests/`.

### `k_eigen = "auto"` scales with tree size

`build_phylo_graph()` picks `k_eigen` adaptively: 4 for ~30 tips, 15 for 300, up to 32 for 640+. When writing tests with tiny trees (≤40 tips), pass a small explicit `k_eigen` or let `auto` handle it, but expect different numeric results across tree sizes.

### Gate initialisation depends on trait type

`fit_pigauto()` sets `res_raw` to `logit(target / gate_cap)` after building the model, which overwrites the `-1` set in `ResidualPhyloDAE$initialize`. The effective gate starts at 0.135 for continuous, count, proportion and `multi_proportion` columns and for the `zi_count` magnitude, and at 0.10 for binary, categorical and ordinal columns and the `zi_count` zero/non-zero column. Do not start discrete gates near 0: that killed the gradient through the sigmoid and stopped the GNN from learning discrete corrections. The calibrated gate can still close to 0 after training.

### Multi-obs code path in `fit_pigauto.R`

Several spots switch behaviour on `multi_obs`: baseline expansion (`MU <- MU_species[obs_to_sp, ]`), the `torch_tensor(obs_to_sp, ..., torch_long())` creation, and the `obs_to_species` argument passed to the model forward. If you add a new input tensor that is computed at species level, remember to expand it, and vice versa for observation-level tensors going into the GNN.

### pkgdown GitHub Actions on pull requests

`.github/workflows/pkgdown.yaml` has a job-level `if: github.event_name != 'pull_request'` that skips the entire pkgdown job on PR events. This is deliberate. The job attaches to the `github-pages` environment at job level (for the deploy step), and that environment has a protection rule that only allows `main` to deploy. The environment check fires BEFORE any `step: if` filter, so PR runs would always fail at the env gate even though the Upload/Deploy steps were themselves already conditionally skipped on PRs. Skipping the whole job on PRs eliminates the spurious red X on PR checks. Do not remove the job-level `if` without splitting into a separate build-on-PR job that does not attach to the `github-pages` environment.

<!-- shinichi-hub -->
> Read \`~/shinichi-brain/AGENTS.md\` first; this repository's rules override the personal hub where they differ.

## Graft is optional in this repository

This rule overrides the generated Graft section below, the Graft MCP server's instructions, the
`graft` skill and `.cursor/rules/graft.mdc`. Use Graft for unfamiliar code and before changing a
shared function, when this checkout has a current graph. Use grep for exact names and small edits.
Read the source lines and confirm callers with grep before acting: Graft can miss callers when two
functions share a name. If Graft or its graph is missing, carry on without it. Never run
`graft build --deep`.

<!-- graft:start -->
## Graft — repo context graph

This repo is indexed in `graft/`: small linked markdown nodes that explain each
system and carry exact file:line spans, kept in sync with the code through git.

For ANY task here — understanding how something works, finding where code lives,
or scoping a change — get context from the graph before grepping or opening
source files. Re-ask freely (it's cheap) and reuse literal identifiers you
already have (symbol, error string, file name) as the query. New to this repo?
Run `graft map` first — a token-budgeted orientation (dir clusters, hubs,
hotspots), no LLM, no key.

- Run `graft ask "<your question>" --source` → ranked nodes with the relevant
  code spans inlined (each hit's ≤8-line crux by default; `--full` for whole
  definitions when the crux isn't enough). Match the tool to the task shape:
  for understanding or editing, the top node IS the answer — cite its
  `covers:` file:line spans and edit straight from `--source`. For
  exhaustive tasks ("every occurrence / every caller of this pattern"), ranked
  results are top-N, not complete — run `graft grep "<literal>"` instead
  (exhaustive over indexed files, grouped by enclosing symbol), falling back
  to raw `grep -rn` only for unindexed files.
- `graft skeleton <file>` → every definition's signature + span, ~10× cheaper
  than reading the file; use it to skim an API surface.
- `graft callers <symbol>` gives precomputed, exact edges — who calls this.
  Add `--direction out` for what it calls, or `--depth N` to walk
  transitively for the full blast radius. For structural questions, skip
  ranking and use this directly.
- Or browse: `graft/INDEX.md` lists every node; follow the links.
- Monorepos and folders of multiple repos rank fairly across sub-projects —
  hits carry `[scope/]` labels naming which one they're from. Narrow with
  `graft ask "<task>" --in <scope>/` once you know where you're working.

If a returned span is truncated ("+N more lines"), open the file at that exact
range before finalizing. Only open source files when a node genuinely lacks a
needed detail, and then at the exact file:line the node points to — never
re-read whole files.

After big code changes, refresh the graph with `graft build` (deterministic,
no API key, $0).
<!-- graft:end -->
