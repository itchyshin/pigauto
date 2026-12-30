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
   (b) a 95% interval of its own for each gap (conformal widths on request);
   (c) multiple imputation over a posterior sample of trees;
   (d) repeated rows and covariates in the same joint model;
   (e) active-imputation guidance via `suggest_next_observation()` (added 2026-04-30 evening): expected variance reduction (numbers, ordered classes, compositions) and entropy reduction (yes/no and unordered classes) over all currently-missing cells per candidate observation, from the fitted joint model since 0.14.0.9000 (`R/active_joint.R`); the older one-trait formulas in `R/active_impute.R` serve results of the older model. To my knowledge no other phylogenetic-imputation package exposes a sampling-design helper.
   Recommendations that compromise any of these need an explicit case for why the trade-off is worth it. Suggesting "replace pigauto's joint model with phylolm" is wrong on its face because phylolm is monotype continuous and would dismantle (a). Suggesting "use Rphylopars" is similarly wrong unless you can show the proposal preserves all five.

3. **The joint model is the default path.** Code: `R/joint_latent_baseline.R`, `R/tree_reml2.R`, `R/mi_joint.R`; repeated rows: `R/row_*.R`. `R/bm_internal.R` serves the older model and fallbacks. A change to the joint model reaches both `impute()` and `multi_impute()`, so estimate effort accordingly, and when in doubt scope the change as "add a parameter, default off" rather than "replace."

4. **Avoid superlatives without evidence.** "Highest leverage", "best of best", "definitive", "the next strategic move" — do not use these unless you've compared against alternatives. If the user has used the phrase first, do not echo it back as if it were ground truth.

5. **When proposing a change, scope it precisely.** Name the file paths, what's in scope, what's out of scope, what tests change, what benches need re-running, expected wall-time. "1-2 days" without a file-level breakdown is a guess, not an estimate.

6. **Pre-existing limitations vs new bugs.** Distinguish "this code path was always like this" from "this code path regressed recently." The strict val-floor type-restriction (April 2026 bug) was a new bug. The BM-fixed-at-λ=1 baseline (since v0.5) is a pre-existing design choice. Both might be worth changing, but the framing differs.

7. **Compare against pigauto's existing benches before claiming novelty.** Before claiming "pigauto loses to X", check whether pigauto already has a bench against X and what it shows. Do not run a new comparison and report it as the headline finding without first reading what is already known.

8. **Honest scope when the user asks "what could we do more?"** Answer with two or three defensible items, not ten plausible-sounding ones. Each item should have a measurement that motivates it, not a hunch.

When in doubt, prefer the smallest defensible claim and ask before extrapolating.

## Project

`pigauto` imputes phylogenetic trait data. `impute()` and `multi_impute()` use one joint model of all traits: a tree part and a non-tree part, fitted by REML, with its own lambda per trait and its own interval per gap. It takes covariates and repeated rows. `multi_impute()` draws around the REML fit, 50 data sets by default. Optional: `trait_model = "older"` (deprecated), `interval_method = "conformal"`, `draws_method = "posterior"` (MCMC, continuous traits), `gnn = TRUE`. C++ sits in `src/` (for example `src/tree_fast.cpp`, `src/ep_sweep.cpp`), so rebuild after editing it. The `threads` argument (default at most 2) limits the cores a call uses (`R/threads.R`). See `README.md` for the user-facing API; this file documents the internals.

<!-- This preamble intentionally states no current version number: this file is
     re-read every session and cannot be kept current, so it must make no current-state
     claims. `DESCRIPTION` (`Version:` field) and `NEWS.md` (topmost heading) are the
     ground-truth version ledgers. Historical feature markers like "(v0.6.0+)" or
     "v0.8.0-alpha" below describe when a feature appeared and remain valid. -->

**A note on "residual"**: the legacy network class is named `ResidualPhyloDAE` because its GNN layers use ResNet-style residual skip connections. The GNN output `delta` is **not** a statistical residual `y - baseline`. It is trained end-to-end via type-appropriate loss (MSE / BCE / cross-entropy) on the blend, not on `y - baseline`. Do not re-introduce user-facing prose that describes the GNN as "learning a residual from the baseline".

## Common commands

```r
# First-time setup (after a fresh clone or torch upgrade)
devtools::install()
torch::install_torch()
```

Tests live in `tests/testthat/` (testthat 3rd edition). There is no linter or formatter configured — match surrounding style.

## Architecture

### The optional network (`gnn = TRUE`)

Fill = (1 - r) * baseline + r * network, where the baseline is the joint model and `r` is a gate per latent column, chosen after training on held-out values (`fit_pigauto.R`, `gate_method`, default `"cv_folds"`). **`r = 0` must stay a valid fallback**: when the baseline is already optimal the gate closes and the network is a no-op. **Do not remove this safety without understanding why it exists**; without it the network degrades discrete accuracy on data with high phylogenetic signal.

The default `network = "columns"` is `ColumnGraphNet`; `network = "legacy"` (deprecated) is `ResidualPhyloDAE` (both in `R/model_residual_dae.R`).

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
| `pigauto_mi` | `multi_impute()` | `datasets` (list of M; only joint and posterior draws are admitted for pooling, conformal and MC-dropout draws are prediction diagnostics), `m`, `pooled_point`, `se`, `imputed_mask`, `tree`; `fit` is NULL for joint and posterior draws |
| `pigauto_mi_trees` | `multi_impute_trees()` | as `pigauto_mi`, plus `tree_index` and `trees` |
| `pigauto_analysis_mi` | `multi_impute_analysis()` | analysis-aware datasets admitted to `with_imputations()` |
| `pigauto_mi_fits` | `with_imputations()` | list of M downstream fits (or `pigauto_mi_error` for failed draws) |
| `pigauto_pooled` | `pool_mi()` | tidy data.frame with Rubin's-rules pooled coefficients (`estimate`, `std.error`, `df`, `fmi`, `riv`, ...) |

`evaluate_imputation()` returns a wide-format data.frame. Most types populate `rmse` / `pearson_r` / `mae` / `accuracy` / `brier` / `spearman_rho`. `multi_proportion` additionally populates three compositional-specific columns: `aitchison` (Euclidean distance in CLR space — the natural compositional metric), `rmse_clr` (RMSE on z-scored CLR latent, comparable to continuous RMSE), and `simplex_mae` (mean abs error on the decoded proportions). Other types carry `NA` in these columns.

The pipeline functions are for fine-grained control and for writing benchmarks. For the supported multiple-imputation → downstream-inference workflow, see `R/multi_impute.R` (joint draws, the default) or `R/multi_impute_analysis.R` → `R/with_imputations.R` → `R/pool_mi.R` (Rubin 1987; Barnard & Rubin 1999; Nakagawa & Freckleton 2008, 2011). User-facing tutorial: `vignettes/mixed-types.Rmd` (rendered as `articles/mixed-types.html` on the pkgdown site) is the recommended walk-through on the bundled AVONET 300 mixed-type dataset. An older static HTML walk-through covering Paths A/B/C explicitly lived at `pkgdown/assets/pigauto_workflow_mixed.html` but was retired in 2026-05 to `dev/archive/` because version badges and BACE-comparison wording had gone stale; see `useful/pkgdown_page_rethink.md`.

### Trait-type handling

All eight types live in a single latent matrix:

| R class    | pigauto type | Latent cols | Loss (network) |
|------------|-------------|-------------|----------------|
| numeric    | continuous  | 1 (z-score, optional log) | MSE |
| integer    | count       | 1 (log1p + z) | MSE |
| ordered    | ordinal     | 1 (integer + z) | MSE |
| factor(2)  | binary      | 1 (0/1)     | BCE |
| factor(>2) | categorical | K one-hot in the data, K - 1 in the joint model | cross-entropy |
| numeric(0–1) | proportion | 1 (logit + z) | MSE |
| integer(ZI) | zi_count   | 2 (gate 0/1 + log1p-z) | BCE + cond. MSE |
| K numeric cols summing to 1 | multi_proportion | K (CLR + per-component z) in the data, K - 1 in the joint model | MSE (CLR) |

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

When `preprocess_traits(traits, tree, species_col = "species")` is used, `data$X_scaled` has `n_obs` rows and `data$obs_to_species` maps each row to a species index. The model for rows (`R/row_model.R`, `R/row_table.R`, `R/row_classes.R`) uses every row, with covariates split within and between species. The `obs_refine` MLP (re-injects user covariates per row) belongs to the legacy network only. The bundled `ctmax_sim` dataset + `tree300` exercises repeated rows.

**Compositions in the joint model** (`R/composition.R`). The latent joint model (and the model for rows in `multi_impute()`) takes a composition of K parts as K - 1 measured columns: the unscaled CLR values on their principal axes (an isometric log-ratio whose basis comes from the data, so the order of the parts changes nothing). Fits and draws are mapped back linearly to the K z-scored CLR columns; SEs per part combine the columns' SEs with their correlations (`species_cov`, plus the within-row covariance with repeated rows). The pairs of columns of one composition get no estimated prior (negative `prior_group` in `.joint_pmm_tree()`). The older model is unchanged.

### Older model (deprecated)

`R/joint_mvn_baseline.R`, `R/joint_threshold_baseline.R`, `R/ovr_categorical.R`, `R/liability.R`. Used with `trait_model = "older"`, `network = "legacy"` or settings that only it has, and for traits the joint model cannot take. `R/phylo_signal.R` also uses `R/liability.R`.

### GNN-off arm (`gnn = FALSE` — 0.11.x dev, 2026-09-18)

`impute()` / `fit_pigauto()` / `multi_impute()` / `multi_impute_trees()` take
a `gnn` argument, `FALSE` by default. With `gnn = FALSE` no GNN is built and **the whole path makes
zero `torch::` calls** (the `impute()` preflight skips its device probe via
`probe_runtime = FALSE`; `fit_pigauto()` returns before `get_device()`;
`predict()` fills `latent_runs` in plain R). Invariants (the ones marked
[T] are asserted in `tests/testthat/test-gnn-off.R`; the rest are
contract clauses checked by review, not by a test):

- [T] Zero torch calls for `impute()`, `predict()`, `multi_impute_trees()`
  under `gnn = FALSE`; no-split fallback is pure baseline; covariates warn
  (older model).
- Arms differ only in the GNN term: calibration runs `calibrate_gates()` with
  `delta_cal = mu_cal`, then `r_cal_bm += r_cal_gnn; r_cal_gnn[] <- 0`.
  `safety_floor` / `phylo_signal_gate` semantics are shared. The pure
  traditional-stats arm is `gnn = FALSE, safety_floor = FALSE,
  phylo_signal_gate = FALSE` (the defaults; turning either on is deprecated).
- [T] `fit$baseline` (val/test-masked) feeds every scorer — `evaluate()`,
  `cross_validate()`, `summary()` — never `fit$baseline_full`.
  `fit$baseline_full` (`splits = NULL`, computed in `impute()`) is used by `predict()` only in production mode
  (no `baseline_override`, no `.mask_observed_idx`). Do not route a scorer to
  `baseline_full`; that is test-cell leakage.
- `predict()` stores the raw blend at every cell in `latent_runs` (as the
  GNN-on path does); observed cells are not overwritten there.
- With `gnn = FALSE` the joint model uses covariates for all traits.
  `obs_refine` and `cov_linear` belong to the legacy network. `gnn` must be a
  single TRUE/FALSE.
- Fit slots: `model_state = list()`, `model_config$gnn = FALSE`,
  `history` 0-row, `val_rmse`/`test_rmse` numeric (never NULL),
  `baseline$path` and `baseline_full$path` name the dispatch per trait. Both
  paths build the fit through the shared internal `build_pigauto_fit()`.
- Contract and acceptance ledger for the change:
  `docs/dev-log/arc/2026-09-18-gnn-off-contract.md`.

### Graph transformer blocks

Both networks can use graph transformer blocks (`R/graph_transformer_block.R`): `network = "legacy"` by default, `ColumnGraphNet` when it has graph layers (repeated rows). The attention bias has one bandwidth per head, computed from `D_sq`. The FFN output starts at zero so each block starts near identity; keep that. Saved fits without `D_sq` use the older `log(adj)` path. After training, gates are chosen on held-out values.

## Repository layout

- `R/` — package source. Everything with an `@export` tag is user-facing.
- `tests/testthat/` — testthat 3rd edition. On 29 December 2026 there were 2,178 `test_that(` matches in 249 `test-*.R` files (recount with `grep -rho 'test_that(' tests/testthat | wc -l` before quoting). The oldest files cover one broad area each (preprocess, graph, masking, fit-predict, mixed-types, multi-impute, multi-proportion, new-features); newer files are named after the behaviour or issue they pin.
- `src/` — compiled C++ (Rcpp) for the joint model and the model for rows.
- `BACE/` — a **separate, self-contained R package** (Bayesian phylogenetic imputation via MCMCglmm) used as a reference implementation and comparison baseline. It is **not tracked in this repository**: `.gitignore` lists `BACE/`, so it exists only as a local copy in some checkouts (the primary author's) and is absent from a fresh clone or worktree. Where it is present it has its own `R/`, `tests/`, `vignettes/`, and `DESCRIPTION`, and `Grep` and `Glob` results for generic terms (`impute`, `phylo`, `trait`) will include BACE files — always check the path prefix. BACE is comparator-only: pigauto has no installed bridge, `Suggests` dependency, export, or help page for it. `^BACE$` is in `.Rbuildignore`, and BACE's own tests are not part of pigauto's test suite. Do not modify BACE as part of pigauto work.
- `script/`: benchmark drivers, logs, and HTML/RDS outputs. Ignored by `R CMD build`. Key entries: `validate_avonet_full.{R,log,md,rds}` (full-scale validation), `bench_scaling_v031.{R,log,rds}` (scaling benchmark), `bench_avonet_missingness.{R,rds,md}` + `make_avonet_missingness_html.R` (missingness sweep), and the per-type benchmark suite: `bench_{continuous,binary,ordinal,count,categorical,proportion,zi_count,multi_proportion,missingness_mechanism}.R` (drivers) + `make_bench_*_html.R` (HTML generators). Historical generated pages were removed from `pkgdown/assets/dev/` for 0.11.0 and preserved under `dev/archive/cran-011-public-pages/` with a hash manifest; do not rerun a generator into the public asset directory without a new source and claim review. Anything named `bench_v2.*`, `bench_v3.*`, `bench_v4.*`, or `benchmark_*` is a stale snapshot from earlier phases.
- `dev/` — scratch experiments. Ignored by `R CMD build`.
- `avonet/`, `data/`, `data-raw/` — the bundled AVONET 300-species dataset and its build scripts.

## Uncertainty quantification design

pigauto reports **four distinct uncertainty quantities**; do not conflate them:

### 1. Joint model SE
Source: the joint model (`R/tree_reml2.R`; repeated rows `R/row_*.R`). Each gap has its own SE, also with repeated rows for numeric traits (compositions can be NA there). Where `pred$se` is `NA`, `se_note` says why. Do not replace these missing scales with zero or pool diagnostic draws. It is model-dependent.

### 2. Prediction intervals
`interval_method = "auto"` gives value +/- 1.96 SE on the model scale where the SE is valid, else a conformal width (`R/fit_helpers.R`). They are in `pred$interval_lower` / `pred$interval_upper`; the `conformal_*` names are old copies that go in the next version. The package has not certified 95% coverage across its supported regimes. These are prediction bounds for single cells, not confidence intervals for model parameters.

### 3. Multiple-imputation draws (`multi_impute()`)
The default `draws_method = "auto"` selects joint draws (the joint model fitted by REML) for every trait type with one row per species; with several rows per species it selects the joint model for rows, for every trait type. `impute()` uses the same model and routes. The covariances are independent draws around the AI-REML fit (`dev/random_slopes/reml_draws.md`), not a long chain; tables with class traits and more than 100 species use four short chains (`R/joint_profile_draws.R`). A note names filled yes/no, ordered, categorical and zero-heavy count traits, whose slopes came out too close to zero in simulations. Compositions go through both (as K - 1 log-ratio columns, `R/composition.R`); diagnostics require explicit opt-in. Check `mi$draws_method` before fitting a downstream model.
- **`"joint"`**: The same draws as the default, by name. `with_imputations()` and `pool_mi()` admit them.
- **`"posterior"`**: The Markov chain, on request. Posterior predictive imputations in the documented continuous-trait regime. Software eligibility does not establish inferential calibration; read the registered validation results. `with_imputations()` and `pool_mi()` admit these draws for the analyses described in the help page.
- **`"conformal"`**: Prediction-diagnostic draws centred on the fitted values, using the conformal residual quantile divided by 1.96 as a Normal standard deviation when available. This conversion does not make them proper multiple imputations.
- **`"mc_dropout"`**: Prediction-diagnostic independent latent-cell Gaussian perturbations scaled by baseline SD, combined with stochastic GNN passes when `gnn = TRUE`. These are not joint Brownian posterior draws. Conformal and MC-dropout draws are refused by `with_imputations()` and must not be pooled. The separate `multi_impute_analysis()` backend (deprecated) admits its own narrow analysis-aware regime.

### 4. `pred$se` for discrete types — uncertainty scores, not SEs
Binary: `min(p, 1-p)` — probability of being wrong (0 = certain, 0.5 = maximally uncertain).
Categorical: `1 - max(p_k)` — margin from certainty (0 = certain, (K-1)/K = maximally uncertain).
**These are not standard errors in the Gaussian sense.** Do not use them in Rubin's rules arithmetic. They are uncertainty scores for ranking/reporting. Diagnostic draws of binary/categorical cells use Bernoulli/Categorical sampling from the probability vector, not Normal draws; joint draws come from the latent scale.

### What NOT to do
- Do not use `pred$se` for binary/categorical as if it were a Normal SE.
- Do not back-calculate a "±1.96×SE" interval for discrete types.
- Do not report a model SE as a confidence interval for a parameter. Intervals are prediction intervals for single cells.

## Deprecated parts

The list is in `NEWS.md`, "Old parts that will go in the next version". Use `.warn_deprecated_once()` (`R/joint_pmm.R`) for one message of one form per session, and `.quietly_deprecated()` where pigauto calls an old part itself. `tests/testthat/test-old-parts.R` checks each item; `helper-deprecated.R` silences them in older tests. Do not add new uses in code, help or pages.

## Tree uncertainty

`multi_impute_trees(traits, trees)` runs `multi_impute()` on each tree (`draws_method = "joint"`, the default since 0.14.0): 50 trees with one data set each, or several per tree when there are fewer trees. The data sets are draws of the tree and of the gaps given the tree, so `with_imputations()` (which passes the matching tree to a function with an argument `tree`) and `pool_mi()` take them (Nakagawa & de Villemereuil 2019). Evidence: `dev/release-0.14.0/trees.md`.

`draws_method = "mc_dropout"` and `"conformal"` are deprecated (for a prediction on each tree, run `impute()` on each tree). Those data sets are refused by pooling. `share_gnn`, `reference_tree` and `gnn` work there only.

**Compute cost grows with the number of trees**: one fit of the joint model per tree.

## Non-obvious gotchas

### `.Rbuildignore` is wide

`BACE/`, `script/`, `dev/`, `useful/`, `avonet/`, `checkpoints*`, `data-raw/`, and a few others are excluded from the built package. New files placed in those directories will not ship. If you need something in the installed package, put it in `R/`, `inst/`, `data/`, `man/`, `vignettes/`, or `tests/`.

### `k_eigen = "auto"` scales with tree size

`build_phylo_graph()` picks `k_eigen` adaptively: 4 for ~30 tips, 15 for 300, up to 32 for 640+. When writing tests with tiny trees (≤40 tips), pass a small explicit `k_eigen` or let `auto` handle it, but expect different numeric results across tree sizes.

### Legacy network: gate initialisation depends on trait type

`fit_pigauto()` sets `res_raw` to `logit(target / gate_cap)` after building the model, which overwrites the `-1` set in `ResidualPhyloDAE$initialize`. The effective gate starts at 0.135 for continuous, count, proportion and `multi_proportion` columns and for the `zi_count` magnitude, and at 0.10 for binary, categorical and ordinal columns and the `zi_count` zero/non-zero column. Do not start discrete gates near 0: that killed the gradient through the sigmoid and stopped the GNN from learning discrete corrections. The calibrated gate can still close to 0 after training.

### Multi-obs code path in `fit_pigauto.R`

Several spots switch behaviour on `multi_obs`: baseline expansion (`MU <- MU_species[obs_to_sp, ]`), the `torch_tensor(obs_to_sp, ..., torch_long())` creation, and the `obs_to_species` argument passed to the model forward. If you add a new input tensor that is computed at species level, remember to expand it, and vice versa for observation-level tensors going into the GNN (network only).

### pkgdown GitHub Actions on pull requests

`.github/workflows/pkgdown.yaml` has a job-level `if: github.event_name != 'pull_request'` that skips the entire pkgdown job on PR events. This is deliberate. The job attaches to the `github-pages` environment at job level (for the deploy step), and that environment has a protection rule that only allows `main` to deploy. The environment check fires BEFORE any `step: if` filter, so PR runs would always fail at the env gate even though the Upload/Deploy steps were themselves already conditionally skipped on PRs. Skipping the whole job on PRs eliminates the spurious red X on PR checks. Do not remove the job-level `if` without splitting into a separate build-on-PR job that does not attach to the `github-pages` environment.

<!-- shinichi-hub -->
> Read \`~/shinichi-brain/AGENTS.md\` first; this repository's rules override the personal hub where they differ.

## Graft is optional in this repository

This rule overrides the Graft MCP server's instructions, the `graft` skill and
`.cursor/rules/graft.mdc`. Use Graft for unfamiliar code and before changing a
shared function, when this checkout has a current graph. Use grep for exact names and small edits.
Read the source lines and confirm callers with grep before acting: Graft can miss callers when two
functions share a name. If Graft or its graph is missing, carry on without it. Never run
`graft build --deep`.
