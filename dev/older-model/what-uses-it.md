# What still reaches the older model

The older model is the baseline of pigauto 0.13.0: one tree signal shared by the traits, or one trait at a
time. It is deprecated now and is to be removed in the next version. Nothing is removed yet. Line numbers
are those of the commit that added this file.

Its entry point is `.fit_baseline_core()` (`R/fit_baseline.R:609`), with `.fit_baseline_auto()` (`:1867`)
and `.fit_baseline_route()` (`:1990`) above it.

## Routes a user reaches WITHOUT asking

These give no deprecation warning. They must be solved before anything is removed.

| Route | Where | When a user gets there | What would take its place | Test before removal |
|---|---|---|---|---|
| Fallback: the joint model cannot be fitted | `R/fit_baseline.R:540-557`; the NULL comes from `.fit_baseline_two_part()`, `R/joint_latent_baseline.R:1206`, and `.fit_baseline_latent()` (`:35`, its fit is in `tryCatch`) | A failed fit, or no trait that can enter the model. Applies to the filling fit, the fit with check cells hidden, each tree of `multi_impute_trees()` (`R/multi_impute_trees.R:732`) and each fold of `cross_validate()`. A warning or note from `.warn_two_part()` says so for the filling fit | An error with a clear reason, or a simpler setting of the joint model (for example a diagonal covariance) | How often it happens in small and odd tables; what each such table gets instead |
| Traits that the joint model does not cover | `R/joint_latent_baseline.R:1217` (`do.call(.fit_baseline_core, core_args)`) | Continuous-type trait with fewer than 3 species measured or no variation (`:88`); class trait with fewer than 3 species or one class (`:118`); composition with too few complete rows; one of the two parts of a zero-inflated count. A note says so | A small one-trait fill inside the joint code (the mean or the one value, and the BM kernel of `R/bm_internal.R`) | Fills, SEs and intervals for each of these cases, before and after |
| Saved fits | `R/save_load.R:95`, `predict()` in `R/predict_pigauto.R` | A fit saved by 0.13.0, or saved with the older model, is loaded and predicted. It uses its stored baseline and makes no new fit. `R/predict_pigauto.R:1252` and `:1620` keep older interval rules for such fits | Keep reading stored baselines, or stop with "refit" | Load a fit saved by 0.13.0 and predict, with and without the network |
| A supplied older `baseline` | `.pick_model()`, `R/joint_pmm.R:41` | `fit_pigauto(baseline = )` with a baseline that has no `joint_model` (made by 0.13.0, or by the older model). The older model then runs, also for the refit on all cells | Refuse such a baseline | The error message; `baseline_override` in `predict()` |

`multi_impute()` with its default draws does not use the older model. It stops for a trait that it cannot
draw (`R/mi_joint.R:44`). `multi_impute_analysis()` uses other packages and does not use it either.

## Routes a user has to ask for

All of these now warn (class `deprecatedWarning`, once in a session, `.warn_older()` in `R/joint_pmm.R:89`),
except where the table says otherwise.

| Route | Where | How a user gets there | What takes its place | Test before removal |
|---|---|---|---|---|
| `trait_model = "older"` | `R/impute.R:883`, `R/fit_pigauto.R:676`, `R/fit_baseline.R:386` | Directly, or through `...` of `cross_validate()`, `compare_methods()` (`R/evaluate.R:728`), `simulate_benchmark()` (`R/simulate_benchmark.R:119`), `multi_impute_trees()` (`R/multi_impute_trees.R:361`) | Leave it out | Each of these functions without it |
| Options `pigauto.joint_model = "shared"`, `pigauto.mar_shift = FALSE` | `.pick_model()`, `R/joint_pmm.R:41` | `options()` | Remove the options; say so if they are still set | `make_missing_splits()` also reads the option to give the cells of 0.13.0; decide whether that stays (`?make_missing_splits`) |
| Settings that only the older model has: `predict_method = "per_column"`, `lambda_mode`, `lambda_fixed`, `discrete_lambda`, `em_iterations`, `joint_solver`, `joint_refine_iter`, `multi_obs_aggregation`, `predict_route` | `.older_model_args()`, `R/joint_latent_baseline.R:946`; used at `R/fit_baseline.R:515`, `.hold_older()` (`R/joint_latent_baseline.R:984`; `R/impute.R:969`, `R/evaluate.R:729`, `R/simulate_benchmark.R:155`), and as an error at `R/fit_pigauto.R:731` | Any value other than the default (some only for some tables) | Leave them out. There is no joint-model version of `lambda_fixed` | Each argument gives a clear error after removal; `multi_impute_trees()` replays them from the fit config (`R/multi_impute_trees.R:700-728`) |
| `network = "legacy"` with `gnn = TRUE` | `.pick_model()`, `R/joint_pmm.R:41` | With `trait_model = "auto"` | `network = "columns"` (default), or run this network on the joint baseline, which is not tested enough (the package says so) | The vignettes and results that cite this network (`vignettes/gnn-architecture.Rmd`, `validation-results.Rmd`); saved fits of this network |
| `options(pigauto.route_margin_se)`, `options(pigauto.route_curve_guard)` | `R/joint_pmm.R:11-34` | `options()`. They act only inside the older model and do not select it. No warning | Remove with the model | None beyond the route tests |
| `multi_impute(draws_method = "joint", trait_model = "older")` | `R/multi_impute.R:930` | The argument is not used. It has its own warning, which now says that the older model is deprecated | Leave `trait_model` out | None |

## Related, but not the older model

- `multi_impute(draws_method = "conformal")` and `"mc_dropout"` (`R/multi_impute.R:977-1060`) and both
  methods of `multi_impute_trees()` (default `"mc_dropout"`, `R/multi_impute_trees.R:352`) are older ways to
  make draws. They call `impute()`, so they use the joint model unless one of the routes above applies. They
  are not deprecated here. Note that `multi_impute_trees()` has no default that draws from the joint model.
- `interval_method = "conformal"` is the interval rule of 0.13.0. It does not select the older model.

## Code that is shared and cannot simply be deleted

- `R/bm_internal.R` and `R/pagel_lambda.R`: also used by `R/active_impute.R`, `R/mi_posterior.R`,
  `R/tree_reml2.R`, `R/build_phylo_graph.R`.
- `R/joint_threshold_baseline.R`: the joint model uses `aggregate_to_species()` and `ordinal_thresholds()`.
- `R/liability.R`: `ordinal_class()` and `round_class()` are used by the joint model and `predict()`.
- `R/joint_mvn_solver.R`, `R/exact_conditional.R`, `R/henderson_s_inv.R`: `R/mi_posterior.R`
  (`draws_method = "posterior"`) and `R/tree_reml2.R` use some of their functions.
- `fit_baseline()` is exported and stays; its arguments of the older model would go.

## Tests that rely on the older model

Many test files set `trait_model = "older"`, the option `pigauto.joint_model = "shared"`, one of the settings
above, or call `.fit_baseline_core()`. Find them with
`grep -lE 'older|joint_model = "shared"|mar_shift|legacy|lambda_mode|per_column|fit_baseline_core' tests/testthat/test-*.R`.
The heaviest are `test-lambda-dispatch.R`, `test-coverage-100-prediction.R`, `test-lambda-per-type.R`,
`test-new-defaults.R`, `test-issue379-honest.R`, `test-route-choice.R` and `test-graph-parts.R`.
Before removal, sort each block: (a) about the older model only, delete with it; (b) a check of shared
behaviour that happens to use the older model, rewrite for the joint model; (c) a fixed number from 0.13.0,
delete. `tests/testthat/helper-older-model.R` marks the deprecation warning as given for the other tests.

## Proposed order of removal

1. Count how often the two automatic routes run (fallback and uncovered traits) on the test tables and on
   odd small tables.
2. Give uncovered traits a small one-trait fill in the joint code. Test fills and intervals.
3. Replace the fallback by a simpler joint fit or a clear error. Test it.
4. Decide on saved fits and supplied baselines of 0.13.0.
5. Decide on `network = "legacy"`: remove it, or keep it on the joint baseline with new tests.
6. Turn `trait_model = "older"`, the options and the settings into errors.
7. Delete `.fit_baseline_core()`, `.fit_baseline_auto()`, `.fit_baseline_route()`, `.older_model_args()`,
   the OVR and threshold-joint paths, and then every function of the shared files that no caller is left for.
