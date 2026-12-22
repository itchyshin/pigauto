# code-2 M1 kernels audit (read-only), 2026-12-21

Scope: R/bm_internal.R, R/joint_mvn_baseline.R, R/joint_mvn_solver.R, R/henderson_s_inv.R, R/exact_conditional.R.

Files read fully: all five. Not read: R/pagel_lambda.R (called, not in scope).

Checked and found sound: conditional-MVN mean/SE arithmetic in `bm_impute_col` and `bm_impute_col_with_cov` (Cholesky solves, `h = colSums(W^2)`, correlation matrix used consistently); exact conditional back-scaling (obs x sqrt(d), mean / sqrt(d), var / d); held-out cells are masked before the fit in `fit_joint_mvn_baseline` (no leakage); latent-column indexing in `fit_joint_mvn_baseline`; columns with 1, 3 or 0 observed cells run without error under `lambda = "estimate"` for both predict methods.

## M1-1  Per-column joint path understates SE (var(y_obs) instead of REML sigma2)

- File: R/henderson_s_inv.R:326 (`henderson_bm_predict`), used by `.mvn_init_per_column` (R/joint_mvn_solver.R:305-309).
- Defect: `sigma2` defaults to `stats::var(y[obs])`, the marginal sample variance. Observed tips are phylogenetically correlated, so this underestimates the BM rate that `bm_impute_col` estimates by REML (`e' R^-1 e / (n_o - 1)`). The comment at R/joint_mvn_solver.R:255 says both paths "share the same numerical answer to ~1e-3"; true for the mean at lambda 1 and zero root, not for the SE.
- Scenario: 40-tip coalescent tree, one BM trait, 10 cells missing: Henderson SE / dense SE = 0.69 on average. The z-score SD of (truth - mu)/se over 40 seeds is 1.91 for Henderson and 1.04 for `bm_impute_col`. End to end, `fit_mvn_bm_inhouse(predict_method = "per_column")`, K = 2 independent BM traits, 30 seeds, 20 of 80 cells missing: SD of z = 1.97 (exact route: 1.26). `L_var` also feeds the Sigma M-step (`colSums(L_var)`), so Sigma is affected.
- Regime: K >= 2 joint baseline (continuous-family columns), single observation per species (or aggregated), `predict_method = "per_column"`, or the fallback when the exact route returns NULL (too many cells, singular Sigma). Not the default "exact" route for the SE itself, but exact still shows SD of z 1.26 here.
- Origin: long-standing (sigma2 line from 9d4782eb, 2026-05-17; SE block 58708ac2, 2026-08-08).
- Severity: wrong results (intervals/MI draws too narrow), moderate.
- Evidence: CONFIRMED. Scripts: M1-1.R and M1-1b.R.

## M1-2  Row order of L is not checked against tree tip order in the Henderson and exact paths

- File: R/joint_mvn_solver.R:642 (`R <- R[spp, spp]` aligns by name) vs R/henderson_s_inv.R:289 and R/exact_conditional.R:98-103 (rows used by position in `tree$tip.label`).
- Defect: the dense path respects rownames, the sparse paths silently assume tree order.
- Scenario: `fit_mvn_bm_inhouse(L[perm, ], tree)` with permuted rows gives predictions differing by up to 0.19 (exact) and 0.187 (per_column) from the tree-ordered call, matched by name. No error or warning.
- Regime: only a caller passing non-tree-ordered rownames. All in-package callers I read (`fit_joint_mvn_baseline`, `draw_conditional_bm`) pass tree order, so this is latent, not reachable from `impute()`.
- Origin: long-standing (Henderson path, 2026-05/08).
- Severity: edge case. Evidence: CONFIRMED (M1-2.R).

## M1-3  Roxygen default for `ridge` does not match the code

- File: R/bm_internal.R:291 says default 0.05; R/bm_internal.R:317 has `ridge = 0.0`.
- Origin: d0db8111 made the ridge default-off but left the doc. Severity: edge case (internal, `@noRd`); `fit_baseline` calls with the default, so covariate coefficients are unshrunk. Evidence: CONFIRMED (M1-3.R).
