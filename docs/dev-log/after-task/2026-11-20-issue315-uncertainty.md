# Issue #315 uncertainty reporting and MI routing

## 1. Goal
Correct the misleading observation-level uncertainty in #315, make inferential
MI distinct from diagnostic completions, and explain the usable routes to Ed.

## 2. Implemented
Numeric record-level SEs and latent SEs are NA with species_col. Printed results
and se_note explain why; baseline coverage is consequently unavailable.
Conformal prediction bounds and binary/categorical scores are retained.
Auto MI stops on unsupported data. Explicit conformal diagnostics refuse an
unavailable numeric scale rather than treating it as zero.
The guide distinguishes missing-value predictive uncertainty from coefficient
uncertainty. A separate design records the unimplemented repeated-observation
posterior sampler and its validation requirements.

## 3a. Decisions and Rejected Alternatives
Do not manufacture proper MI by adding independent residual noise. Do not remove
predictive conformal diagnostics. Do not label a reporting repair as a new
hierarchical inference method. Preserve r_cal = 0 and current point predictions.
Assumptions made without asking: reply to Ed on his #315 GitHub issue; develop in
an isolated clone of merged main 7275f725, leaving other lanes untouched.

## 4. Files Touched
- `AGENTS.md`
- `DESCRIPTION`
- `NEWS.md`
- `R/evaluate_imputation.R`
- `R/impute.R`
- `R/multi_impute.R`
- `R/predict_pigauto.R`
- `README.md`
- `docs/design/2026-11-20-repeated-observation-mi.md`
- `docs/dev-log/after-task/2026-11-20-issue315-uncertainty.md`
- `man/evaluate_imputation.Rd`
- `man/fit_baseline.Rd`
- `man/fit_pigauto.Rd`
- `man/impute.Rd`
- `man/multi_impute.Rd`
- `man/predict.pigauto_fit.Rd`
- `tests/testthat/test-community-surface.R`
- `tests/testthat/test-coverage-100-mi.R`
- `tests/testthat/test-cran-audit-defaults.R`
- `tests/testthat/test-draws-auto.R`
- `tests/testthat/test-multi-impute.R`
- `tests/testthat/test-multi-obs-uncertainty.R`
- `tests/testthat/test-new-features.R`
- `tests/testthat/test-safety-floor.R`
- `vignettes/gnn-architecture.Rmd`
- `vignettes/multiple-imputation.Rmd`
- `docs/dev-log/after-task/2026-11-20-issue315-ed-draft.md` (unsent reply)

## 5. Checks Run
Before repair: the new regression test produced eight substantive failures for
zero/misleading SE reporting plus a test-fixture argument error, corrected from
joint to exact. After repair: focused tests 519 assertions, 0 failures, 0 warnings,
0 skips (13.2 s). Roxygen documentation regenerated.
Final `rcmdcheck::rcmdcheck(args="--no-manual")`: 0 errors, 0 warnings,
0 notes, 7m25s; vignettes built successfully. Installed test suite: 5,613
passes, 0 failures, 157 test warnings and 90 skips (distinct from check status).
Source checks: multi-obs + multi-impute 237 passes/7 warnings; new-features
113 passes/38 warnings; community/docs/safety 213 passes/16 warnings/1 skip.
The new issue315 regression has 48 passing assertions, including GNN-enabled
and wholly missing species paths. Test warnings are retained in the log rather
than presented as a warning-free test run. Source pkgdown consistency and both
modified vignette renders passed; `git diff --cached --check` passed.
The first check used a tarball built before three existing tests were adapted
to the new refusal contract; all three passed in the final full check.
The brain close-out compiler passed. No real-data or inferential coverage
campaign was run.

## 6. Tests of the Tests
The new tests failed against the original predictor's SE outputs and coverage;
point-prediction preservation and retained single-observation SEs are checked.
Auto-routing tests were changed to assert refusal rather than diagnostic fallback.

## 7a. Issue Ledger
#315: reporting/routing repair implemented, real-data rerun pending/unavailable.
#260: observation-level covariate/inference limitations remain; not fixed here.
#259: factor-covariate lambda issue is separate; not changed here.
#250/#251: read as narrow real-data evidence, not universal calibration evidence.
#313/#314: acknowledged merged handover; no edits to that lane.

## 8. Consistency Audit
Checked predict -> impute -> evaluate, numeric/discrete/multi-draw SE consumers,
explicit conformal sampling, auto-route tests, README, help and MI/GNN guides.
Internal species-summary baseline SEs remain unchanged for prediction machinery.

## 9. What Did Not Go Smoothly
The shared local checkout was an August branch with unrelated dirty files;
source inspection and implementation use current merged main instead. Sandbox
network resolution prevented downloading Ed's gist; no claim of rerunning his
12,571-record data. The initial fixture used a nonexistent method name, corrected
before the passing check. Roxygen also normalized whitespace in two help files.

## 10. Known Residuals
No repeated-observation posterior sampler or new coverage validation. Existing
posterior inferential limits still apply. Conformal validity is conditional on
calibration assumptions. Single-observation diagnostic fallback-scale conversion
limitations remain as documented. Final package check passed. Publication is
blocked: GitHub create_tree returned 403 (integration lacks write access), shell
network cannot reach GitHub, and the browser is signed out. No remote branch,
PR or Ed comment has been created. The unsent reply is retained separately.
Draft self-review: claims match current source and tested scope; no new sampler
or calibrated coverage is claimed. Style: 4/5, technical detail retained because
Ed needs to distinguish the two uncertainty targets.

## 11. Team Learning
Memory receipt: D-315 (2026-10-02 defaults), pigauto dossier, split-conformal
explainer, r-package-engineer and validation-harness informed the work. Current
main overrides stale working-tree instructions as evidence of implementation.
Golden Set: no brain memory-regression run; executable package
regressions were used for this known reporting/routing class. No brain writes.
Keep the uncertainty target explicit: cell predictive SD is not a pooled
coefficient SE; increasing M does not supply omitted variance components.

## 12. Cross-Product Coverage
Covers numeric multi-obs SE suppression in production/evaluation and single/multi
prediction draws; discrete scores retained; explicit conformal diagnostics and
posterior auto eligibility; documentation of the fixed-effect pooling target.
This does NOT cover a new hierarchical sampler, general mixed-type inference,
new covariance/variance pooling, grouped research-protocol validation, or a
reproduction of Ed's unavailable real-data files.
