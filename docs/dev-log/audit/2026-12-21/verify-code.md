# Independent verification of code.md findings C1–C6

Date: 2026-12-21. Verifier: rose (adversarial pass; read-only on package
files). Target: origin/main `df5547a3`, worktree
a scratch worktree.

Method: each cited line was re-read and each finding was rebuilt from scratch
with new seeds, new tree sizes (30–36 tips) and new data. All runs were
single-threaded `Rscript` with `pkgload::load_all()`. Scratch scripts are in
`docs/dev-log/audit/2026-12-21/repro/` (`c1.R`, `c1b.R`,
`c2.R`, `c345.R`, `c5.R`, `c6.R`). The full test suite and R CMD check were
not run. Tracking checks used `gh issue list --search` and
`gh pr diff --name-only` for the open draft PRs #358, #354, #349, #346 and #339.

Summary: all six findings hold up. Two "introduced by" attributions are wrong
(C1, C4): in both, the cited commit narrowed an older defect rather than
creating it. One speculative extension, in C5, points at a code path that
cannot reach the defect.

---

## C1 — numeric/integer 0/1 column declared `binary`

**Verdict: CONFIRMED.** The origin claim is wrong: the bug is older than the
reviewer says.

Code read: `R/preprocess_traits.R:686-688` accepts numeric 0/1 for `binary`.
`:883-886` sets the levels with `sort(unique(x))`, so they are `c(0, 1)`. The
decoder (`R/predict_pigauto.R:1405-1406`) returns `factor(..., levels = tm$levels)`.
`R/impute.R:882-899` (`build_completed()`) then applies `round()` (integer
branch) or `as.numeric()` (double branch) to that factor.

```r
# c1.R: seed 77, rtree(36), b = rbinom(36, 1, 0.4), 7 b cells NA
double 0/1 + binary override  : class(completed)=numeric; pred=0,0,0,0,0,0,0; completed=1,1,1,1,1,1,1
integer 0/1 + binary override : ERROR: 'round' not meaningful for factors
logical + binary override     : completed=FALSE,... (matches pred)       -> correct
logical, no override          : correct (type binary)
factor, no override           : correct (type binary)
double 0/1, no override       : type=continuous, completed = 0.44, 0.45, ... (no class is assigned)
integer 0/1, no override      : type=count, completed = 0, 0, ...

# c1b.R: build_completed() direct, factor prediction "1" into a double column
   b
s1 0
s2 2        <- predicted class "1" written as 2
# multi_impute(trait_types = c(b = "binary")), double 0/1 column, m = 3
conformal  : values in imputed b cells across datasets: 1,2
mc_dropout : values in imputed b cells across datasets: 1
```

**Regime.** The wrong result needs an explicit `trait_types = c(b = "binary")`
override on a numeric or integer 0/1 column:

- double 0/1: silently wrong. Class "0" is written as 1 and class "1" as 2.
- integer 0/1: `impute()` aborts.
- logical and factor columns: correct, with or without the override.
- Character columns: not run. They become factors and take the factor branch.

`multi_impute()` is affected under both draw methods; confirmed above for a
double column. The other `build_completed()` callers (`.conformal_draws()`,
which `multi_impute_trees()` also uses, plus `draws_conditional.R` and
`mi_posterior.R`) share the same branch. That is by code reading; I did not
run them.

Without an override, a numeric 0/1 column is auto-detected as `continuous`
and an integer one as `count` (`preprocess_traits.R:748-761`). Neither is a
binary model, but that is a separate design matter, not C1.

**Documented / tracked.** No test asserts the current behaviour. The only
binary-override tests (`test-input-checks-206-207.R:53`,
`test-trait-signal.R:37`) check rejection of non-0/1 columns. I found no
issue or open PR. PR #354 edits `R/impute.R` but not `build_completed()`.

**Origin check.** The reviewer says 606930bb "made binary accept numeric 0/1".
That is wrong. `git show 606930bb` shows the commit *added*
`.validate_declared_trait_type()`, where there had been no validation at all.
Before 606930bb any column could be declared `binary`. The commit narrowed the
accepted inputs and kept numeric 0/1 allowed. The defect itself comes from
the `build_completed()` branches (1f9d4a6d, 2026-04-08) combined with the
binary levels code (c1346e7e, 2026-04-06). It has been latent since about
2026-04-08.

**Severity: High within an opt-in regime.** The double case gives silent
wrong values and the integer case crashes. The override is the natural thing
to write for a 0/1 column.

---

## C2 — partly missing `multi_proportion` row is not on the simplex

**Verdict: CONFIRMED.**

```r
# c2.R: seed 404, rtree(34), 4-part Gamma composition
# row t15: p2 missing; row t17: p1, p3 missing; row t29: all missing
    rowsum
t15 0.9606
t17 0.9257
t29 1.0000
# imputed_mask flags only the originally-NA components; observed p1,p3,p4 at t15 kept unchanged: TRUE
```

**Regime.** Only when `multi_proportion_groups` is supplied and a row is
partly observed. Fully missing rows are fine. Single-obs was tested; multi-obs
uses the same `build_completed()` loop but I did not run it.

**Documented / tracked.** `R/preprocess_traits.R:82-84` documents that a
partly missing composition "is treated as missing as a whole". It does not
say that `$completed` keeps the observed parts and stops summing to 1. No
test covers partial rows: a grep of the multi-proportion tests for
"partial/partly" finds nothing. No issue or PR found.

**Origin.** Pre-existing since the `multi_proportion` type was added
(1cc22da6, 2026-04-15, v0.7.0). Confirmed.

**Severity: Medium.** The output is invalid, with no warning, but only in an
edge case that needs a partly observed row.

---

## C3 — `multi_impute_trees(draws_method = "conformal", seed = )` changes the caller's RNG

**Verdict: CONFIRMED.**

```r
# c345.R: seed 31, two rtree(32) with shared tips, caller seed 2024, pigauto seed 9
C3 mit conformal seed=9            : caller RNG preserved = FALSE
C3 mit mc_dropout seed=9           : caller RNG preserved = TRUE
ctrl multi_impute conformal seed=9 : caller RNG preserved = TRUE
mit default draws_method: c("mc_dropout", "conformal")
```

**Regime.** Only when `seed` is non-NULL and `draws_method = "conformal"`.
The default (`mc_dropout`) preserves the caller's RNG. The cause is the
`set.seed(seed_i)` at `R/multi_impute.R:835` inside `.conformal_draws()`,
which is reached from `multi_impute_trees.R:478-482` and `:691-695`.
`multi_impute_trees()` has no `withr::local_preserve_seed()`, whereas
`multi_impute()` has one at `multi_impute.R:605`.

**Documented / tracked.** The "Reproducibility" section
(`multi_impute_trees.R:188-200`) describes the seed offsets but makes no
promise to preserve the caller's state. #316 is open, and its fix comment
lists `impute`, `multi_impute`, `fit_pigauto`, `make_missing_splits`,
`cross_validate` and `simulate_benchmark`, but not `multi_impute_trees`.
`tests/testthat/test-rng-preservation.R` does not mention
`multi_impute_trees`. PR #358 edits `R/multi_impute_trees.R` but adds no
`preserve_seed` (I grepped its diff).

**Origin.** 1b1a1eda (2026-08-17, P1-11) threaded conformal draws into
`multi_impute_trees`. Confirmed with `git log -S'seed = t_seed'`.

**Severity: Low–Medium.** It is a side effect only: results are correct, but
the user's later random numbers change.

---

## C4 — `multi_impute_analysis(seed = )` changes the caller's RNG

**Verdict: CONFIRMED** for `lm` and `glm`; `lmer` was not run. The origin
claim is wrong.

```r
# c345.R: seed 5, n = 40, 4 x cells NA, caller seed 2024, pigauto seed 3
C4 mia lm  seed=3 : caller RNG preserved = FALSE
C4 mia glm seed=3 : caller RNG preserved = FALSE
```

**Regime.** Any `model` route when `seed` is non-NULL. The function calls
`set.seed(seed)` unguarded at `R/multi_impute_analysis.R:407`, `:436` and
`:471`. With `seed = NULL` (the current default) the caller's stream is
consumed, not reset, as documented.

**Documented / tracked.** `@param seed` (`:29-31`) makes no promise about
preservation. The function is not covered by #316's fix list or by
`test-rng-preservation.R`. No PR touches the file.

**Origin check.** The reviewer cites 1bdf8832 (2026-07-21). `git show 1bdf8832`
shows that commit changed `set.seed(seed)` to
`if (!is.null(seed)) set.seed(seed)` and moved the default from `seed = 1L`
to `NULL`. That *narrowed* the defect. The unguarded `set.seed()` dates from
219abb0a (2026-07-11, #146). Between those two dates it reset the caller's
RNG on every call by default.

**Severity: Low–Medium.** Same class as C3.

---

## C5 — unseeded `predict(n_imputations > 1)` on a `gnn = FALSE` fit repeats its draws

**Verdict: CONFIRMED, narrower than stated.** The draws repeat only when
nothing else uses the RNG between calls. The reviewer's `share_gnn`
extension does not apply.

```r
# c345.R: a runif(1) BETWEEN the two predict() calls
C5 identical across unseeded calls: FALSE
# c5.R: seed 31, rtree(32), impute(df, tr) with seed = NULL (gnn = FALSE default)
caller stream untouched by unseeded predict: TRUE
call1: -0.0351 0.6392 -0.3538  call2: -0.0351 0.6392 -0.3538
back-to-back unseeded calls identical: TRUE
loop call 1 : 9e-04 0.0328 1.2742
loop call 2 : 9e-04 0.0328 1.2742
loop call 3 : 9e-04 0.0328 1.2742
multi_impute seed=NULL draws: -1.2526 0.0811 -0.7492     (varies; unaffected)
```

**Mechanism.** `R/predict_pigauto.R:752-766` always saves `.Random.seed` and
restores it on exit. It calls `set.seed()` only when `cfg$seed` is non-NULL.
An unseeded call therefore draws from the caller's stream and then rewinds it.

**Regime.** All of the following must hold: a `gnn = FALSE` fit, a stored
`seed = NULL`, `predict(..., n_imputations > 1)`, and repeated calls with no
other RNG use between them. A loop of `predict()` calls is the realistic
case. `multi_impute()` itself is unaffected (verified above). The reviewer's
guess about `multi_impute_trees(share_gnn = TRUE)` is unlikely: `share_gnn`
reuses a GNN, so the fit has `gnn = TRUE` and does not take this `gnn_off`
branch. I did not run it.

**Documented / tracked.** `tests/testthat/test-gnn-off.R:180-187` pins both
identical repeated draws and an untouched caller RNG, but only for a fit with
`seed = 1L`. For a seeded fit that behaviour is intended. The unseeded case
is not pinned. `?impute` and `?fit_pigauto` (`@param seed`) say that NULL
"uses the current RNG stream". The call does read that stream, but it never
advances it, so the documentation is technically met and the user's
expectation is not. No issue or PR found.

**Origin.** 92edc738 (2026-09-19, #180). Confirmed.

**Severity: Low.** The draws are labelled per-cell baseline-SD diagnostics,
not MI draws, and the repetition needs back-to-back calls.

---

## C6 — zi_count magnitude loss counts baseline-filled values at observed zeros

**Verdict: mechanism CONFIRMED** by a deterministic probe. The effect on
predictions is not measured (no GNN training run).

```r
# c6.R: seed 606, rtree(30), 60% structural zeros, trait_types = c(z = "zi_count")
observed zeros: 15 ; magnitude NA at those rows: TRUE
magnitude-loss cells counted: 30 of 30 rows; non-zero rows: 15
loss with MU-filled zero rows: 0.4887  loss if zero-row magnitudes excluded: 0.7183
```

The probe reproduces `fit_pigauto.R:884-885` (`X_fill[is.na] <- MU`) and the
trait-level corruption (`:1104-1118`, which copies the gate's corruption flag
to `lc[2]`). It then calls the real `compute_mixed_loss()`. All 15 zero rows
enter the magnitude MSE with the baseline value as their target. The comment
at `utils_torch.R:186` ("non-zero observations") shows the intent was to
exclude them, so this is not intended behaviour.

**Regime.** Only with `gnn = TRUE` (not the default) and a zi_count trait,
which needs an explicit `trait_types` override because zi_count is not
auto-detected. Single-obs was probed. The `r_cal = 0` fallback is untouched.

**Documented / tracked.** None found. `test-compute-corner-loss.R` covers a
different zi_count bug, in calibration, not the training loss.

**Origin.** The loss is from ea86564c (2026-04-11), `X_fill` from b7d7b3a2
(2026-04-06), and trait-level corruption from 88438d2c (2026-04-07). Confirmed
as pre-existing.

**Severity: Low.** It degrades GNN training quality by an unmeasured amount
and does not produce invalid output.

---

## Does any finding affect the default `impute(traits, tree)` call?

**No**, for ordinary factor or numeric columns with no `trait_types`
override. The evidence:

- The defaults are `trait_types = NULL`, `multi_proportion_groups = NULL`,
  `n_imputations = 1L`, `seed = NULL` and `gnn = FALSE`; I checked with
  `formals(impute)`.
- C1 needs a `binary` override. In c1.R, factor and logical columns without
  an override complete correctly.
- C2 needs `multi_proportion_groups`.
- C3 and C4 concern other functions. `impute()` already preserves the
  caller's RNG (#316 fix).
- C5 affects only *follow-up* `predict(n_imputations > 1)` calls on the
  fit. The default `impute()` returns a single pass (`n_imputations = 1`).
- C6 needs `gnn = TRUE` and a zi_count override.

One caveat outside C1–C6: with no override, a numeric 0/1 column is imputed
as `continuous`, giving values like 0.44. A user who expects binary
imputation gets fractional values, and if they then add the override they hit
C1. That is a usability trap, not a wrong-value bug.

---

## Table

| ID | Reviewer's claim | Verdict | Severity (mine) |
|---|---|---|---|
| C1 | numeric 0/1 + `binary` override gives codes 1/2 (double) or a crash (integer), also in `multi_impute()`; introduced by 606930bb | CONFIRMED (double: silent wrong; integer: crash; `multi_impute` conformal and mc_dropout both wrong). Origin wrong: latent since about 2026-04-08; 606930bb narrowed it | High (opt-in regime) |
| C2 | a partly missing `multi_proportion` row does not sum to 1 | CONFIRMED (0.9606, 0.9257 on new data) | Medium |
| C3 | `multi_impute_trees(conformal, seed)` changes the caller's RNG | CONFIRMED; the `mc_dropout` default is safe; not in #316's fix list; PR #358 does not fix it | Low–Medium |
| C4 | `multi_impute_analysis(seed)` changes the caller's RNG; introduced by 1bdf8832 | CONFIRMED for lm and glm (lmer not run). Origin wrong: 219abb0a; 1bdf8832 narrowed it | Low–Medium |
| C5 | unseeded `predict()` on a `gnn = FALSE` fit gives identical draws | CONFIRMED but OVERSTATED: identical only when no RNG use falls between calls; the `share_gnn` extension does not apply | Low |
| C6 | zi_count magnitude loss trains on baseline values at zeros | Mechanism CONFIRMED (15 of 30 loss cells are zero rows with MU targets); effect size not measured | Low |
