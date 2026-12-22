# Independent verification of code-2 findings M1-1 to M3-4 (main core)

Date: 2026-12-21. Checkout: this lane at HEAD `1961487b`. `git diff df5547a3 HEAD -- R tests` is empty, so the
package code is identical to origin/main `df5547a3`.

Method: I read each cited line myself, then wrote a new reproduction for each finding. Each one uses a
different seed, a different tree generator or tree size, and different data from the reviewer's script.
Everything ran single-threaded (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`) with
`pkgload::load_all(".")`, and each script finished in under 10 s. Scripts are in the session scratchpad
under `wf/verify-main-core/` (`V-<id>.R`), outside the repository. No file under `R/`, `tests/`, `man/`
or any other package path was edited. Three scripts swap a function in memory with `assignInNamespace()`,
but only to measure attribution and reachability, never to produce a verdict. Tracking checks:
`gh issue list --state all` keyword searches found no issue covering any of these findings. Open drafts
#358, #349, #346 and #339 touch none of the cited files. #354 touches `R/fit_pigauto.R`, but its diff
does not touch `split_val_cal_conf()`, `calibrate_gates()`, zi_count handling or seeding.

Default-call reference (`R/impute.R:460-495`): `gnn = FALSE`, `safety_floor = FALSE`,
`phylo_signal_gate = FALSE`, `conformal_split_val = FALSE`, `multi_obs_aggregation = "hard"`,
`em_iterations = 0L`. `fit_baseline()` defaults to `predict_method = "auto"` (`R/fit_baseline.R:322`).

---

## M1-1: `henderson_bm_predict()` defaults `sigma2` to `var(y_obs)`

**Verdict: CONFIRMED.** Regime: the in-house joint solver with K >= 2, continuous-family columns on the
per-column route. That includes traits that `predict_method = "auto"` (the default) sends to the
per-column route, not only explicit `predict_method = "per_column"` calls or fallbacks.

Code: `R/henderson_s_inv.R:326` `if (is.null(sigma2)) sigma2 <- stats::var(y[obs_idx_local])`. The only
callers, `R/joint_mvn_solver.R:305,309`, never pass `sigma2`. The dense kernel
`R/bm_internal.R:173-176` uses the REML GLS residual variance. The comment at
`R/henderson_s_inv.R:271` admits that the two SEs differ "up to the σ² estimator". The comment at
`R/joint_mvn_solver.R:255` ("share the same numerical answer to ~1e-3") is true for the mean only.

`V-M1-1.R` (35 seeds of `ape::rtree(36)`, BM with root value 2, 9 cells missing; the mean is centred
the same way the solver centres it):

```
SE ratio henderson(default)/dense: mean 0.861  range [0.572, 1.397]
SE ratio henderson(REML sigma2)/dense: mean 1.0000
var(y_obs)/sigma2_REML: mean 0.773
SD of z: dense 1.04  henderson-default 1.33   cov95 dense 0.95 henderson 0.89
fit_mvn_bm_inhouse K=2: z SD per_column 1.29, exact 1.23; cov95 per_column 0.87 exact 0.89
```

When the REML `sigma2` is passed explicitly, the ratio becomes exactly 1.0000. The whole gap therefore
comes from the `sigma2` default.

Reach to the default call: `V-M1-1d.R` runs `fit_baseline(pd, tree, splits, seed = 1)` with all
defaults (n = 200, two continuous traits). `auto` chose `per_column` for **both** traits. The SE ratios
against the dense REML kernel were 0.520 and 1.445. The SE is therefore miscalibrated in both
directions, not only understated. Understatement is the systematic direction under strong phylogenetic
signal, as with `rcoal` trees. `V-M1-1c.R` (40-tip `rcoal`, explicit `per_column`) gave ratios of 0.614
and 1.280.

Attribution for the exact route: `V-M1-1b.R` replaces the default with the REML `sigma2` in memory. On
25 seeds this moved the exact-route z SD only from 1.23 to 1.21 and the mean diagonal of Sigma from
0.0266 to 0.0272. The `L_var` -> Sigma M-step leak is real but negligible. The exact route's own
undercoverage has a different cause and is not part of this finding.

- Severity: wrong results. `pred$se` and the baseline SE for continuous-family traits on the per-column
  route are miscalibrated. Conformal intervals are not affected.
- Default `impute(traits, tree)` on numeric columns: **yes**, whenever there are two or more joint
  columns and `auto` picks the per-column route.
- Scientific question: no. The package's own reference kernel already defines the estimator (REML), and
  this is a consistency fix.
- Documented or tracked: partly acknowledged in the comment at `R/henderson_s_inv.R:271`. Not pinned by
  any test. Not tracked.
- Test that would fail before a fix and pass after: for a 40-tip tree with one column missing 10 cells,
  `henderson_bm_predict(y, H, cor_scale = TRUE)$se` should equal `bm_impute_col(y, R)$se` at the missing
  cells to within 1e-3 after mean centring (today the ratio is about 0.6-1.4).

## M1-2: `fit_mvn_bm_inhouse()` aligns `R` by name but the Henderson object by position

**Verdict: CONFIRMED, and it reaches further than the reviewer stated.** The reviewer called it latent.
It is reachable through the exported `fit_baseline()`.

Code: `R/joint_mvn_solver.R:640-642` subsets `R[spp, spp]` by row name. `build_henderson_S_inv(tree)`
indexes tips in `tree$tip.label` order (`R/henderson_s_inv.R:35-39,156`). `henderson_bm_predict()` and
`exact_conditional_mvn()` take rows by position. Nothing checks that the two orders match.

`V-M1-2.R` (34-tip `rcoal`, K = 2, 14 missing cells, rows reversed):

```
exact      max|dmu| = 0.134  max|dvar| = 0.2879
per_column max|dmu| = 0.134  max|dvar| = 0.0051
```

Exported-API reach: `V-M1-2.R` and `V-M1-2b.R` preprocess against `tr`, then pass
`tr2 <- read.tree(text = write.tree(rotate(tr, root)))`, which has the same tips and topology but a
different `tip.label` order, to `fit_baseline()`:

```
K=1 exact      max|dmu| = 0.000  max|dse| = 0.000
K=1 per_column max|dmu| = 0.000  max|dse| = 0.000
K=2 exact      max|dmu| = 0.881  max|dse| = 2.107
K=2 per_column max|dmu| = 1.006  max|dse| = 0.738
matched (pd2,tr2) vs (pd,tr), aligned by name: max|dmu| = 0.0000
```

K = 1 uses the dense path, which aligns by name, and is correct. K >= 2 silently returns wrong values on
the latent z scale, with row names that look correct. There is no error and no warning.

- Regime: a direct pipeline call (`fit_baseline()`, and any `fit_pigauto(data, tree)` that refits the
  baseline) whose `tree` holds the same tips in a different order from the tree given to
  `preprocess_traits()`. K >= 2 joint columns. Not affected: `impute()` and `multi_impute_trees()`,
  because both preprocess and fit with the same tree.
- Severity: wrong results, silently, in an edge-case regime.
- Default `impute(traits, tree)`: no.
- Scientific question: no.
- Documented or tracked: `R/joint_mvn_solver.R:553` says row names "must match tip labels" but does not
  require the order. Not tracked.
- Test that would fail before a fix and pass after: `fit_baseline(pd, tr2)$mu` (where `tr2` is `tr` with
  its tip order permuted) should equal `fit_baseline(pd, tr)$mu` for a K = 2 continuous dataset, or the
  call should error.

## M1-3: roxygen says `ridge` defaults to 0.05; the signature says 0.0

**Verdict: CONFIRMED, as a documentation defect only. The behaviour is INTENDED.**

`R/bm_internal.R:288-291` says "Default `0.05` -- gentle". The signature at `R/bm_internal.R:317` is
`ridge = 0.0`. Commit `d0db8111` added the ridge as "(default-off)", so the default of 0 is deliberate
and only the `@noRd` text is stale. The only caller, `R/fit_baseline.R:1114`, uses the default. No
covariate coefficients are shrunk, and that is the intended behaviour. The claim that coefficients "are
not shrunk as documented" is a property of the stale text, not a behavioural bug.

- Regime: the covariate-aware per-column BM path. The text is internal and not rendered.
- Severity: documentation nit.
- Default call: no behavioural effect.
- Scientific question: no.
- Not tracked.
- Test that would fail before a fix and pass after: none is meaningful for an `@noRd` comment; if one is
  wanted, a lint test asserting the roxygen default matches `formals(bm_impute_col_with_cov)$ridge`.

## M2-4: `estep_liability_ordinal()` breaks down in the upper tail

**Verdict: CONFIRMED. It crashes a default `impute()` call.**

Code: `R/liability.R:66-67` computes `Z <- pnorm(b) - pnorm(a)` and floors it at `1e-300`. The thresholds
are on the integer class scale, `seq_len(K-1) - 0.5` (`R/liability.R:34`), while the default prior is
N(0, 1). For classes with a lower threshold above about 8.3, `Z` cancels to 0. Its numerator `dnorm(a)`
is still about 1e-16, so the posterior mean is about 1e283.

`V-M2-4.R` (my own seed; `rtree(38)`; 11 roughly equal ordered classes built from a BM latent, plus one
numeric column; 6 NA in each):

```
K=11 class  8: mean 6.647        var 0.02011
K=11 class  9: mean 7.637        var 0
K=11 class 10: mean 8.165e+283   var 0
K=11 class 11: mean 1.008e+280   var 0
fit_baseline(default args): ERROR: infinite or missing values in 'x'
fit_baseline(splits = NULL): ERROR: infinite or missing values in 'x'
impute(df, tr, epochs = 5): ERROR: infinite or missing values in 'x' (0.3s)
```

`epochs = 5` only shortens the run. The error is raised in the baseline, before any training. Class 9
already returns variance 0, so precision is lost before the overflow.

- Regime: an ordered factor with 10 or more levels in which at least one tip is observed in class 10 or
  above, alongside at least one other joint-eligible column (here one numeric column), on the
  threshold-joint route. Single-obs data, all defaults. I did not check multi-obs.
- Severity: crash.
- Default `impute(traits, tree)` on ordinary ordered factor and numeric columns: **yes**.
- Scientific question: no for the crash, which needs a tail-stable `Z` and moments. Separately, the
  mismatch between integer-scale thresholds and the N(0, 1) prior is a modelling choice for the author,
  and it is why upper classes sit 7 or more SD into the tail.
- Documented or tracked: long-standing since `9350b48d` (2026-04-15). No documented limit on the number
  of ordinal levels. Not tracked (#214 is a different ordinal crash).
- Test that would fail before a fix and pass after:
  `impute(data.frame(o = <ordered, 11 levels>, x = <numeric>), tree)` on a 38-tip tree should complete
  with finite `completed` values, and `estep_liability_ordinal(11, seq_len(10) - 0.5, 0, 1)$mean` should
  be finite and close to 9.6.

## M2-1: the soft multi-obs OVR path loses the proportion flags of other binary columns

**Verdict: CONFIRMED.**

Code: `R/ovr_categorical.R:55-66` aggregates softly and then sets `data_single$multi_obs <- FALSE`. Inside
`build_liability_matrix()`, `aggregate_to_species()` therefore takes the single-obs branch, which
returns `is_proportion_col = FALSE` for every column (`R/joint_threshold_baseline.R:28`). Only the
synthetic column is overlaid, through `proportion_cols` (`R/ovr_categorical.R:217-219`). Every other
binary column falls through to `estep_liability(tm, v)`, where `as.integer(v)` (`R/liability.R:181`)
truncates every proportion below 1 to class 0.

`V-M2-1.R` (32 species x 5 obs, `rcoal`, one binary, a 3-class categorical, one continuous; my own
seed). It replays the exact construction from `fit_ovr_categorical_fits()`:

```
soft agg flags proportion on binary col: TRUE
species with fractional p: 14 of 32
      p   used soft_estep
h7  0.6 -0.798      0.160
h8  0.2 -0.798     -0.479
h19 0.4 -0.798     -0.160
max |used - soft E-step| = 1.277
non-OVR path max |liab - soft E-step| = 0
```

The non-OVR joint path on the same data is correct. Only the K per-class OVR fits see the corrupted
liabilities.

- Regime: repeated observations, the opt-in `multi_obs_aggregation = "soft"`, and a categorical trait
  plus at least one other binary or zi_count trait.
- Severity: wrong results. The covariance between the binary column and the synthetic OVR column is
  biased in every per-class fit.
- Default call: no. The default aggregation is `"hard"`, where values are already 0/1.
- Scientific question: no.
- Not tracked.
- Test that would fail before a fix and pass after: in the soft OVR path, the liability of a non-OVR
  binary column for a species with p = 0.6 should equal `estep_liability_binary_soft(0.6, 0, 1)$mean`
  (0.160), not -0.798.

## M2-2: the phylo-signal diagnostic reads only `latent_cols[1]`

**Verdict: CONFIRMED.**

Code: `R/phylo_signal.R:93` (`lc <- tm$latent_cols[1L]`) is reached for categorical traits through
`.phylo_signal_lambda_discrete()` (`R/phylo_signal.R:146-153`) and for `multi_proportion`
(`R/phylo_signal.R:86`). The file header (`R/phylo_signal.R:11-13`) says discrete traits use an E-step
liability. The function body says it uses the z-scored latent column, and neither mentions using only
the first class.

`V-M2-2.R` (72-tip `rcoal`; "dry" and "wet" split at the root; 14 tips randomly reassigned to "aaa",
which sorts first alphabetically):

```
levels: aaa dry wet  latent cols: 1 2 3
diagnostic lambda for trait: 7.33e-05
  lambda on column habitat=aaa    = 0.000
  lambda on column habitat=dry    = 0.714
  lambda on column habitat=wet    = 0.418
```

With `phylo_signal_gate = TRUE`, this trait falls below the 0.2 threshold (`R/fit_pigauto.R:453-454`)
and is sent to the grand-mean corner.

- Regime: categorical traits with K >= 3, and `multi_proportion` traits, only when
  `phylo_signal_gate = TRUE` (default FALSE). I did not run the multi_proportion case; it follows from
  the same line.
- Severity: wrong results, opt-in.
- Default call: no.
- Scientific question: **yes**. The first-column-only read is clearly wrong, but how to summarise signal
  across K columns (maximum, mean, or a multinomial threshold model) is the author's modelling choice.
- Not tracked (#198 is about phytools availability).
- Test that would fail before a fix and pass after: for the fixture above,
  `compute_phylo_signal_per_trait()` should report a lambda of at least 0.2 for `habitat` (today it is
  7e-5).

## M2-3: `estep_liability_binary()` returns NaN when |alpha| > ~38

**Verdict: PLAUSIBLE.** The function-level behaviour is confirmed, but I could not reach it through the
pipeline. The reviewer's regime is also **narrower** than stated.

`V-M2-3.R`:

```
y=1 mu=-39 sd=1 -> mean NaN var NaN
y=1 mu=-0.02 sd=5e-04 -> mean NaN var NaN
y=0 mu=39 sd=1 -> mean NaN var NaN
y=1 mu=39 sd=1 -> mean 39 var 1
```

NaN appears only when the observation contradicts a prior that is more than about 38 SD away; if the
prior agrees with the observation, the result is fine. The `em_iterations > 0` diagonal EM **cannot**
reach this. It always passes `mu_prior = 0`, with `sd_prior_vec` coming from
`R/joint_threshold_baseline.R:746-748`, so alpha = 0 whatever the variance floor is. Only
`em_offdiag = TRUE` (with `em_iterations >= 2`) passes per-cell `mu_prior` (`R/joint_threshold_baseline.R:729-742`).
Reachability probe: 6 seeds of `em_offdiag = TRUE, em_iterations = 4` on near-duplicate binaries plus a
correlated continuous column. 1474 E-step calls, |mu/sd| up to 56.0, **0 NaN**. In every case the prior
agreed with the observation.

- Regime: `em_offdiag = TRUE` only, which is opt-in.
- Severity: edge case. The cell would be silently dropped as NA.
- Default call: no.
- Scientific question: no.
- Not tracked.
- Test that would fail before a fix and pass after:
  `estep_liability_binary(1L, mu_prior = -40, sd_prior = 1)` should return a finite mean close to
  0.025 and a finite variance.

## M3-1: `calibrate_gates()` drops observed-zero validation rows for zi_count

**Verdict: CONFIRMED.**

Code: `R/fit_helpers.R:271-276`. `truth_ok` requires every latent column to be finite, but the magnitude
column is NA exactly at zeros. The zero branch of the expected-value loss
(`R/fit_helpers.R:173-178`) is therefore unreachable from calibration. The post-refine floor
(`R/fit_pigauto.R:1471`) uses zero-inclusive rows (`lc[1]` only), so the two checks disagree.

`V-M3-1.R` (90-tip `rtree`, 40% zeros, 40 validation rows of which 18 are zero; my own "baseline"
`mu` and "GNN" `delta`):

```
magnitude NA exactly at zeros: TRUE
val rows 40, observed zeros among them 18
calibrate_gates r_cal_gnn: 0.875 0.875
EV loss, all val rows:   BM 1.71  GNN 45.94
EV loss, non-zero only:  BM 3.07  GNN 0.04
```

- Regime: zi_count traits, which need explicit `trait_types`, with `gnn = TRUE`, or with `gnn = FALSE`
  and `safety_floor = TRUE` (where only the mean-corner choice is affected). All gate methods.
- Severity: wrong results within that regime. The post-refine floor can close a harmful blend, but only
  to a corner.
- Default call: no. zi_count is never auto-detected, and with `gnn = FALSE, safety_floor = FALSE` both
  candidates are the same BM blend.
- Scientific question: no. `compute_corner_loss()` already scores zeros, so including them is plainly
  intended.
- Not tracked. No test pins the exclusion.
- Test that would fail before a fix and pass after: with the fixture above, `calibrate_gates()` should
  return `r_cal_gnn = 0` for the zi_count columns, because the stand-in GNN loses on all rows (45.9 vs
  1.7).

## M3-2: `split_val_cal_conf()` halves zi_count's two columns independently

**Verdict: CONFIRMED.**

Code: `R/fit_pigauto.R:1813-1843` draws `sample(idx_j, ...)` separately for each column. `calibrate_gates()`
reads `val_mask_cal[, lc[1]]` (`R/fit_helpers.R:271`), while `compute_conformal_scores()` reads
`val_mask_conf[, lc[2]]` for zi_count (`R/fit_helpers.R:874-875`).

`V-M3-2.R` (220-tip `rcoal`, zi_count, 55 validation rows, identical in both columns):

```
val rows gate col: 55  mag col: 55  same rows: TRUE
calibration rows 28, conformal rows 27, rows in BOTH 15 (expected 0)
of the conformal rows that actually score (non-zero), 11 also chose the gate
```

At 54 or fewer validation rows (below `2 * min_val_cells` = 20, as in my first run with 18 rows), no
split happens. That fallback is documented. The overlap appears only once the split activates.

- Regime: zi_count, the opt-in `conformal_split_val = TRUE`, and at least 20 validation rows.
- Severity: edge case. The conformal score is mildly optimistic.
- Default call: no.
- Scientific question: no.
- Not tracked.
- Test that would fail before a fix and pass after: for a zi_count trait,
  `intersect(which(s$val_mask_cal[, lc[1]]), which(s$val_mask_conf[, lc[2]]))` should be empty when
  `conformal_split_val = TRUE`.

## M3-3: the `model` argument of `fit_baseline()` is ignored

**Verdict: OVERSTATED.** The BM fallback is intended and pinned by a test. The real defects are in the
documentation, the message and input validation.

`V-M3-3.R` (Rphylopars installed; OU-simulated data):

```
message: OU not yet supported by the internal BM baseline; using BM. Install Rphylopars for OU support.
OU identical to BM: TRUE   nonsense identical to BM: TRUE
OU + joint_solver='rphylopars' identical to BM: TRUE
```

Intended part: `tests/testthat/test-coverage-100-prediction.R:538` expects the `"using BM"` message for
`model = "OU"`, so the fallback itself is pinned. Genuine defects:

1. `@param model` (`R/fit_baseline.R:55-56`) advertises "BM (default) or OU" without saying that OU is
   unsupported.
2. The message (`R/fit_baseline.R:1020-1023`) tells users to "Install Rphylopars for OU support". With
   Rphylopars installed, and even with `joint_solver = "rphylopars"`, nothing changes.
3. Any other string is accepted silently, because there is no `match.arg()`.

- Regime: all routes.
- Severity: documentation and validation nit. There are no wrong numbers beyond what the user asked for.
- Default call: no.
- Scientific question: no for the message and validation. Whether to support OU at all is the author's
  call.
- Not tracked (#106 mentions OU only generically).
- Test that would fail before a fix and pass after: `fit_baseline(pd, tree, model = "nonsense")` should
  error.

## M3-4: `fit_baseline(seed =)` does not restore the caller's RNG

**Verdict: CONFIRMED.**

Code: `R/fit_baseline.R:1521` calls `set.seed(seed + 29L + i)` and never restores the stream.
`impute()` (`R/impute.R:492`) and `fit_pigauto()` (`R/fit_pigauto.R:414`) use
`withr::local_preserve_seed()`. The `fit_baseline()` roxygen (`R/fit_baseline.R:226-232`) says the
argument matches "this package's other optional seed arguments". Those arguments preserve the RNG
(`R/impute.R:105`).

`V-M3-4.R` (n = 200 `rcoal`, two continuous traits, 42 and 58 validation cells). n = 200 is needed
because the code path requires at least 38 held-out units.

```
val cells per trait: 42 58
routes: p per_column, q per_column
callers 100 and 200 end with identical .Random.seed: TRUE   next runif equal: TRUE
seed = NULL: identical end state: FALSE
```

- Regime: a direct call to `fit_baseline()` with a non-NULL `seed`, `predict_method = "auto"`, and at
  least one trait with 38 or more held-out units on which the two routes differ.
- Severity: edge case. A caller's downstream random stream is reset, so two different streams collapse
  into one.
- Default `impute()` call: no, because `impute()` scopes the seed.
- Scientific question: no.
- Not tracked. `tests/testthat/test-rng-preservation.R` covers only `impute()`.
- Test that would fail before a fix and pass after: after `set.seed(100); runif(1)`, a call to
  `fit_baseline(pd, tree, splits, seed = 1)` should leave `.Random.seed` identical to its value before
  the call.

---

## Summary table

| ID | Verdict | Regime (short) | Severity | Default `impute()`? | Scientific? |
|---|---|---|---|---|---|
| M1-1 | CONFIRMED | K>=2 joint, continuous columns on the per-column route (incl. chosen by default `auto`) | wrong results (SE) | yes | no |
| M1-2 | CONFIRMED (wider than stated) | `fit_baseline()`/`fit_pigauto()` with a tree whose tip order differs from preprocessing; K>=2 | wrong results, silent | no | no |
| M1-3 | CONFIRMED (doc only; default-off behaviour intended per `d0db8111`) | internal `@noRd` text | doc nit | no | no |
| M2-4 | CONFIRMED | ordered factor with >=10 levels plus one other joint column; all defaults | crash | **yes** | no (crash); threshold scale is the author's call |
| M2-1 | CONFIRMED | multi-obs, `multi_obs_aggregation = "soft"`, categorical plus another binary/zi | wrong results | no | no |
| M2-2 | CONFIRMED | categorical K>=3 / multi_proportion with `phylo_signal_gate = TRUE` | wrong results (opt-in) | no | yes |
| M2-3 | PLAUSIBLE (narrower: `em_offdiag = TRUE` only; diagonal EM has alpha = 0) | `em_offdiag = TRUE`, prior contradicting the observation by >38 SD | edge case | no | no |
| M3-1 | CONFIRMED | zi_count with `gnn = TRUE` or `safety_floor = TRUE` | wrong results | no | no |
| M3-2 | CONFIRMED | zi_count, `conformal_split_val = TRUE`, >=20 val rows | edge case | no | no |
| M3-3 | OVERSTATED (fallback intended, test-pinned) | all routes; doc, message and validation defects | doc/validation nit | no | no |
| M3-4 | CONFIRMED | direct `fit_baseline(seed =)`, `auto`, >=38 held-out units | edge case | no | no |

Highest priority by reach: **M2-4** (a crash in a default `impute()` call on an ordinary ordered factor
with 10 or more levels), then **M1-1** (miscalibrated baseline SE for traits that the default `auto`
route sends to the per-column route).
