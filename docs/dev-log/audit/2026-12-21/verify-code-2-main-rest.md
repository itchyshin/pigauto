# Independent verification of code findings M4-1, M5-1 to M5-3, M6-1 to M6-4 (main)

Date: 2026-12-21. Checkout: lane HEAD `1961487b`. `R/` and `tests/` are
identical to `df5547a3` (`git diff --stat df5547a3 HEAD -- R tests` is empty).
Method: for each finding I read the cited code, wrote a new reproduction with
different data and seeds (scratch scripts `V-<id>.R` in the workflow
scratchpad folder `verify-main-rest/`, run with `pkgload::load_all(".")`,
single-threaded, each under 10 s), and checked roxygen, `NEWS.md`, the tests,
GitHub issues and draft PRs #358, #354, #349, #346 and #339.

Draft PR check: #349 touches `R/gbif_centroids.R` (it only normalises
occurrence-page columns) and `R/worldclim_covariates.R` (download URL only);
#354 touches `R/multi_impute.R` and `R/predict_pigauto.R` (probability
recalibration hunks, not the count/ordinal draw centre or PMM); #339 touches
`R/mi_posterior.R` (`.mip_autocov` integer overflow only). No draft PR fixes
any finding below.

---

## M4-1 — `make_missing_splits()` returns `test_idx = NA` when the holdout count is 0

**Verdict: CONFIRMED** (narrower than stated for the `trait_map` path).

Code: `R/mask_missing.R:145` and `R/mask_missing.R:201` use
`miss[(n_val + 1L):length(miss)]`; with `length(miss) == 0` this is
`miss[c(1, 0)]`, which is `NA`.

Own reproduction (`V-M4-1.R`): 3 x 2 matrix with 4 observed cells,
`missing_frac = 0.1`, `seed = 42`; and an 8-tip tree with 3 observed values
through `preprocess_traits()`.

```
plain path:            val_idx int(0)  test_idx int NA   mask all TRUE
plain path n_miss=1:   val_idx int(0)  test_idx int 1    (control, correct)
trait_map path:        val_idx int(0)  test_idx int(0)  val_idx_trait int(0)  test_idx_trait int NA
length(test_idx) plain = 1  trait_map = 0
X[test_idx] <- NA changes X?  FALSE
```

Regime: the latent `test_idx` is `NA` only when `make_missing_splits()` is
called without `trait_map` (exported use). With `trait_map` (every internal
caller, including `impute()`, `evaluate()` and `simulate_benchmark()`), the
`NA` reaches `expand_trait_idx_to_latent()` but comes out as `integer(0)`, so
`test_idx` is correct; only `test_idx_trait` is `NA`, and nothing in `R/`
reads `test_idx_trait`. Trigger: `floor(missing_frac * n_observed) == 0`
(fewer than 4 observed units at the default 0.25).

Documented/tracked: roxygen (`R/mask_missing.R:79-82`) promises integer
vectors of indices; no test covers an empty holdout; no issue found
(searches "make_missing_splits empty", "test_idx NA").

Severity: low (edge case, silent). Default `impute()` call: not affected.
Scientific question: no.

Test that would fail now and pass after a fix:
`make_missing_splits(matrix(c(1, 2, 3, NA), 2), seed = 1)$test_idx` is
`integer(0)`, and `test_idx_trait` is `integer(0)` on the `trait_map` path.

## M5-1 — `posterior_control$seed` resets the caller's RNG stream

**Verdict: CONFIRMED.**

Code: `R/mi_posterior.R:1024` calls `set.seed(ctl$seed)` and
`R/mi_posterior.R:631` calls `set.seed(seed)` per chain;
`R/multi_impute.R:605` calls `withr::local_preserve_seed()` only when the
top-level `seed` is non-NULL. Continuation (`R/mi_posterior.R:644`) also
assigns `.Random.seed` globally.

Own reproduction (`V-M5-1.R`): 32-tip coalescent tree, two continuous traits,
3 missing, 2 chains, `posterior_control$seed = 2025`, caller seeds 808, 1, 2.

```
A: control seed only   expected 0.90984 0.193541  got 0.043007 0.483216  identical: FALSE
B: different caller seeds -> same next draw? TRUE 0.043007 0.043007
C: top-level seed      identical to expected: TRUE
```

Regime: `draws_method = "posterior"` (also reached through `"auto"`), with
`posterior_control$seed` set and top-level `seed = NULL`. With the top-level
`seed` the caller stream is preserved (line C).

Documented/tracked: this is a gap left by the fix for issue #316 ("impute(seed
= ) overwrites the caller's global RNG state"; fix merged in #317, which added
`local_preserve_seed()` to `multi_impute()` only for the top-level `seed`).
The roxygen for `posterior_control$seed` (`R/multi_impute.R:223`) does not say
the global stream is changed. No test covers this case.

Severity: low (reproducibility hygiene; can couple downstream simulations).
Default `impute()` call: not affected. Scientific question: no.

Test: `set.seed(1); multi_impute(..., draws_method = "posterior",
posterior_control = list(seed = 7L)); runif(1)` equals
`set.seed(1); runif(1)`.

## M5-2 — PMM matches donors on observed values, not on predictions

**Verdict: CONFIRMED** (behaviour differs from the roxygen description; the
correct remedy is a modelling choice).

Code: `R/pmm.R:49-64` measures `abs(obs_pred - pred_i)` where `obs_pred` is
the decoded prediction at observed cells; `predict.pigauto_fit()` passes
observed cells through, so `obs_pred == obs_truth`.

Own reproduction (`V-M5-2.R`): 36-tip tree, Poisson count trait with
phylogenetic signal plus a correlated continuous trait, 4 missing counts,
`gnn = FALSE`, `missing_frac = 0`, `pmm_K = 1`.

```
max |prediction - observed| at observed cells: 0
point prediction at missing: 3 1 6 8
PMM (K=1) at missing      : 3 1 6 7
nearest observed VALUE    : 3 1 6 7
PMM == snap-to-nearest-observed-value: TRUE
```

Regime: opt-in `predict(match_observed = "pmm")` on log-transformed
continuous, count, proportion and zi_count traits; one row per species;
`gnn = FALSE` tested. Range safety still holds.

Documented/tracked: the roxygen (`R/predict_pigauto.R:118-125`) says PMM
"finds the `pmm_K` observed cells whose own predictions are closest to the
missing cell's prediction". The unit test in `tests/testthat/test-pmm.R:31`
uses distinct predictions and truths, so it does not exercise the
pass-through. The roxygen also states that PMM is unsupported for inference
(`R/predict_pigauto.R:136-137`). No issue found ("pmm donor").

Severity: low (opt-in, labelled niche). Default `impute()` call: not
affected. Scientific question: yes. Under a BM conditional-MVN baseline, the
in-sample prediction of an observed cell is the observed value. Proper
predictive mean matching therefore needs a choice, such as leave-one-out or
held-out predictions for donors, or the code and roxygen need to describe
nearest-observed-value matching.

Test: for a fit with `match_observed = "pmm"`, the donor distances passed to
`pmm_impute_one_trait()` differ from the observed values at observed cells
(or the roxygen states nearest-observed-value matching and a test pins it).

## M5-3 — Count and ordinal conformal draws centred on the rounded decode

**Verdict: CONFIRMED** (the ordinal branch is also confirmed).

Code: `R/multi_impute.R:945-948` (count) uses
`z_mu <- (log1p(imp[[nm]][rows]) - mean) / sd` with `imp` the rounded integer
decode; `R/multi_impute.R:951-953` (ordinal) uses the integer class. The
`zi_count` branch (`R/multi_impute.R:978`) correctly uses
`pred$imputed_latent`. Conformal scores are computed on the latent scale
(`R/fit_helpers.R:764`), around the unrounded prediction.

Own reproduction (`V-M5-3.R`): a synthetic `pred` passed directly to
`.sample_conformal_draw()`. There are two count cells with latent predictions
implying counts 0.55 and 1.45; both decode to 1. Latent SD is 0.3 and there
are 4000 draws.

```
decoded point estimates: 1 1 3
P(draw == 0) per cell, rounded-centre (current): 0.162 0.159 0
P(draw == 0) per cell if centred on latent     : 0.456 0.051 0.001
P(draw == 0) per cell under current centre log1p(1): 0.169 0.169 0.001
mean draw per cell: 1.097 1.099 3.2
ordinal P(level a) current: 0.11 0.108  latent-centred: 0.401 0.012
```

Cells with different latent predictions but the same rounded value receive
identical draw distributions.

Regime: opt-in `draws_method = "conformal"` (diagnostic, not poolable), count
and ordinal traits, all data sizes. The same helper serves
`multi_impute_trees(draws_method = "conformal")`.

Documented/tracked: the roxygen (`R/multi_impute.R:376-383`) defines the draw
as `N(\hat z_ij, (q_ij/1.96)^2)` on the latent column, so the code departs
from its own documentation. A test fixture pins the decoded centre implicitly:
`tests/testthat/test-mi-fallback-scale.R:16-27` builds a `pred` without
`imputed_latent` and expects `log1p(9)` as the centre. A fix must update that
fixture. No issue found.

Severity: medium (wrong draw distribution) on a diagnostic route. Default
`impute()` call: not affected. Scientific question: no; the documented
formula already fixes the answer.

Test: with two count cells whose `imputed_latent` imply 0.55 and 1.45,
the share of zero draws differs between cells and matches
`pnorm(log(1.5), z, s)` within Monte Carlo error.

## M6-1 — GBIF centroid longitude uses a plain median

**Verdict: OVERSTATED.** The defect is real but narrower than "any species
with records straddling +/-180".

Code: `R/gbif_centroids.R:60-61` uses `stats::median(decimalLongitude)`.

Own reproduction (`V-M6-1.R`): Aleutian-like clusters at 52 N, plus 5000
random clusters centred on 180 degrees (n from 2 to 40, SD 1.5 degrees).

```
balanced even split  centroid_lon = -0.15
unbalanced (4W/2E)   centroid_lon = -177.15
odd n (2E/1W)        centroid_lon = 179.2
fraction of straddling clusters with centroid >10 deg from all records: 0.1074
all such failures are even-n balanced splits: TRUE
```

Regime: the catastrophic case (a centroid near 0 degrees, about 180 degrees
from every record) occurs only when the number of kept records is even and
exactly half lie on each side of the antimeridian. Then the two middle order
statistics straddle +/-180 and are averaged. In other straddling cases the
median is a record, or the mean of two records on one side. It stays inside
the cluster but is pulled toward the cluster's edge (-177.15 rather than about
-179.8 above). This is the default path of `pull_gbif_centroids()`.

Documented/tracked: the roxygen says "take the median latitude and longitude"
(`R/gbif_centroids.R:221-222`) and does not mention
wrap-around. PR #349 does not change the aggregation. No issue found
("antimeridian", "gbif centroid longitude").

Severity: low (rare species set, but silent and cached). Default `impute()`
call: not affected (opt-in data helper). Scientific question: no for the bug;
choosing the circular summary is a minor method choice.

Test: `.gbif_centroid_one()` on records at longitudes
`c(178.5, 179.5, -179.5, -178.5)` returns a longitude within 2 degrees of
+/-180.

## M6-2 — WorldClim extract cache stores an all-NA result when the GBIF cache is absent

**Verdict: OVERSTATED.** Negative caching is intended for the `no_gbif_points`
case and general extract persistence is documented. The undocumented residue
is the `no_gbif_cache` case.

Code: `R/worldclim_covariates.R:146-153` writes `reason = "no_gbif_cache"`
when the GBIF file is missing; `R/worldclim_covariates.R:156-165` writes
`reason = "no_gbif_points"`; `R/worldclim_covariates.R:131-138` returns any
cached extract first.

Own reproduction (`V-M6-2.R`, with a tiny synthetic 19-layer `terra` raster):

```
call 1 (no GBIF cache): n_extracted = 0  reason cached = no_gbif_cache
call 2 (GBIF cache now valid, refresh=FALSE): n_extracted = 0  all NA: TRUE
call 3 (refresh_cache=TRUE): n_extracted = 4  bio1 median = 1
```

Regime: `pull_worldclim_per_species()` with `refresh_cache = FALSE`, after an
earlier call with a wrong `gbif_cache_dir` or before `pull_gbif_centroids()`
had run.

Documented/tracked: `tests/testthat/test-gbif-key-preservation.R:33` pins
writing `reason = "no_gbif_points"` to the extract cache. The roxygen
(`R/worldclim_covariates.R:217-232`) says extracts are cached by species and an
existing extract "remains cached until `refresh_cache = TRUE` is used here".
The example uses `refresh_cache = TRUE`. Neither says that a missing GBIF
input, which may be a user path error rather than a data result, is cached
as a permanent negative. Related issue #123 (closed) covered centroid-only
fallback, not this. PR #349 does not change it.

Severity: low. Default `impute()` call: not affected. Scientific question: no
(cache design).

Test: after `.wc_extract_one()` runs with a non-existent GBIF directory, a
later call with a valid GBIF cache and `refresh_cache = FALSE` returns
`n_extracted > 0`. Alternatively, the `no_gbif_cache` result is not written.

## M6-3 — `plot_uncertainty()` overlays `truth` by position

**Verdict: CONFIRMED.** It is more consequential than the reviewer's toy
example, because `impute()` returns rows in tree-tip order.

Code: `R/plot_pigauto.R:172-177` uses `truth[[trait_name]]` and
`truth_j[idx]` with no row-name matching.

Own reproduction (`V-M6-3.R`): 30-tip tree, one continuous trait, input
data.frame in alphabetical order, 4 missing. The call is
`plot_uncertainty(res, truth = <full truth data.frame>, "body")`.

```
prediction row order equals input order: FALSE
overlay truth == truth of the plotted species: FALSE
cor(pred, overlaid truth) = -0.189   cor(pred, correctly aligned truth) = 0.998
```

Regime: any `truth` data.frame or matrix with row names whose row order
differs from `pred$imputed`. That includes the natural workflow of passing
the user's input-ordered data with an `impute()` result whose rows follow
tree-tip order. Affected types are continuous, count, ordinal and proportion,
at any tree size.

Documented/tracked: the roxygen (`R/plot_pigauto.R:65-66`) says only "matrix
or data.frame of true values (same scale ...)" and is silent on order.
`tests/testthat/test-coverage-100-presentation.R:255-265` pins positional
overlay for an unnamed matrix, which a name-matching fix can keep as the
fallback. `plot.pigauto_pred()` aligns by species via
`.pigauto_align_observed()` (`R/plot.R:375`). No issue found.

Severity: medium for a plotting helper (a near-perfect fit is drawn as
uncorrelated); it does not change any imputed value. Default `impute()`
call: not affected; a default `impute()` result passed to this plot is.
Scientific question: no.

Test: `plot_uncertainty(pred, truth = truth[c("c", "b", "a"), , drop = FALSE],
"mass")$layers[[3]]$data$truth` equals the truth in the plotted species order.

## M6-4 — Higher-rank GBIF backbone matches are accepted as species keys

**Verdict: CONFIRMED** (live backbone lookup plus a mocked code path; the
genus-wide occurrence download itself was not run).

Code: `R/gbif_centroids.R:113-122` calls `rgbif::name_backbone(name = sp)` and
guards only on `is.null(bbone$usageKey)`. `matchType` is written to the cache
(`R/gbif_centroids.R:176`) but never checked.

Own reproduction (`V-M6-4.R`, rgbif 3.8.5). One live public backbone query
used a fictitious name. The occurrence fetch was mocked to show which key
pigauto uses:

```
  usageKey  matchType  rank scientificName canonicalName   genus
1  2877951 HIGHERRANK GENUS     Quercus L.       Quercus Quercus
usageKey is NULL (pigauto's only guard)? FALSE
taxonKey used for occurrence fetch: 2877951
                                species centroid_lat centroid_lon n_occurrences
Quercus fictitiaxyz Quercus fictitiaxyz           40           10             3
```

No warning is raised; the species receives a centroid from genus-level
records.

Regime: `pull_gbif_centroids()` for any name with no species-level backbone
match, such as a typo, an unrecognised synonym or an undescribed taxon. This
is the default path of the helper.

Documented/tracked: the roxygen says the taxon is resolved via `name_backbone`
and that an `NA` centroid "can mean pigauto could not match the species
name" (`R/gbif_centroids.R:237-238`). This implies unmatched names give `NA`, not a genus centroid. The
tests mock only `EXACT` and `NONE` (`tests/testthat/test-gbif-centroids.R:375`).
No issue found ("name_backbone"). PR #349 does not change it.

Severity: medium for this helper (silent, cached, wrong covariate). Default
`impute()` call: not affected. Scientific question: no for `HIGHERRANK`.
Whether to accept `FUZZY` matches is a minor policy choice.

Test: with `name_backbone` mocked to return
`list(usageKey = 1L, matchType = "HIGHERRANK", rank = "GENUS")`,
`pull_gbif_centroids()` returns an `NA` centroid with `n_occurrences = 0`
and does not call `.gbif_fetch_page()`.

---

## Summary

| ID | Verdict | Regime (short) | Severity | Default `impute()`? | Scientific? | Tracked |
|----|---------|----------------|----------|---------------------|-------------|---------|
| M4-1 | CONFIRMED | `make_missing_splits()` without `trait_map`, holdout count 0; `trait_map` path gives correct `test_idx`, `NA` only in `test_idx_trait` | low | no | no | no |
| M5-1 | CONFIRMED | posterior route, `posterior_control$seed` set, top-level `seed = NULL` | low | no | no | gap left by #316/#317 |
| M5-2 | CONFIRMED | opt-in `match_observed = "pmm"`; observed cells pass through so donors match on observed values | low | no | yes | no |
| M5-3 | CONFIRMED | opt-in conformal draws; count and ordinal centred on rounded decode | medium (diagnostic route) | no | no | no; fixture in `test-mi-fallback-scale.R` pins old centre |
| M6-1 | OVERSTATED | catastrophic only for even n with an exactly balanced antimeridian split; otherwise edge-biased | low | no | no | no |
| M6-2 | OVERSTATED | only the `no_gbif_cache` negative is undocumented; `no_gbif_points` caching is pinned by a test | low | no | no | related #123 (closed) |
| M6-3 | CONFIRMED | any row-named `truth` in a different order, including input-ordered data with an `impute()` result | medium (plot only) | no | no | no |
| M6-4 | CONFIRMED | names without a species-level backbone match (`HIGHERRANK`) | medium (helper) | no | no | no |
