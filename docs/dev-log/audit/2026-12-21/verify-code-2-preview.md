# Independent verification of code-2 preview findings (2026-12-21)

Checkout: Sparse Joint preview branch at c61940ac (merge of #360). Read-only review: no file
under R/, tests/, man/, vignettes/ or DESCRIPTION was changed. Every run was single-threaded
(`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`), used 32-36 tip trees and finished in under 90 s.
The scripts live in the session scratchpad (`wf/verify-preview/`). They use different seeds,
tree generators and data-generating processes from the reviewer's `P1-001.R`.

## P1-001: a failed inward restart aborts a converged first fit

**Verdict: CONFIRMED.** The finding is true but narrower than the reviewer's wording. It
happens only with nearly redundant traits.

### Code read

- `R/tree_reml.R:36-60` (`solve_joint`) calls `stop("Sparse Joint REML did not converge ...")`
  for any non-converged fit, including a `refine = TRUE` restart.
- `R/tree_reml.R:62-74`: when the first fit ends at a lambda limit, two inward restarts run
  (start distance 0.01 and 0.1). The comment says their purpose is to look for a better
  interior mode and to "retain a genuine boundary solution on a numerical tie". If a restart
  fails, it does not lose a tie. It raises an error, and the converged first fit is thrown away.
- Commit history: badaa68b and 7333d9c5 (2026-12-17) added the restarts. 36b85568
  (2026-12-19) added the code-52 projected-score rescue (`R/tree_reml.R:44-53`). That rescue
  shows the author meant a failed restart to stop being a "candidate", not to abort the fit.
  It covers only code 52 at a lambda limit with a projected score of at most 1e-7, so other
  restart failures still reach `stop()`.

### Reproduction 1: the shipped path, with every optim call logged (`P1-001-sweep2.R`)

DGP: `ape::rtree(34)`, `p ~ Exp(1)` iid, `q = 0.5 p + 3 + N(0, 0.0005^2)`, 4 cells of `q`
missing, seeds 7701-7760:

```
ERROR: Sparse Joint REML did not converge ...   17
ok                                              43
seed 7701
     start_lambda end_lambda conv     value
[1,]         0.50     0.9999    0 -1.354195
[2,]         0.99     0.9999   52 -1.354195
seed 7714
[1,]         0.50      1e-04    0 -1.072807
[2,]         0.01      1e-04    0 -1.072807
[3,]         0.10      1e-04   52 -1.072807
```

With a BM trait (`ape::rTraitCont`) in place of the iid one, 2 of 60 draws failed (seeds 7712
and 7727). In every failure, the first fit converged (`conv 0`). The failing restart ended at the
same lambda limit with the same objective value, so no better interior mode was found.

### Reproduction 2: the first fit was usable (`P1-001-single.R`, seed 7701)

A scratch copy of `.tree_reml` that keeps `fit` when a restart errors gives:

```
1) shipped .sparse_joint_fit():
[1] "Sparse Joint REML did not converge. Inspect trait variation and overlap."
2) tolerant scratch copy: lambda = 0.9999  nll = -86.66847  boundary = TRUE
         pred approx_truth          var
[1,] 3.539262     3.539890 5.782051e-06
[2,] 3.646676     3.646191 7.638389e-06
[3,] 3.074541     3.074220 1.542748e-05
[4,] 3.381072     3.380759 1.863272e-05
```

The predictions miss the noise-free truth by about 5e-4, which matches the noise SD. Here
`boundary = TRUE`, so `R/sparse_joint.R:110` would have issued its "Check redundant traits"
warning and returned the fit.

### Reproduction 3: a non-boundary fit aborted through the public API (`P1-001-nonboundary.R`)

DGP: `ape::rtree(32)`, `a ~ N(0,1)`, `b = 0.8 a + N(0, 0.02^2)`, 5 cells of `b` missing, seed 9138:

```
seed 9138 : tolerant first fit lambda = 1e-04  boundary = FALSE  nll = -10.69537
shipped .sparse_joint_fit(): [1] "ERROR: Sparse Joint REML did not converge. ..."
shipped impute(engine = 'sparse_joint'): [1] "ERROR: Sparse Joint REML did not converge. ..."
```

In this case the caller would not even have warned: the covariance is interior, lambda sits at
its lower limit, and `tests/testthat/test-sparse-lambda.R:30-46` pins such a limit fit as a valid
result.

### Regime sweep (`P1-001-boundaryflag.R`, 32 tips, 40 seeds per cell)

| b = 0.8 a + noise SD | restart failures (k = 2 / k = 3) | of those, boundary = FALSE |
|---|---|---|
| 0.001 | 10 / 4 (first 50 seeds) | 0 / 0 |
| 0.02 | 1 / 1 | 1 / 1 |
| 0.2 | 0 / 0 | - |
| 1 | 0 / 0 | - |

The noise-0.001 row also had 1 and 2 first-fit errors. Those are a separate, legitimate error
and are not part of this finding.

- **Exact regime:** Sparse Joint engine (`.tree_reml`, called from `.sparse_joint_fit`), at
  least two continuous traits, one pair correlated above about 0.999, the first REML fit ending
  at lambda 1e-4 or 0.9999, single observation per tip, n about 30. No failures occurred at
  correlation 0.97 or below. The rate in the near-redundant cells was 2-28%.
- **Documented or tracked:** not documented as intended. No roxygen, test or NEWS entry pins
  the behaviour, and NEWS.md is absent from this checkout. Not tracked: the gh issue searches
  for "Sparse Joint REML did not converge", "tree_reml restart" and "lambda limit restart" turn
  up only #321, which is unrelated. None of the draft PRs #358, #354, #349, #346 or #339 touches
  `R/tree_reml.R` or `R/sparse_joint.R`.
- **Severity:** moderate. An opt-in engine gives an error where a valid fit exists. In the
  boundary sub-case the bootstrap draw path (`R/sparse_bootstrap.R:36,50`) would stop anyway,
  with a different message, so the extra loss there is limited to analytic `fit_once`
  prediction.
- **Affects a default `impute(traits, tree)` call:** no. The default is `engine = "classic"`
  (`R/impute.R:553`). `engine = "auto"` selects Sparse Joint only for 1,000-10,000 tips
  (`R/impute_auto.R:8`), outside the small-n regime tested here. Whether the bug appears at
  that scale was NOT CHECKED.
- **Scientific question:** no. When a restart fails, keeping the converged first fit is a
  coding fix. It does not change the estimator.
- **Unit test that would fail before and pass after a fix:** with seed 9138, a 32-tip
  `ape::rtree`, `b = 0.8 a + N(0, 0.02^2)` and 5 missing cells of `b`,
  `pigauto:::.sparse_joint_fit()` should return a fit with lambda 1e-4 and the first-fit NLL
  (-10.695), not raise "did not converge".

## Summary

| ID | Verdict | Regime | Severity | Default impute()? | Scientific question? |
|---|---|---|---|---|---|
| P1-001 | CONFIRMED (narrower than stated) | Sparse Joint, near-redundant continuous traits (r > ~0.999), first fit at a lambda limit, n ~ 30 | moderate: error where a valid fit exists | no | no |
