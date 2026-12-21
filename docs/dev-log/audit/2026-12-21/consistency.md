# Consistency audit of `origin/main` (df5547a3)

21 December 2026. A read-only scout produced the list; every row marked
RE-CHECKED was re-run by the coordinating session before it was written here.
Rows the scout found consistent are summarised at the end.

## Disagreements

| ID | Where | What it says | What is true | Proof | Class |
|---|---|---|---|---|---|
| V2 | GitHub releases | "Pigauto 0.12.0" is the Latest release | Tag `v0.12.0` = `511f99b3`, which is only on `origin/codex/pigauto-012-rc` and is not an ancestor of main. Five commits on that branch are not on main; main's `DESCRIPTION` and `NEWS.md` say 0.11.2.9000 and have no 0.12.0 heading. | `git merge-base --is-ancestor v0.12.0 origin/main` exits 1; `git branch -r --contains v0.12.0`; `git log v0.12.0 ^origin/main` (RE-CHECKED) | wrong: needs the owner's decision, not fixed here |
| V3 | Tags | Three Sparse Joint preview tags | None is an ancestor of main; the newest carries 0.11.2.9001, ahead of main. Expected for a preview branch. | scout: `git merge-base --is-ancestor` per tag | informational |
| A1 | `AGENTS.md:406` | "558 tests total" | 1,224 `test_that(` calls in 144 files | `grep -rho 'test_that(' tests/testthat \| wc -l` (RE-CHECKED) | wrong |
| A3 | `AGENTS.md:90` | "no user covariates yet" | User covariates are implemented (`n_user_cov`, `cov_encoder`, `obs_refine`), and `AGENTS.md:160` says so itself | `R/model_residual_dae.R:46-200` (RE-CHECKED the AGENTS.md lines) | wrong |
| A4 | `AGENTS.md:162, 200, 234` | "unreleased / v0.8.0-alpha" | These phases shipped long ago; no `v0.8.0` tag exists | `git tag` | stale |
| A5 | `AGENTS.md:270` | "unreleased / v0.9.0-alpha" | Tag `v0.9.0` exists | `git tag` | stale |
| A8 | `AGENTS.md:83` | "look for the v4 calibration block" in `fit_pigauto.R` | No "v4" marker in the file | `grep -n v4 R/fit_pigauto.R` empty (RE-CHECKED) | stale |
| A9 | `AGENTS.md:407` | `BACE/` is kept in-tree with its own `R/`, `tests/`, `DESCRIPTION` | No `BACE/` directory on main; zero tracked files. `.Rbuildignore` still lists `^BACE$`. | `ls -d BACE`; `git ls-files BACE` (RE-CHECKED) | wrong |
| A10 | `AGENTS.md:457` | `NEWS.md` is excluded from the build | `.Rbuildignore` has no `NEWS.md` entry | `grep NEWS .Rbuildignore` empty (RE-CHECKED) | wrong |
| P2 | `_pkgdown.yml` | navbar | `vignettes/articles/simulation-study.Rmd` exists but is not in the navbar or the site index | scout | cosmetic; file is in draft #346, left alone |
| C1 | `cran-comments.md:3` | "changes 0.11.0 to 0.11.1" | Describes the November submission; main is 0.11.2.9000 | scout | stale by design until the next submission |
| VL1 | `VALIDATION_LEDGER.md:20, 25` | "v0.10.0 CRAN gate" | Newest row is 8 November 2026 | scout | stale |

## Found consistent

All 36 `NAMESPACE` exports have man pages and appear in the `_pkgdown.yml`
reference index. All eight top-level vignettes and the large-tree article are
in the navbar. Every function and argument used in `README.md` code exists
with that name. Relative links, figure paths and heading anchors in the
README, NEWS, vignettes and site index resolve. `DESCRIPTION` and `NEWS.md`
agree on 0.11.2.9000.

## Not verified

CRAN's currently published version; whether a GitHub release exists for
`v0.11.1`; the codecov badge target; the `draws_method = "auto"` rule in
`AGENTS.md` against `R/multi_impute.R`.
