# After-task report: audit of main, 21 December 2026

Platform: Claude Code. Lane: `claude/docs-audit-20261221`, cut from
`origin/main` at `df5547a3`. Findings are in `docs/dev-log/audit/2026-12-21/`.

## 1. Goal

Reconcile the 21 December Codex-to-Claude handover, then check that the code,
documents and repository state on main agree with each other, and that the
reader-facing documents are accessible, current and written in Shinichi's
voice. Fix documents on one branch and open one draft pull request; report
code-behaviour findings without changing behaviour.

## 2. Implemented

- Handover reconciled: nothing was owed. #321 is open with no feedback since
  17 December; the pkgdown deployment had passed and was not rerun.
- `AGENTS.md`: eleven stale statements corrected (list in section 4).
- Five audit notes written: `consistency.md`, `docs.md`, `code.md`,
  `verify-code.md`, `lanes.md`.
- No file under `R/`, `tests/`, `man/`, `vignettes/`, `README.md`, `NEWS.md`,
  `_pkgdown.yml` or `.github/` was changed.

## 3a. Decisions and Rejected Alternatives

- **Reader-facing documents were audited but not edited.** Open drafts #346,
  #358 and #354 between them already edit the README, the site index, all ten
  vignettes and `NEWS.md`. Editing the same files here would collide with
  those lanes, and overlap is the owner's call. Rejected: rewriting the pages
  on this branch and leaving the conflict for merge time.
- **The `v0.12.0` question is reported, not resolved.** A version or release
  change needs a scope decision.
- **Code findings are reported, not fixed**, as chosen at plan approval.
- The old checkout on `handover/2026-08-09-cursor` was left untouched.

## 4. Files Touched

- Modified: `AGENTS.md` (test count; user covariates; four "unreleased" phase
  labels; the "v4 calibration block" pointer; `BACE/` is git-ignored, not
  tracked; `NEWS.md` is not in `.Rbuildignore`; the liability module is now
  consumed by `fit_baseline()`; the iterated prior exists as `em_iterations`).
- Created: `docs/dev-log/audit/2026-12-21/{consistency,docs,code,verify-code}.md`
  and this report.

## 5. Checks Run

- `devtools::test()` on main (`df5547a3`), single-threaded BLAS: exit 0, no
  failures, 9 skips (missing BIEN cache; optional packages present; one test
  that needs the installed package), 177 warnings listed.
- `rcmdcheck::rcmdcheck(args = c("--as-cran", "--no-manual"))` on main, macOS:
  0 errors, 0 warnings, 1 note (development version number; the Title field
  is not in title case, "AUTO-encoder" against "AUTO-Encoder"). 24 minutes.
- `devtools::test()` on main on Totoro (Linux, R 4.6.1, one process,
  single-threaded): exit 0, no failures, 21 skips (9 because `rgbif` is not
  installed there, 4 missing BIEN cache, 2 reported as empty tests, the rest
  optional-package guards), 177 warnings listed. A one-file smoke run
  (`docs-phytools-warning`, 35 assertions) passed first.
- `docs/dev-log/audit/2026-12-21/repro/c1b.R` re-run from the repository root
  by the coordinating session: imputed binary cells held 1 and 2.
- `gh issue view 321 --json state`: OPEN.
- Each `AGENTS.md` correction was checked against the tree before the edit
  (commands in `consistency.md`).

## 6. Tests of the Tests

Not applicable to the documentation edit. For the code findings, an
independent reviewer rebuilt each reproduction from scratch with different
seeds and data (`verify-code.md`); all six reproduced, two "introduced by"
attributions were corrected and one finding was narrowed.

## 7a. Issue Ledger

| ID | Finding | Regime | Status |
|---|---|---|---|
| C1 | A numeric 0/1 column declared `trait_types = "binary"` is completed as 1/2 (double) or stops `impute()` (integer); `multi_impute()` is affected too | Opt-in override only; factor and logical columns are correct | CONFIRMED twice; no issue, test or PR covers it; not fixed |
| C2 | A partly missing `multi_proportion` row no longer sums to 1 after completion | `multi_proportion_groups` with partial rows | CONFIRMED; pre-existing since v0.7.0; not fixed |
| C3 | `multi_impute_trees(draws_method = "conformal", seed = )` changes the caller's RNG state | Non-default draw method with a seed | CONFIRMED; part of #316 still open; not fixed |
| C4 | `multi_impute_analysis(seed = )` changes the caller's RNG state | `lm` and `glm` routes run; `lmer` not run | CONFIRMED; part of #316 still open; not fixed |
| C5 | Unseeded `predict(n_imputations > 1)` on a `gnn = FALSE` fit repeats its draws | Only when nothing else uses the RNG between calls | CONFIRMED, narrower than first claimed; not fixed |
| C6 | zi_count magnitude loss scores observed zeros against the baseline value | `gnn = TRUE` with a zi_count override; effect on predictions not measured | Mechanism CONFIRMED; not fixed |
| V2 | The Latest GitHub release `v0.12.0` is not on main; main says 0.11.2.9000 | Repository state | Reported for decision |
| D1 | The test run printed 15 Apple GPU errors ("command buffer exited with error status ... operations ... may not have completed") while tests still passed | This Mac (M1 Ultra), torch on the Apple GPU | Observed, not investigated |

None of C1 to C6 affects a default `impute(traits, tree)` call on ordinary
factor or numeric columns with no override.

## 8. Consistency Audit

After the first nine `AGENTS.md` corrections, a second pass for the same kind
of statement found two more ("nothing consumes this module yet"; "Phase 6 EM
will replace this"). Both were checked against `R/` and corrected. `CLAUDE.md`
on main only imports `AGENTS.md` and carries no separate facts.

## 9. What Did Not Go Smoothly

- Two read-only scouts could not write their findings files; the coordinating
  session saved their reports after re-checking the headline numbers.
- The documents scout stated that no 0.12.0 exists. It does, as a release off
  main. A correction note now opens `docs.md`.
- The lane pre-flight takes more than two minutes with 90 worktrees.

## 10. Known Residuals

- Two tests are skipped on Linux as "empty test"; which two was not followed up.
- The branch and worktree inventory (`lanes.md`) is kept out of this public
  repository because it lists local machine state; it stays in the scratch lane.
- Document findings (84 across 13 documents) are unapplied; see section 3a.
- The code review did not cover `bm_internal.R`, `joint_mvn_solver.R`,
  `ovr_categorical.R`, `liability.R`, the model files, `active_impute.R`,
  `with_imputations.R`, or the evaluate, plot and report code. The gate
  calibration block in `fit_pigauto.R` was skimmed only.
- The pull-request lookup behind `lanes.md` covered #247 to #362 only.
- Prose naturalness: assessed on 22 December by independent AI reviewers. All 22 documents scored 3 or 4 out
  of 10 and were judged mostly in Shinichi's voice (`docs/dev-log/audit/2026-12-21/voice.md`). He has not read them.
- `pkgdown::build_site()` was not run: no page source changed.

## 11. Team Learning

Before planning document edits in this repository, list the files each open
draft touches (`gh pr diff <n> --name-only`). On 21 December every
reader-facing document was already inside a draft.

## 12. Cross-Product Coverage

Not covered: the Sparse Joint preview branch (`codex/sparse-joint-preview`)
was not audited, tested or reviewed; only main was. Rendered site pages were
not re-read in a browser. Linux and Windows were not checked. Repeated
observations, GNN-on fits and multi-tree workflows were reviewed by reading
and small runs only, not by the audit's own new tests.
