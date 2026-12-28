# After-task report: large trees, REML by default, and issue 321

28 December 2026. Pull requests 398, 401, 402, 403, 405 and 406.

## 1. Goal

Let `impute()` and `multi_impute()` work on trees of 100,000 species on one core, with the joint REML model as the default for both, so that the author of issue 321 can run their analysis. Nothing is sent to that author until all code is merged and checked.

## 2. Implemented

| Pull request | Change |
|---|---|
| 398 | Older fixes that were waiting |
| 401 | The neural network can work on top of the joint model |
| 402 | `multi_impute()` draws from the REML fit by default, not from a long Markov chain |
| 403 | The argument `threads` limits the processor cores |
| 405 | Less memory and time: all-pairs tables only where needed, compiled inner loops |
| 406 | Clearer notes and errors, a corrected running time, and a fix for trees reordered by hand |

## 3a. Decisions and Rejected Alternatives

- Yes/no and ordered traits stay outside the default of `multi_impute()`. They need `draws_method = "joint"`. Whether they should join the default is a question for the maintainer.
- Pull request 404 was closed, because 405 contains all of it.
- No Fortran compiler is needed: the compiled code calls R's own matrix routines.
- On a Mac, torch takes a thread number once per session, so pigauto leaves that number alone there.
- Assumption: the running time printed for large trees follows one simulated table of 11 traits. If other tables behave differently, the printed guess can be wrong by more than the factor of two it states.

## 4. Files Touched

`R/`, `src/`, `tests/testthat/`, `man/`, `vignettes/`, `NEWS.md`, `README.md`, `DESCRIPTION`, and the time limits of two workflows (package check 120 minutes, coverage 150 minutes, both approved). `git diff --name-only b6a71752^..main` lists every path.

## 5. Checks Run

- Full tests of the final code on Linux: 238 files, 12,621 passed, 0 failed. Package check: 0 errors, 0 warnings, 0 notes. All pages build.
- GitHub's checks on Linux, macOS and Windows before each merge.
- 100,000 simulated species, one core, final code. One continuous and one true/false trait: `impute()` 93 s and 0.4 GB, `multi_impute()` with 40 data sets 152 s and 0.8 GB. The 95% intervals held 95.0% and 95.1% of the true values.
- 100,000 species and 11 traits: 2.4 hours and 6.9 GB, and 64 minutes and 5.2 GB.
- Compiled code: address and undefined-behaviour sanitizers, valgrind and gctorture without a fault.

## 6. Tests of the Tests

- The test of draws at a seed was tried with the old fault put back: values moved by 1.3 and nine classes changed. Rounding on other machines moves them by 4e-7. The limit is 1e-5.
- The test of the Mac rule for torch has a positive control: without the rule the call is counted.

## 7a. Issue Ledger

- 321: a reply is drafted and waits for the maintainer.
- Found and fixed: a tree reordered by hand could crash R; `zi_count` rounded numbers silently; the printed running time was up to eight times too short.

## 8. Consistency Audit

Independent readers compared 187 small tables between the R and the compiled code, 104 results before and after the clearer notes, and 1,088 likelihood calls before and after the last speed change. Two independent readers checked every sentence of the reply.

## 9. What Did Not Go Smoothly

- Three faults appeared only on GitHub's machines: torch threads on a Mac, a test that assumed torch and the matrix library do not share OpenMP (Windows), and a test limit that held only with one maths library.
- Taking `main` in between two related merges gave the later pull requests two merge bases, and GitHub then showed conflicts.
- The coverage check of 405 ran past its limit of 150 minutes, because new tests were slow in unoptimised code. Seven tests are now left out of the coverage run only.
- Two watchers looked for a process by name and found themselves, so they never ended.

## 10. Known Residuals

- With two very unequal lambdas, intervals of the correlation held 82% with REML and 97.5% with the Markov chain. A wider prior for two traits, in the pull request
  that also adds this report, raised 82% to 92% on the same 480 tables. With five or six traits these intervals held about 90% in a harder test (`dev/reml_profile/prior.md`).
- Regression slopes on a filled true/false predictor are 3 to 18% too small in simulations.
- Compiling needs up to 4.5 GB of memory for one file.
- No run used real data with 100,000 species, and no large run was made on a Mac.
- Installing from GitHub downloads about 188 MB, of which about 10 MB are needed.

## 11. Team Learning

- A test limit for rounding needs the size of the fault it guards against and the size of rounding on other maths libraries.
- Test limits on threads by counting calls, not by reading a number that another library can change.

## 12. Cross-Product Coverage

Covers: numeric, count, proportion, true/false, ordered and unordered traits in `impute()` and in `multi_impute()` (by name until the same pull request, then by default); one row per species; polytomies and branches of length zero.

This work does NOT cover: REML for tables with covariates in `multi_impute()` with traits other than numbers, repeated rows by REML (they use the Markov chain), downstream pooling after `multi_impute_trees()`, saved fits from much older versions, or the network on a graphics card.

## Receipts

Memory receipt: the repository's AGENTS.md (keep the baseline fallback, state the regime of each result), the hub rules on compute limits, merging when green and public replies, and the lesson of 26 December on independent reviewers. All of them shaped the work.

Golden Set: not in scope. No retrieval or memory tool was changed.
