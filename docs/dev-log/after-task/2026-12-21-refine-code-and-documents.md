# After-task report: refine the code and documents

21 December 2026 · Claude · branch `claude/refine-integration`

## 1. Goal

Fix every confirmed bug on main and on the Sparse Joint preview that could be
fixed without changing an estimator, a default, the pooling guard or an
exported signature. Give main one version story, 0.12.0.9000. Make every
reader-facing document accurate, accessible and shaped like a tutorial.

## 2. Implemented

- One branch holds main plus drafts #339, #349, #354, #363 and #364, and #358
  rebased with its two false statements corrected. Nothing is merged to main.
- Bug fixes, each with a test: numeric 0/1 columns declared binary, partly
  missing compositions, the caller's random-number state in six seeded paths,
  unseeded repeat draws, zi_count loss and calibration, species order in
  `fit_pigauto()` and the joint baseline, one-vs-rest class handling, the
  ordinal E-step with many levels, empty test splits, uncertainty plots matched
  by species name, GBIF and WorldClim caching, and the centre of diagnostic
  draws for counts and ordinal traits.
- `DESCRIPTION` says 0.12.0.9000. `NEWS.md` has the missing 0.12.0 section and
  a development section with the fixes above.
- The README, the site home page, eight vignettes and two articles were
  rewritten.
- `script/check-doc-calls.R` checks that every pigauto call in the documents
  uses an existing function and argument, and checks figure alt text, heading
  levels and link text.
- Preview fixes are in draft #366, against `codex/sparse-joint-preview`.
- A proposed change to the baseline standard error is in draft #365. It is not
  part of this branch.

## 3a. Decisions and Rejected Alternatives

- The plan had Shinichi merging the drafts midway. He was asleep, so the work
  was stacked on one branch and the merge decision stays with him.
- #346 was left out. It conflicts with main in eight files and its bird
  regression overlaps an example main already has.
- The baseline standard error changes an estimator, so it became a proposal
  (#365) and not a fix.

## 4. Files Touched

`R/` (20 files), their help pages, 14 test files (nine of them new), `README.md`,
`NEWS.md`, `DESCRIPTION`, `.Rbuildignore`, `_pkgdown.yml`, `pkgdown/index.md`,
`pkgdown/clean-internal-pages.R`, all vignettes and articles, two figures,
`script/check-doc-calls.R`, `script/probability-cap/`, and `docs/dev-log/`.
`git diff --stat origin/main...claude/refine-integration` gives the exact list.

## 5. Checks Run

- Linux (Totoro), full test suite at `4312c7b1`: 6,385 passed, 0 failed. Package check at
  `b1608435`: no errors or warnings, 2 notes (incoming feasibility, top-level files). The commits after that
  change documents, one help paragraph and two test lines.
- Mac, `R CMD check --as-cran` at `94e4d29f`: no errors or warnings, 1 note. The full test suite there had
  6,425 passes and 2 failures. Both tests check the choice of device and failed only because the check
  itself forced the CPU. They now ignore that setting, and their file passes both ways.
- Document checks at `4312c7b1`: `check-doc-calls.R` reports no unknown function or argument, no missing alt text and no
  skipped heading; 368 document tests pass; the style check finds nothing.
- Website built from `b1608435`: ten article pages, 86 equations without error, read in a browser at
  desktop and phone width. It was not rebuilt for the later wording changes on this branch. The tutorial
  branch that follows rebuilds it.
- The old checkout still has its 33 uncommitted entries, and issue #321 is open.

## 6. Tests of the Tests

An independent reviewer ran every new or changed test file against main and
against this branch. Each code fix has a test that fails on main and passes
here. One of them, for the zi_count truth in calibration, fails on main only
because main lacks the argument it uses, so its failure does not demonstrate
the bug.

## 7a. Issue Ledger

#321, #318 and #260 stay open. No issue was closed or commented on.

## 8. Consistency Audit

Three fresh reviewers tried to refute the completion claim. One found a real
defect that this work had introduced: a correct graph passed to
`fit_pigauto()` was scrambled when the tree had another tip order. It was
reproduced with a failing test and fixed. A last review covered the commits
made after that, the numbers carried through the rewrite, and the version
table.

That last review approved the code and found one missing entry in the version table and a few numbers that had
lost their qualifiers. These were repaired.

Five more readers then went through every tutorial page. They found places where the tutorials were
kinder to pigauto than our evidence, and these are corrected: the network was worse in all ten settings with
one row per species; the regular package fills 10,000 species in under three minutes for two traits, where the page said it was not
built for that; accuracy by trait type is now on the validation page; and 15 of the 151 October settings had
invalid scores for the final predictions. Those 15 were rerun
(`docs/dev-log/validation-20261018/rescore-20261221/`), and the results wait for Shinichi's review.

## 9. What Did Not Go Smoothly

- The Mac GPU failed intermittently, also in a plain torch loop without
  pigauto. Mac tests of the network therefore ran on the CPU.
- The first repair of the species-order bug was incomplete and the second
  broke another case. Both were found by review and not by the test suite.

## 10. Known Residuals

- Not fixed, because each needs a decision: `phylo_signal_gate = TRUE` with
  categorical traits of three or more classes or with compositions (M2-2); one
  `em_offdiag` edge case (M2-3); donors for `match_observed = "pmm"` (M5-2);
  the longitude summary for ranges that cross 180 degrees (M6-1); and the
  baseline standard error (M1-1, draft #365).
- `plot_missingness()` separates cells by shade only.
- Some numbers were carried over from main and not rerun: the large-tree
  timings, and some simulation and multiple-imputation figures.
- The install text for the development version is true only after the merge.
- Prose naturalness: assessed on 22 December by independent AI reviewers. All 22 documents scored 3 or 4 out
  of 10 and were judged mostly in Shinichi's voice (`docs/dev-log/audit/2026-12-21/voice.md`). He has not read them.

## 11. Team Learning

When a function takes both a tree and an object built from a tree, read the
order from the object and test every pairing of the two.

## 12. Cross-Product Coverage

This work does NOT cover: Windows; GPU training; live GBIF or WorldClim
downloads; the statistical performance of probability recalibration; new
simulations of coverage; `predict()` on new data, which is not
implemented; or a CRAN release.
