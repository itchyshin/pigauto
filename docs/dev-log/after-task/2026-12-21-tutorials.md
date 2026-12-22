# After-task report: new and split tutorials

21 December 2026 · Claude · branch `claude/refine-docs`, stacked on `claude/refine-integration`

## 1. Goal

Give every reader question a page: what pigauto does and where to start, how to check predictions, what to
do with covariates and repeated rows, how to go from a table with gaps to a Methods section, what to measure
next, and what works or is still open. Shorten the pages that had grown too long. Keep every page accurate,
runnable and accessible. The plan is `docs/dev-log/2026-12-21-tutorial-plan.md`.

## 2. Implemented

- Ten new pages: Overview, Roadmap, Check your own predictions, Covariates, Repeated measurements, From a
  table with gaps to your Methods, More models for completed tables, What to measure next, How it works, and
  Large trees: how well Sparse Joint did.
- Six older pages lost the sections that moved. Their old anchors still work.
- The menu and the article index group the pages by task.
- `script/tutorials_20261221/` holds the code behind numbers that no other file explains.
- On the website, tables of more than two columns and long equations scroll in their own box on a phone,
  with a cue and keyboard access.

## 3a. Decisions and Rejected Alternatives

- Overview is a package vignette. The other new pages are website articles, so the package stays small.
- The roadmap gives no dates and promises no feature.
- The comparison with other packages lists features only. We have no fair accuracy comparison.
- The rescored October results are mentioned and not shown. Shinichi asked to see them first.

## 4. Files Touched

`vignettes/`, `vignettes/articles/`, `_pkgdown.yml`, `pkgdown/`, `README.md`, `NEWS.md`,
`script/tutorials_20261221/`, `AGENTS.md`, `VALIDATION_LEDGER.md` and `docs/dev-log/`. One line in `tests/testthat/test-community-surface.R`. No file in `R/`.

## 5. Checks Run

On the Mac, first at `1eda4364` and again after the last repairs:

- The full test suite passed with no failure. `R CMD check --as-cran` (without the PDF manual) had no error or
  warning, and 1 note.
- `check-doc-calls.R`: 210 pigauto calls in 22 files use existing functions and arguments. 18 figure chunks
  have alt text, headings do not skip a level, and link texts make sense alone. The style check finds nothing.
- The website built. 4,318 links on 102 pages were checked, and none is broken. Old anchors on the eight
  older pages work.
- 21 pages were rendered at 1,280 and 390 pixels. No image is broken, and no page is wider than the screen.
  Screenshots of most new pages were also read by eye.

## 6. Tests of the Tests

The width check failed on How it works before the equation boxes were added, and passes after. The link check
found one real broken anchor, which was repaired.

## 7a. Issue Ledger

The roadmap links eight open issues. None was closed or commented on. #321, #318 and #260 stay open.

## 8. Consistency Audit

Each group of pages had one writer and then a fresh reader, who ran the code and repaired what failed. The code
was run for all pages, except one line that takes about three hours. Network output is saved from separate
runs. Five readers ended with "ready". The sixth, for the overview and roadmap, was waiting only for a page
that did not exist yet, and it now exists.

After that, four fresh reviewers read all documents as one set: two against the code, one against the evidence
and across pages, and one as a new reader. A second reviewer tried to refute each of their 29 findings, and 27
held. They included real errors: the text said that a composition stops all sharing among traits, that intervals
with the network on were never tested, and that suggestions cover only species in the table. `AGENTS.md` and
`VALIDATION_LEDGER.md` had stale facts too. A last reviewer checked the repairs and found five that were imprecise.
All are fixed.

The readers corrected claims as well as code. Examples: brms diagnostics quoted to more digits than
they are stable to, an accuracy table that did not say it covers Brownian motion traits only, and two counts of
estimated bird masses (804 and 805; 805 is right).

## 9. What Did Not Go Smoothly

- Three pages are still longer than the target of 2,000 words: Regression with filled traits (about
  3,200), Large trees (2,800), and What we tested (3,500).
- The first run of the acceptance checks started in the wrong folder and was restarted.

## 10. Known Residuals

- The run-time table for the regular package (10,000 species in 170 s, 11.2 GB) has no stored log.
- The Sparse Joint simulation results have no raw scores or scripts in the repository. The page says so.
- `figures/sparse-joint-holdout-results.png` is no longer used by any page. It was left in place.
- The pages ask for version 0.12.0.9000, so they must not go live before the merge.
- No reader outside this work has tried the pages.
- Prose naturalness: assessed on 22 December by independent AI reviewers. All 22 documents scored 2 to 4 out
  of 10 and were judged mostly in Shinichi's voice (`docs/dev-log/audit/2026-12-21/voice.md`). He has not read them.

## 11. Team Learning

A second reader who runs the code finds different faults from one who reads the text. Give each page both.

## 12. Cross-Product Coverage

This work does NOT cover: Windows; screen-reader tests with real users; live GBIF or WorldClim downloads; new
simulations; or an accuracy comparison with other packages.

## Addendum, 22 December: last read of the final text

Four independent readers read the twice-revised documents (changes, code, agreement between pages,
a new reader), and a fifth tried to refute what they found. Of 19 findings, 17 held and are fixed.
The same search over all documents found one more case of the first fault.

- Three tables looked predictions up by row number. Predictions are in the order of the tree, so with a table in
  another order the values went to the wrong species, without a warning. In a shuffled copy
  of the example, 0 of 8 filled masses were right by row number and 8 of 8 by name. The pages now use names.
- With covariates, a tree with more species than the table stops the fit. Four places now say so
  and cut the tree first. Both cases were run before and after.
- The `pigauto.device` option needs version 0.12.0, and three pages now say so.
- The rest are corrected wording and two rounded or misplaced numbers in the simulation study and NEWS.

No R code changed. Eleven style records were renewed by an assessor who did not write the changes. It
read the changed passages, not the whole pages. The author has still not judged the voice.

## Addendum, 22 December: the parts nobody had run

Four agents then ran what earlier rounds had listed as not checked: the own-data blocks with awkward
inputs, the neural-network examples, the large-tree pages and the help pages. A fifth tried to refute
their findings. Of 24, 23 held.

- A blank cell in a text column of a CSV is read as a class of its own, so those gaps were counted as measured
  and never filled. The pages now say how to read such a file.
- "The network made predictions worse with one row per species" was too general. It holds without covariates. In
  the October campaign, with covariates that mattered, the network had the lower error in 17 of 18
  comparisons, because the default leaves covariates out when it fills several numeric traits together. The figures were recomputed
  three times from the stored summary. The advice is still to try one trait at a time first.
- A covariate table without row names is matched by position, without a warning. The page now says so.
- Tables read with readr or readxl lose their row names, and species missing from the tree make the
  pooled tree regression fail. Both now have a line of code.

The matching code and help-page changes are on the user-surface branch. An independent review of that code found
seven problems, one of which would have stopped `impute()` on accented text, and all were fixed
before the push. Twelve style records were renewed from the changed passages, not whole pages.

## Addendum, 22 December: a second pass on the voice

Four readers compared all 22 documents with the author's 2018 tutorial and proposed 55 rewrites of the passages
that sounded least like it. Four others tried to reject them. They accepted 11, amended 36 and
rejected 8, and the 47 changed 17 documents. Three new readers then read those 17 from start to finish and
reported 22 problems (one lost phrase that a package test looks for, one false hint about when chains are
extended, and some question openings used too often). All 22 are repaired.

**The scores did not move.** Every one of the 17 kept its score (2 to 4 of 10, where 1 is natural). The passages are clearer,
but by this measure the documents are not closer to the author's voice. Only the author can say whether they sound right.
