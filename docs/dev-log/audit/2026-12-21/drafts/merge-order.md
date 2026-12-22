# Merge order for open draft PRs (2026-12-21)

Independent check of the five draft reviews in this folder, plus #363.
Base: `origin/main` at `df5547a3`. Conflicts were tested with
`git merge-tree --write-tree` against main. For combinations, I merged in
order using dangling `git commit-tree` objects. No branch, ref or working
tree was changed. No R code or tests were run for this note.

## PRs

| PR | Branch | Head | Behind / ahead of main | Merges into main | Review recommendation | Confirmed blocking issues |
|---|---|---|---|---|---|---|
| #363 | `claude/docs-audit-20261221` | `1961487b` | 0 / 2 | clean | (audit record) | none |
| #339 | `codex/pigauto-long-chain-ess` | `7fb90797` | 13 / 1 | clean | merge | none |
| #349 | `codex/gbif-occurrence-page-schema` | `fb36f980` | 12 / 1 | clean | merge | none |
| #354 | `claude/pigauto-probability-cap` | `daf27e26` | 5 / 7 | clean | merge | none |
| #358 | `codex/pigauto-reference-examples` | `729b7676` | 5 / 5 | conflicts in 2 files | merge after fixes | 358:B1, 358:B2 (358:B3 overstated) |
| #346 | `codex/pigauto-phase4-review` | `35c6ce77` | 12 / 1 | conflicts in 8 files | hold | 346:B1, 346:B2, 346:B3 |

### Blocking-issue verdicts

- **358:B1, CONFIRMED.** On `codex/sparse-joint-preview` at `c61940ac`,
  `R/multi_impute.R` (around lines 700-731) treats a missing `draws_method` or
  `"auto"` as a request for the automatic method and calls
  `.mi_default_profile()`, which picks Classic REML profile for eligible
  designs. The PR text at `vignettes/multiple-imputation.Rmd` lines 260-261 is
  wrong for eligible designs. It is also not limited to the conflict hunk.
  The PR's line 32 ("...asks you to choose a draw method") merges cleanly. It
  would stay even if the conflict at line ~257 is resolved in main's favour,
  and it would contradict main's lines 36-40.
- **358:B2, CONFIRMED.** The PR changes line 10 of
  `vignettes/articles/large-tree-imputation.Rmd` to "The examples in this
  article use the downloadable Sparse Joint prerelease." That line merges
  cleanly, outside the conflict block. Main's `#automatic-engine` section
  needs pinned source `c61940ac` and says the prerelease predates automatic
  routing. So the merged opening sentence is false, however the conflict is
  resolved. If the conflict keeps main's side, the PR's moved Classic/Sparse
  Joint definitions paragraph is lost. The PR deleted it from its old place,
  and that deletion merges cleanly.
- **358:B3, OVERSTATED.** In the merge-tree result, all four
  `#fit-and-pool` links are repointed to `#impute` automatically
  (`pkgdown/index.md:21`, `vignettes/articles/large-tree-imputation.Rmd:343`,
  `vignettes/getting-started.Rmd:94`, `vignettes/multiple-imputation.Rmd:23`).
  None are left behind. Main had `## Impute` with the automatic id `impute`,
  so `{#impute}` keeps the same id. `## Fit and pool` still exists, so a
  missed link would still go to the section it pointed to before.
  The real risk is #346, which rewrites the `pkgdown/index.md` hunk that
  holds one of these links (see below).
- **346:B1, CONFIRMED.** Merging into main conflicts in 8 files. In
  `vignettes/multiple-imputation.Rmd`, the PR side of the second conflict
  replaces main's `### Draw methods by build` heading. Two remaining
  `#draw-methods-by-build` links would then break. In README.md, the PR side
  drops main's diagnostic-only wording for conformal and MC-dropout draws.
- **346:B2, CONFIRMED, with one correction.** The PR adds a second bird
  regression (50 species, `log(Mass) ~ log(Wing.Length)`). It overlaps with
  main's existing pooled-slope example (`bird-mass-*` chunks and
  `figures/bird-mass-pooled-slope.png`, with `log(Wing.Length) ~ log(Mass)`).
  The PR defines `{#bird-regression}` itself, so its links from 12 files
  resolve only if its side of the first conflict is kept. The review's phrase
  "anchor absent from main" is true but only matters under that resolution.
- **346:B3, CONFIRMED.** `tests/testthat/test-docs-phytools-warning.R` has
  three conflict hunks. The PR side drops main's `getting-started.Rmd`
  conformal checks and its loop over `rd` and `gs`. It also asserts "related
  species" in `vignettes/visualisation.Rmd`, which main's version lacks (0
  matches), in place of main's "tree position" (1 match).

## Pairwise file overlap

Only #358 and #346 share files. Every other pair touches disjoint files.

| Pair | Shared files | Real conflict? |
|---|---|---|
| #358 / #346 | `pkgdown/index.md`, `vignettes/articles/large-tree-imputation.Rmd`, `vignettes/getting-started.Rmd`, `vignettes/multiple-imputation.Rmd`, `vignettes/tree-uncertainty.Rmd`, `vignettes/visualisation.Rmd` | **Yes.** After main + #358, #346 still conflicts in the same 8 files. It also gets one extra hunk in `vignettes/articles/large-tree-imputation.Rmd` (4 to 5). The `pkgdown/index.md` conflict now contains #358's `#impute` link. `getting-started.Rmd` and `tree-uncertainty.Rmd` merge cleanly. Most of #346's conflicts come from main, not from #358. |
| #354 / #358 | none (`R/multi_impute.R` vs `R/multi_impute_trees.R`; `man/multi_impute.Rd` vs `man/multi_impute_trees.Rd`) | No. #358 conflicts only in its 2 vignettes after #354. |
| #354 / #339, #349, #363, #346 | none | No |
| #349 / #339, #358, #346, #363 | none | No |
| #339 / #358, #346, #363 | none | No |
| #363 / all | none (`AGENTS.md`, `docs/dev-log/...`) | No |
| #354 / #364 (not under review) | `NEWS.md` | No. #364 merges cleanly after main + #354. The #354 review's warning that `NEWS.md` and the exported-formals fixture would conflict with other open PRs did not hold for the PRs open now. |

Sequential check: main + #363 + #339 + #349 + #354 merges with no conflicts.
Adding #358 then conflicts only in `vignettes/articles/large-tree-imputation.Rmd`
and `vignettes/multiple-imputation.Rmd`, the same as against main alone.

## Recommended order

1. **#363.** Docs and `AGENTS.md` only, 0 behind main, no overlap with any other PR.
2. **#339.** Two files (`R/mi_posterior.R` and its test), clean, no overlap.
3. **#349.** Three files (GBIF/WorldClim and their test), clean, no overlap.
4. **#354.** Clean, and touches no file another PR under review touches.
   #364 also merges cleanly after it.
5. **#358, after fixes.** Rebase on main. Take main's side at
   `vignettes/multiple-imputation.Rmd` ~257. Also correct the line 32
   sentence (B1), which merges cleanly. Rewrite the line 10 opening of
   `vignettes/articles/large-tree-imputation.Rmd` so it does not say every
   example uses the prerelease, and keep the definitions paragraph (B2).
   Merge before #346 so #346 is rebased only once.
6. **#346, hold.** Rebase on main after #358. Keep main's
   `### Draw methods by build`, README wording and test assertions. Decide
   whether the 50-species bird regression should replace or be dropped in
   favour of main's pooled-slope example before keeping `#bird-regression`
   links. This PR is the one most likely to need re-cutting rather than
   rebasing.

Items 1-4 can merge in any order. The order above runs from smallest to largest change.
