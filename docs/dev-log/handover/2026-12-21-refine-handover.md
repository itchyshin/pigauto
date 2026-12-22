# Handover: refined code and documents

21 December 2026 · from Claude to the next session

## Where things stand

| Branch or PR | What it holds | Next step |
|---|---|---|
| `claude/refine-integration` (draft #367) | main, drafts #339, #349, #354, #358 (rebased), #363, #364, all fixes, version 0.12.0.9000, all documents | Shinichi reviews and merges |
| `claude/refine-henderson-se` (draft #365, built on #367) | REML variance for the baseline standard error, with a NEWS note | accepted by Shinichi on 21 December; he merges it second |
| `claude/refine-docs` (draft PR, built on #367) | ten new tutorial pages, shorter old pages, grouped menu | Shinichi reviews and merges third |
| `claude/refine-user-surface` (draft PR, built on the tutorials) | one clear warning for unused covariates, `species_col` with one row per species, `method = "one_at_a_time"`, and the pages that describe them | Shinichi reviews and merges last |
| #366 | fixes to the Sparse Joint preview | Shinichi reviews and merges into the preview |
| #346 | bird regression tutorial | closed on 21 December at Shinichi's request; the branch remains |

If the combined PR is merged, #339, #349, #354, #363 and #364 are contained in
it. #358 was rebased, so GitHub will not mark it as merged.

Classic stays the default in `impute()`. The pooling guard is unchanged. Keep
#321, #318 and #260 open. The old checkout on `handover/2026-08-09-cursor` was
not touched.

## Decided on 21 December

One combined PR, which Shinichi merges. #365 accepted with a NEWS note. #346 closed. A GitHub release
after the merges, and no CRAN submission. The three code changes above.

## Decisions waiting for Shinichi

1. Put the rescored October results on the website? They are in
   `docs/dev-log/validation-20261018/rescore-20261221/`.
2. Should `impute(gnn = TRUE)` refit the baseline to all measured values, as `gnn = FALSE` does? In six
   sets of hidden bird masses, the version without a refit had larger errors every time.
3. The four findings in section 10 of `docs/dev-log/after-task/2026-12-21-refine-code-and-documents.md`.
4. Is the roadmap right about what works, what is experimental and what is not available?
5. Whether `simulation-study` should appear on the website. It is written and
   checked, but the site build removes it.
6. An unpushed branch, `codex/overnight-docs-audit`, documents the
   random-number behaviour that #364 fixes. Only one of the two should land.

## Next immediate steps

1. Merge in this order: #367, #365, the tutorials, the code changes. Each later PR shows only its own
   changes once the one before it is merged. Close #358 by hand.
2. Rebuild the website and check the installation text.
3. If the preview is to stay, merge main into it. The conflicts will be in the
   two vignettes about draw methods and large trees.
