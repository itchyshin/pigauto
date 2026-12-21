# Pigauto handover to Claude

Codex to Claude · 21 December 2026

## Critical context

Keep Classic as the default in `impute()`. On the Sparse Joint preview,
`engine = "auto"` is opt-in and routes eligible large two-continuous-trait
inputs to analytic Sparse Joint prediction. It otherwise selects Classic,
subject to the usual input checks. This change left the pooling guard in
place. Preview automatic Classic REML profile draws are prediction-only.
Keep #321 open for Sparse Joint follow-up, #318 open for website review,
and #260 open for GNN seed sensitivity.

## State and priorities

| Repository or lane | Commit / PR | Evidence and next step |
|---|---|---|
| `main`, tutorial update | `af75e4df`, #361 merged | [Linux release, Linux devel and macOS passed](https://github.com/itchyshin/pigauto/actions/runs/50881196855). |
| Sparse Joint preview | `c61940ac`, #360 merged | [Preview CI passed](https://github.com/itchyshin/pigauto/actions/runs/50864222144). Auto routing and the pooling guard are covered. |
| Public pkgdown | `af75e4df`, [deployment run](https://github.com/itchyshin/pigauto/actions/runs/50917134457) | Shinichi approved publication. The workflow was enabled and dispatched once from main. Deployment passed. All six public pages, automatic routing, Older scripts, and the updated links were checked. |
| Other draft lanes | #358, #354, #349, #346, #339 | PROTECTED. Check each PR's current ownership before treating its work as part of this handover. |

## What was accomplished

The six tutorials now lead with current workflows. The 1,000-tip example
selects Sparse Joint and the 300-tip example falls back to Classic. Both
were run against preview commit `c61940ac`. The Multiple Imputation
tutorial distinguishes defaults by build and puts older conformal and
MC-dropout draws under **Older scripts**. Conformal prediction intervals
are a separate output from those historical diagnostic draws.

Pat and Rose confirmed the revised pages help readers choose the right
install and distinguish preview REML profile from regular Classic MCMC.
All six pages rendered privately and the local docs check passed 35
assertions.

The synthetic large-tree slope study did not qualify a change to the
pooling guard. Keep collaborator data and private verification artifacts
out of GitHub.

## Files and landing state

| Artifact | State |
|---|---|
| `vignettes/articles/large-tree-imputation.Rmd`, `vignettes/multiple-imputation.Rmd`, `vignettes/common-pitfalls.Rmd`, `vignettes/gnn-architecture.Rmd`, `vignettes/tree-uncertainty.Rmd`, `vignettes/visualisation.Rmd` | LANDED via #361. |
| `R/impute.R`, `R/impute_auto.R`, `man/impute.Rd`, `script/sparse-refresh/check-archive.sh`, `tests/testthat/test-impute-auto.R` | LANDED on the preview via #360. |
| `docs/dev-log/handover/2026-12-21-claude-handover.md` | CARRIED-OVER as a documentation-only handover branch. Fetch with `git fetch origin handover/2026-12-21-claude`. |
| Original shared checkout on `handover/2026-08-09-cursor`, other feature branches and their local changes | PROTECTED and outside this lane. The landing gate reported 33 changed or untracked entries in the shared checkout and unpushed commits on sibling branches. Inspect with `git status --short --branch` and `git worktree list`; seek the relevant owner's instructions before resuming any of them. |
| Private preview, logs, compiler outputs and local libraries | Local verification artifacts. Do not stage them. |

FINDINGS-OF-RECORD: none. The unmerged handover branch introduces no new scientific finding.

## Next immediate steps

1. Run the rehydration checks below and classify each item. Confirm the
   publication receipt and issue state. Do not rerun a successful deployment.
2. If #321 has new feedback, summarise it and confirm which preview build
   was used before proposing further changes. Keep #321 open.
3. Carry forward the prediction and pooled-inference validation boundaries
   when reviewing the next work. Request a new scope decision before
   changing an estimator, default, pooling permission, or release.

## Blockers and gotchas

The downloadable Sparse Joint prerelease predates automatic engine routing.
Use the pinned preview source in the routing tutorial and restart R when
switching builds. Current work did not release a new archive or submit to CRAN.
The project has multiple lanes, so this note does not replace a global
snapshot pointer.

## How to resume

From a clean checkout or a new worktree, read `AGENTS.md` and `CLAUDE.md`.
Check `git status --short --branch`, `git worktree list` and
`~/shinichi-brain/tools/lane_preflight.sh "$PWD"`. Fetch main and the preview,
then compare the heads with the table. Confirm `gh issue view 321 --json state`
and the Actions runs above. Use R with the package dependencies installed
for any later authorised verification. The focused documentation command
is `Rscript -e 'devtools::test(filter="docs-phytools-warning")'`.
Do not assume SSH access or reuse another process's credentials.

```sh
claude "Read AGENTS.md and docs/dev-log/handover/2026-12-21-claude-handover.md. Run the handover rehydration steps, reconcile them with the current git state, then continue only the OWED Next Immediate Steps."
```

Read AGENTS.md and docs/dev-log/handover/2026-12-21-claude-handover.md. Run the handover rehydration steps, reconcile them with the current git state, then continue only the OWED Next Immediate Steps.
