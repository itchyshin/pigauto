# After-task: species slopes, a group effect and filled tables for repeated rows (27 December 2026)

Merged as itchyshin/pigauto#396, merge commit e41e86f8. Decision record: D-398 in the shared Brain.

## 1. Goal
Let pigauto impute repeated records when the slope on a covariate differs among species, starting from issue #315. Off by default.

## 2. Implemented
- `multi_impute()` makes filled tables from repeated rows and covariates.
- `species_slopes` gives each species its own slope on one covariate. The slope is one more latent column of the joint model, with a tree part and a non-tree part. `slope_x` chooses raw or within-species values.
- `row_group` adds an effect of one group.
- The common slope and its interval are in `posterior$row_model$slopes`.

## 3a. Decisions and Rejected Alternatives
- The joint model was extended. The network was rejected because it did not capture species slopes (gate N1). BACE was rejected because version 1.0.6 refuses such slopes.
- One covariate may have species slopes, and it must be complete (Shinichi).
- Pooled coverage below 95% is accepted for now and recorded in the roadmap (Shinichi, 26 December).
- The merge was approved with an unfinished coverage check (Shinichi, 27 December: "yes, merge it now").
- Assumptions made without asking: chains count as settled at R-hat below 1.05 with 200 draws, or below 1.1 with 100. A stricter rule would refuse more tables.

## 4. Files Touched
`git diff --stat a4e61935 3ec779ba` lists all 72 files. The main ones are `src/row_model.cpp`, `R/mi_joint.R`, `R/multi_impute.R`, `R/impute.R`, `tests/testthat/test-row-model.R`, `tests/testthat/test-row-table.R`, the help pages, five articles or vignettes, `NEWS.md` and `dev/random_slopes/`.

## 5. Checks Run
- Commit b2c94472: 216 test files, 9,554 checks, 0 failed, 24 skipped. Package check: 0 errors, 0 warnings, 3 notes, without vignettes.
- Pull request head 3ec779ba: Linux (release and devel), macOS and Windows passed. Test coverage was cancelled at its 90-minute limit.
- Simulation on commit b64e75d1: 13,500 tables, 1 refused. Results are in `dev/random_slopes/results/final.md`, and all gates in `dev/random_slopes/GATES.md`.

## 6. Tests of the Tests
The compiled model is compared with a dense likelihood. Gate C0 compares results without the new arguments with the base version (1e-10). The simulation compares pooled coverage with the same analysis on data without gaps.

## 7a. Issue Ledger
- #315: the reply was posted on 27 December with Shinichi's yes. The issue stays open.

## 8. Consistency Audit
Help, articles, roadmap and NEWS were updated together. The draft reply was checked against the merged code and the result files. This found a wrong `data2` argument for `brms::brm_multiple()` and a statement about the number of traits that was stronger than its evidence. Both were corrected in the draft.

## 9. What Did Not Go Smoothly
- The first scores of the fills compared each fill with the standard error of another row. They were corrected and the simulation was run again.
- A table shaped like the one in #315 showed two faults that the reviews and the simulation had missed: a chain that did not move, and wrong advice against pooling.
- Skipping five slow tests under coverage did not bring that check below its limit.

## 10. Known Residuals
- Gate C4 is openly abandoned: with slopes that follow the tree, pooled intervals held the truth in 91.2% to 92.5% of tables, below the limit of 93%. Full data gave 91.0% to 92.4%. The cause is not tested.
- The interval of the common slope is too wide when slopes do not vary (100% coverage).
- In a small test with species slopes, four traits worked in 2 of 2 tables and five were refused in 2 of 2.
- The coverage check does not finish on main either. Changing its limit needs Shinichi's OK.

## 11. Team Learning
Test on a table shaped like the user's own, and check example code against the source of the package it calls. Memory receipt: D-398 and the pooled slope plan of 22 December were used. Golden Set: not run, because no known class of mistake from it was in scope.

## 12. Cross-Product Coverage
This work does NOT cover: slopes on a covariate with gaps, slopes for more than one covariate, slopes for classes or other non-numeric traits, population and individual levels, more than one group effect, species slopes with `gnn = TRUE` (it stops with a message), or a fix to BACE. The data of issue #315 were not analysed.
