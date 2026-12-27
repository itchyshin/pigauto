# Gates of the random slopes work

The limits were fixed in the plan before any result. None was changed. Status on 26 December 2026.

| Gate | What must hold | Status | Evidence |
|---|---|---|---|
| A1 | The prototype equals a dense likelihood and `lme4` | PASS | `gates/A1.R` |
| A2 | All runs of the design simulation exist, at most 5% failures, or marked not comparable | PASS | `gates/A2.R` |
| A3 | Every number in the design comes from the result files | PASS | `gates/A3.R` |
| A4 | The group effect is exact in the same pass | PASS | `gates/A4.R` |
| N1 | The network captures species slopes | FAIL: it does not. This was a question, and the answer ruled out that route | `gates/N1.R` |
| B1 | The design covers all slope types, and every point of the outside review is answered | PASS (judged by hand) | `DESIGN.md`, `CODEX-REVIEW.md` |
| C0 | Without the new arguments nothing changes (1e-10) | PASS | `gates/C0.R` |
| C1 | Filled tables, one common slope: pooled coverage at least 93%, within 1.5 points of the full data | PASS: 96.0% (full data 95.0%) | `gates/BUILD.R` |
| C2 | The compiled model equals the dense one (relative 1e-8) | PASS | `tests/testthat/test-row-model.R` |
| C3 | Slope variance within 10%, at most 0.01 when it is 0; fills cover 93% to 97% | PASS: 3.5% off or less; 0.008 when 0; fills 94.9% to 95.1% | `gates/BUILD.R`, `check/fill.R` |
| C4 | Filled tables with species slopes: pooled coverage at least 93%, within 1.5 points of the full data | ABANDONED, see below | `gates/BUILD.R` |
| C5 | Group variance within 15%; slope within 5% with one group far off | PASS: 0.103 (truth 0.10); slope 0.510 (truth 0.50) | `gates/BUILD.R` |
| C6 | Package check without errors or warnings, all tests pass | PASS, without vignettes (no pandoc on the server) | All test files; the numbers are in the last line of this file |
| E1 | A table shaped like Ed's runs from `multi_impute()` to `pool_mi()` | PASS: slope -0.0128 (full data -0.0130) | `gates/E1.R` |
| R1 | Only this branch changed; at most 60 processes | PASS | `git diff`; the runs used 40 to 60 |

ABANDON: N1 The network does not capture species slopes under the limits set before the results, so the claim that it does is given up. The slopes are built into the joint model instead, and `species_slopes` with `gnn = TRUE` stops with a message.

ABANDON: C4 The part "at least 93%" is missed in the four settings with slopes that follow the tree (91.2% to 92.5%), and it is given up, not lowered. The part "within 1.5 points of the full data" holds. The same model on data without any gaps misses 93% too, so better filling cannot reach it: the regression after filling takes its variances as known. Shinichi accepted coverage below 95% here on 26 December 2026. Possible causes, not tested: REML variances taken as known, and a small effective sample size for a slope at the root of the tree. A small-sample correction or a calibration may bring it to 95%; this is left for later (see the roadmap). What users get in its place: the interval in `row_model$slopes`, from the draws, held the truth in at least 93% of tables in every setting with species slopes (93.3% to 99.2% in settings 2 to 6, 93.4% with one far group), and the help says to use it when slopes may follow the tree.

Correction: the first scores of the fills (93.3% to 94.5%) compared each fill with the standard error of another row, because `prediction$se` has its own row order. The values above come from `check/fill.R`, with 500 tables in each of the nine settings and each fill matched to its row. Rows of species without any measured value: 94.3% to 95.6%.

Last run of all gates on the code of commit b64e75d1 (26 December 2026): 216 test files, 9,530 checks, 0 failed, 24 skipped; package check with 0 errors and 0 warnings, without vignettes. The full simulation was run again on this code: 13,500 tables, 1 refused (`results/final.md`). Afterwards the branch was moved onto commit 285b1883 of the base, and help, two messages and two tests were changed. On that version (commit b2c94472) C0, E1, all tests (9,554 checks, 0 failed, 24 skipped) and the package check (0 errors, 0 warnings) were run again, and five test tables give the same numbers (1e-12).
