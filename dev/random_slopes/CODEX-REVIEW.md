# Codex review of the design, 26 December 2026, and what was done

Reviewer: gpt-6.2-sol, high effort, read only. It recomputed the summary from the raw results and they matched. Verdict: it would approve after the fixes below. It has not seen the fixes.

| # | Point | What was done |
|---|---|---|
| 1 | The 95% interval of the common slope is too short when slopes follow the tree. Use a parametric bootstrap | Fixed another way: intervals from the draws that filled tables need anyway. Tested on 35 settings. No second method is needed |
| 2 | The draws had no acceptance rule and one short chain | Four chains; released only if they agree (R-hat below 1.05) and are worth 200 independent draws. Tested |
| 3 | Two-trait gaps were made in the wrong order and favoured the method | Corrected and run again (240 tables). Fills are now scored apart by whether the other trait was measured |
| 4 | `multi_impute()` stops before it could reach the new model | Already in the plan; the stops are now named in the build steps |
| 5 | Two rows per species can carry information on tree slopes | The rule now stops slopes only when they cannot be told from noise |
| 6 | The gain depends on how slopes differ | A table shows the three cases, also where there is no gain. Models with one slope part were run |
| 7 | The words on the network and BACE were too broad | Now about the versions tested |
| 8 | The group effect is tested for exactness only | Said so. Step 4 tests recovery and two traits with gaps |
| 9 | Say when filled tables help | The first advice is now to fit the model to the measured rows |
| 10 | Scale the tree as the package does | In the design and in the tests of step 1 |
| 11 | Use one engine for both functions and start simple | Build steps shortened |
