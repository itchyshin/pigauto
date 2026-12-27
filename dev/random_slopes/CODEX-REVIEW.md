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

# Codex review of the code, 26 December 2026, and what was done

Same reviewer and effort, read only, on commit `062afac3`. Verdict: do not merge before fixes. It checked the target of the chains, the joint draws, the prediction variance, row alignment, scaling and results without the new arguments, and found them right by reading. It has not seen the fixes.

| # | Point | What was done |
|---|---|---|
| 1 | The generated files that connect R to the new C++ code were not in the commit | Added |
| 2 | With traits measured in different rows of a species, the non-tree species part was dropped | It is now dropped only when every species has one row. Test added |
| 3 | The slice sampler for the group variances had a step limit that can bias it | One step budget, divided at random (Neal 2003). Test added |
| 4 | A trait with very few values could stop `impute()` when its check cells were held out | Such a trait is scored with its mean. Fewer than 3 values in all gives a clear error. Test added |
| 5 | A covariate named like the internal group column was taken for a group | The internal name now avoids all covariate names. Test added |
| 6 | A covariate that hardly varies within species could be reported with the between-species slope | The column is followed by name. Test added |
| 7 | The rule for the chains did not look at the variances and correlations of the rows | It does now, with a wider limit. The help says what is not checked |
| 8 | `trait_model = "older"` was ignored in `multi_impute()`, and `slope_x` alone did nothing | An error and a warning. Tests added |
| 9 | Help pages not built, and the claim on intervals too wide | Built; the numbers now come from the final simulation |

One more change came from the first run of the final simulation (13,500 tables, before these fixes): 95% ranges of filled values held 92.9% with two traits, just below the limit of 93%. The standard error left out that the variances are estimates. It now includes this. The simulation was run again after all fixes.

A table shaped like Ed's (12,098 rows, very unequal numbers per species) then showed a fault that neither review nor simulation had found: one of the four chains never moved, so `multi_impute()` refused to make tables. The starts and step sizes ignored the size of the table. They now follow the curvature of the likelihood at the best fit. Test added; it fails on the older code.

# Check of the fixes by a fresh reader, 26 December 2026

A helper that had not seen the work read the fixes and the claims (read only). It judged eight of the nine fixes right and the ninth (help) wrong in one claim. It found no fault in the model or the draws.

| Point | What was done |
|---|---|
| The help said that the regression in the simulation ignored the tree. It did not | Corrected. A warning now says that `lmer()` intervals are far too short when slopes follow the tree (33% to 82% in the design simulation) |
| One repeated species among 200 made the chains fail in 7 of 20 tables | The non-tree species part now needs 10 species with two or more measured rows. Tests added |
| The help left out some values that the chains do not check | Added |
| `impute()` used draws that had not settled without saying so | A warning. Test added |
| One sparse trait switches slopes off for all traits | Said in the help, the article and the message |
| The chains did not start exactly at the best fit (signs) | Fixed |
| 93% to 99% was stated for all settings | Now for differing slopes only, and the 99% is called too wide |
| The numbers of the 12 example tables had no script | `check/article_tables.R` |
| The spread over draws was taken around their own mean | Now around the filled value |

# Second check of the fixes, 26 December 2026

Two more fresh readers read the last fixes and all text for users, and two others tried to refute what they found. All seven points held.

| Point | What was done |
|---|---|
| A trait measured once per species made `multi_impute()` refuse the table (6 of 6 and 6 of 8 tables), because the chains had to agree on a split that the data cannot show | The rule now looks at level and row together for such a trait: 16 of 16 tables with one such trait worked (the third check below found others that did not). Two traits that never share a row still stop in 15 of 16 tables, because the data cannot show how they go together; the message now names them. Tests added |
| The rule of 10 repeated species ignored the number of rows. With 9 species of 30 rows it made intervals of a species without data too short (86% to 88% instead of 93% to 95%) | The rule now counts rows beyond the first of each species. The cost: with 9 species and two traits the chains did not settle in 4 of 16 tables, and `multi_impute()` then stops. Test added |
| Five statements in the help, news and articles were wrong, out of date or too broad | Corrected |

# Third check, 26 December 2026

Four fresh readers, one angle each, and a second reader for each who tried to refute the findings.

| Point | What was done |
|---|---|
| The simulation compared each fill with the standard error of another row (`prediction$se` has its own row order), so its coverage of fills did not test what it claimed | Scripts and test corrected, fills scored again: see `GATES.md` |
| `compare_methods()` and other functions fitted the older model, without slopes or group, to data that ask for them, and did not say so | They now stop and say what to change |
| The standard error of a species' own slope left out the uncertainty of the variances | It is now included, as for the fills. Coverage of the true slopes of species (100 tables each): 20 species 82% before, 96% now; 50 species 87%, 94%; 200 species 93%, 94% |
| A trait measured once per species could still make `multi_impute()` refuse a table | Chains that are close to agreement now run up to three times longer. Refused: 3 of 60 tables before, 1 of 60 now |
| A trait with one value per species gave an unclear stop; blank group names counted as a group; fewer than 3 groups could be left after species were dropped | Each now stops with the name and the remedy |
| With values hidden, scores could come from the model with one common slope | A warning says so |
| `pair_counts` counted rows, or was 1; `converged` was always `TRUE` | Corrected |
| With several hundred groups the fit takes very long, and nothing said so | A message and the help now say so. A faster method is left for later |
| A missing note about the log scale | Refuted: the note is given |

## Fourth check, before the merge

Two fresh readers (the last fixes; the branch together with its base), each with a second reader who tried to refute.

| Point | What was done |
|---|---|
| A table with one row per species and one copied row is stopped, with a message about traits with one value per species | The stop stays, because the likelihood can have no upper limit in such a table when the trait follows the tree closely. The message now says to remove the copies |
| `?impute` still said that `multi_impute()` takes one row per species and no covariates from the joint model | Corrected |
| The text of the pull request gave one limit on traits for both functions | Corrected: `multi_impute()` needs continuous traits |
| Found by us in gate E1: for tables from settled draws, the printout and `with_imputations()` advised against pooling when only the best fit had not fully converged | They now go by the draws, and a warning says what is less sure |
