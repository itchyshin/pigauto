# Columns that matter only together

The first version of the filter tested each column alone, so it missed columns that matter only together. It now also tests pairs and threes, and then each
column again once the strongest are accounted for (`R/network_inputs.R`).

- `tables.R` makes 27 kinds of tables, and `run.R` fills them. The `new` runs use this version, with and without the network. The `old` runs use the network of 0.14.0
  (one network for all traits).
- `results.rds`: one row per table and method for new tables (numbers from 201 on): 30 of each kind with 300 species, 20 with 100 and 10 with 1,000. No table failed.
  `Rscript summary.R` prints the means. Numbers 1 to 20 were used to build the filter and are not in this file.
- `many-traits.R`, `many-traits.rds`: 400 tables with 4 or 16 traits (20 for each setting), with the final version.

- `gaps.R`, `gaps.rds`: 960 new tables where related traits have gaps (8 kinds, 40 tables each with 100, 300 and 1,000 species), before and after the last
  change to the filter (see below).

## Results (30 December 2026)

| Species | Kinds where the new network was clearly better | Clearly worse | Largest gain | Largest loss |
|--:|--:|--:|--:|--:|
| 100 | 14 of 27 | 1 | 24% | 13% (`dissim`) |
| 300 | 24 of 27 | 1 | 32% | 1% (`driverweak`) |
| 1,000 | 22 of 27 | 1 | 27% | 2% to 3% (`driver`, `driverweak`) |

"Clearly" means by more than two standard errors, on the same tables. `driver` with 1,000 species was just under that. On average, 95% intervals held 91% to 99% of the hidden values.

## A related trait with gaps

A later test (2,000 species, one covariate with a wave, one related trait with gaps; `theirs` in `tables.R`) showed that the filter often left out the related trait.
Where that trait is missing, the default model could not use it, so it missed more of the wave. The filter did not test this, and now it does.
On new tables the error fell by 4% with 300 species and by 5% with 1,000, and did not change with 100. The 95% intervals held 95% and 96% of the hidden values, against 94% and 92% before. In the seven
other kinds the error changed by 0.3% at most. So the table above, made before this change, still holds; its kinds with gaps (`driver`, `driverweak`, `ratio`) were run again.

## Limits

- Simulated tables only. The kinds were chosen by us, and two reviews proposed many of them because the first version failed there.
- With 100 species the tests have little power. The loss in `dissim` is known and not solved.
- More than three columns that matter only together are not searched for.
