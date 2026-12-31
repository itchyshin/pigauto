# Columns that matter only together

The first version of the filter tested each column alone, so it missed columns that matter only together. It now also tests pairs and threes, and then each
column again once the strongest are accounted for (`R/network_inputs.R`).

- `tables.R` makes 27 kinds of tables, and `run.R` fills them. The `new` runs use this version, with and without the network. The `old` runs use the network of 0.14.0
  (one network for all traits).
- `results.rds`: one row per table and method for new tables (numbers from 201 on): 30 of each kind with 300 species, 20 with 100 and 10 with 1,000. No table failed.
  `Rscript summary.R` prints the means. Numbers 1 to 20 were used to build the filter and are not in this file.
- `many-traits.R`, `many-traits.rds`: 400 tables with 4 or 16 traits (20 for each setting), with the final version.

## Results (30 December 2026)

| Species | Kinds where the new network was clearly better | Clearly worse | Largest gain | Largest loss |
|--:|--:|--:|--:|--:|
| 100 | 14 of 27 | 1 | 24% | 13% (`dissim`) |
| 300 | 24 of 27 | 1 | 32% | 1% (`driverweak`) |
| 1,000 | 22 of 27 | 1 | 27% | 2% to 3% (`driver`, `driverweak`) |

"Clearly" means by more than two standard errors, on the same tables. `driver` with 1,000 species was just under that. On average, 95% intervals held 91% to 99% of the hidden values.

## Limits

- Simulated tables only. The kinds were chosen by us, and two reviews proposed many of them because the first version failed there.
- With 100 species the tests have little power. The loss in `dissim` is known and not solved.
- More than three columns that matter only together are not searched for.
