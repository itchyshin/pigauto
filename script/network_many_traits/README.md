# Study 1: the network in tables with 2 to 16 traits

Question: does `gnn = TRUE` still help when a table has many traits and only some follow a curve?

- `many-traits.R` makes the tables and fits them, `summary.R` prints the results, and `study1.rds` holds them.
- 24 settings, 100 tables each, run on 30 December 2026 on 90 cores in 33 minutes. No table failed.
- A second analysis, written separately, gave the same cuts and standard errors in all 242 comparisons.

## Results

Cut in error (RMSE) against the default for the first trait, which follows a curve in x. Mean of 100 tables, in percent.
30% of every column is hidden.

| Extra traits | Species | Method | 2 traits | 4 | 8 | 16 |
|:--|--:|:--|--:|--:|--:|--:|
| Unrelated to x | 300 | network | 17.9 | 12.9 | 6.3 | 1.2 |
| | | random forest | 2.7 | 2.2 | 2.7 | 2.0 |
| | 1,000 | network | 17.8 | 16.8 | 12.7 | 7.2 |
| | | random forest | 6.7 | 6.3 | 7.0 | 6.1 |
| Straight in x | 300 | network | 17.9 | 22.2 | 23.5 | 25.2 |
| | | random forest | 2.7 | 15.9 | 26.1 | 29.8 |
| | 1,000 | network | 17.8 | 24.7 | 27.8 | 31.2 |
| | | random forest | 6.7 | 23.7 | 32.3 | 35.6 |

Standard errors: 0.3 to 1.4 for the network, 0.7 to 1.7 for the forest.

- Unrelated traits weaken the network. Given only the two useful columns of the same tables, it cut the error by 18% to 19%.
- Traits related in a straight line help both methods, and the forest more.
- Traits without a curve: the network leaves the default as it is. The forest makes them 2% to 14% worse.
- The network was more than 1% worse than the default in at most 3% of tables in any setting.
- 95% intervals held for 95% to 97% of hidden cells.
- 256 units or 2,000 epochs changed the first trait by 2% at most.

## Limits

- Simulated continuous traits, tree signal 0.7, one driver, four smooth curves, strong relation (about 80% of variance), gaps
  at random. Nothing here is about real data, discrete traits or whole clades without data.
- "Half" tables repeat curves: with 8 traits one extra trait has the first trait's own curve, and with 16 traits three have.
  They do not show what happens when every trait has a curve of its own.
- The first trait is the same in every setting with the same table number, so settings are not independent.
- The study shows that the gain fades, not why. A separate test on 12 other tables (300 species, 16 traits) points to the
  unrelated inputs: when the network predicted those columns but did not read them, its error was 0.49. It was 0.59 when it read
  them, 0.48 with two columns and 0.60 or 0.61 for the default.
