# The network that picks its own columns, against the network before it

Study 1 (`script/network_many_traits`) showed that unrelated traits take the gain of the network away. Now each trait has a small
network that reads only the columns which help to explain what the baseline missed (`R/network_inputs.R`).

- `confirm.R`: the settings of study 1 with new tables (numbers 601 to 660), and two new kinds: "own" (each curved trait has a curve of
  its own) and "pair" (the first trait depends on x times a second trait). 32 settings, 60 tables each, 30 December 2026.
  `Rscript confirm.R 601 660 <cores> <out> new` with this version, `old` with the version before it. No table failed.
- `new.rds`, `old.rds`: one row per table, method and hidden trait. `Rscript summary.R new.rds old.rds` prints the summary.

## Results

Cut in error (RMSE) against the default for the first trait, which follows a curve. Mean of 60 tables, in percent. 30% of every column is hidden.

| Other traits | Species | 4 traits, old | new | 8 traits, old | new | 16 traits, old | new |
|:--|--:|--:|--:|--:|--:|--:|--:|
| Unrelated | 300 | 9 | 14 | 5 | 13 | 1 | 12 |
| | 1,000 | 16 | 17 | 12 | 17 | 7 | 17 |
| Straight | 300 | 19 | 20 | 22 | 22 | 24 | 25 |
| | 1,000 | 24 | 24 | 27 | 28 | 30 | 30 |
| Half of them curved, few different curves | 300 | 11 | 11 | 4 | 3 | 2 | 2 |
| | 1,000 | 15 | 15 | 8 | 8 | 3 | 2 |
| Half of them curved, each with its own curve | 300 | | | 3 | 6 | 2 | 4 |
| | 1,000 | | | 9 | 11 | 3 | 7 |
| The first trait depends on two columns together | 300 | | | 2 | 8 | 1 | 8 |
| | 1,000 | | | 9 | 13 | 3 | 13 |

- With two traits nothing changed (15% with 300 species, 17% with 1,000).
- The new network was more than 1% worse than the default in at most 3% of the tables of any setting, for the first trait.
- 95% intervals held 95% to 97% of the hidden values of the first trait.
- "Few different curves": the new network was about 1% worse than the old one in three of six settings.
- The new network took longer: up to about 3 times as long with 1,000 species. The two versions did not run side by side
  under the same load, so the times are rough.

## Small tables

`few.R` compared rules on 1,100 more tables (numbers 701 to 800) with 100 or 300 species. With two traits and 100 species the test of the only other
column missed some curves (cut 10.3%, the old network 11.1%), so a single other column is now always read (11.0%). Reading all of two or
three other columns made the gain with unrelated traits smaller, and a looser test changed little. `confirm.R` ran before this change, which
affects only its settings with two traits.

The tables of `script/network_0140` were also filled again. With curves, one covariate and mixed trait types the new and the old network were alike,
apart from curves with two traits and 100 species (before this change). With five covariates and 300 species the new one cut the error by 35% to 41%
where the old one cut it by 29% to 39%.

## Limits

- Simulated numeric traits, tree signal 0.7, a strong relation, gaps at random.
- Two independent reviews found relations that a first version missed: few-valued columns, slopes that differ among classes, and
  whether a value was measured. These were added before this study, and are in `tests/testthat/test-network-inputs.R`.
- These results are from the first version of the filter. It missed columns that matter only together; see `together/` for the present version.
- With several rows per species nothing changed.
