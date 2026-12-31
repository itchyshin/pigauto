# The network of 0.15.0 on tables of real species (31 December 2026)

| File | What |
|:--|:--|
| `real.R`, `summary.txt` | Seven tables, 36 traits, 10 repeats, network on or off. The rules are at the top of the script, written before the run |
| `squares.R`, `squares.txt` | Afterwards: the default with the square of every numeric column, on the same hidden values (three tables) |
| `heat-tolerance.R`, `heat-tolerance-score.R`, `heat-tolerance.txt` | Amphibian heat tolerance of issue 260: 2,661 rows of 524 species, single rows or whole species hidden |

Result: the network helped 2 of 37 traits (range size of birds, 11.6% lower error; upper heat limit, 10.0%) and harmed none. It did not reach the rule for "useful in general" (a quarter of the traits).
The heat tolerance test ran on 0.15.0 with the folds of `script/seed_validation_260`; `prepared.rds` comes from `prepare.R` there. The other tables are in `useful/`.
