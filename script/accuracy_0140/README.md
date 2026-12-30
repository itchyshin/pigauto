# Accuracy and 95% intervals of `impute()` in version 0.14.0

Run on 29 December 2026. The tables are on the website page "What we tested and what we found".

- `accuracy.R`: simulates and fills the tables. `Rscript accuracy.R accuracy.rds 200 60` (output, tables per setting, cores).
  With 1,000 species it uses half as many tables. It took about 25 minutes on 60 cores.
- `accuracy.rds`: one row per table and trait. `err` and `base` are the summed squared errors of pigauto and of the mean of the measured
  values (for classes, the share that was right, and that of the commonest class). `cover` is the share inside the 95% interval.
- `summary.R`, `summary.txt`: the summary, and what it printed.
- `what-to-measure.R`: the comparison on the page "What to measure next".
