# Times of `multi_impute()` with 1, 4 and 8 threads

One run each on a shared Linux server, 50 completed data sets.

- `tables.R` (lines `CPC` in `times.txt`): arguments are library, species, threads, data sets, kind of table. `steps37` is version 0.14.0, `cpc1` the
  code that runs short chains side by side. Runs with 50,000 species and 1 thread were stopped after 3 hours, so they have no line.
- `fifty.R` (lines `FIFTY`): the easier and harder tables of 50,000 species on the page about large trees.
  With 0.14.0 they took 2,176 s and 4,001 s on one core. The harder table is read from a file on that server.
- Between 1 and 4 threads the easier table differed by at most 4e-10. In the harder one the draws differed (pooled slope 0.1908035 and 0.1908047,
  standard errors 0.0074808 and 0.0074712).
