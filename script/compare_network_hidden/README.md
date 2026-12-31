# Does the advice of `compare_network()` hold when only one trait has gaps?

An independent test of pigauto (31 December 2026) found that `holdout = "clade"` missed every large gain when only one trait had gaps. This is our own check, with new simulations.

- `run.R` simulates 300 tables of 300 species with two traits, `x` and `y`. `y` follows a straight line, a mild curve or a strong curve in `x`; lambda is 0.1 or 0.9 (50 tables each).
- Gaps are in `y` only (one clade of 10 to 30% of the species, or 60 scattered species), or in both traits (the clade). The change in error on these gaps with the network is the truth. No fit sees those values.
- `compare_network()` then gives its advice on the table with gaps. `hides` in the results: `all` is the function as it is; `y` is a changed copy that keeps `x` visible for the same species; `covariate` gives `x` as a covariate.
- `results.txt` is the output of `summarise.R`, and `tables.csv` has every test with a result (2,399 of 2,400).

"Found" counts the tests where the network lowered the error by at least 5% and the advice was "use the network".

What we found:

- With gaps in `y` only, `"clade"` found 0 of 130 gains and `"species"` 0 of 142. `"cell"` found 102 and 107. With `x` kept visible the same clades found 113 of 130.
- With gaps in both traits, the network never helped by 5%, and `"clade"` never advised it.
- With `x` as a covariate, `"clade"` found 113 of 128.
- Any test that keeps `x` visible can also be wrong the other way. With gaps in one clade, "use the network" came with a gain below 5% in 10 of 112 tables for `"cell"` (6 got worse), 17 of 130 with the
  covariate (7 worse) and 19 of 132 for the changed copy (8 worse). The worst was 29% more error.

One of the 300 tables has no result for the changed copy with clades, because one round chose only species whose `y` was missing already.

Not tested: more than two traits, classes, several rows per species, and other sizes of the table. The code was the development version after 0.15.0. The run took about 13 minutes on 60 cores.
