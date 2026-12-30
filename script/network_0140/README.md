# The neural network of version 0.14.0 against the default

Run on 29 December 2026. The results are on the website page "The neural network: should you turn it on?".
Every table is filled twice, without and with `gnn = TRUE`, on one processor core each.

- `network.R`: other curves, covariates, several rows per species, averages of five networks, 3,000 and 10,000 species.
  `Rscript network.R <part> <first table> <last table> <cores> <part>.rds`. The six parts took 54 minutes on 86 cores.
- `curves.rds`, `covariate.rds`, `rows.rds`, `average.rds`, `large.rds`, `huge.rds`: one row per table and network (`net` is the
  number of networks, 0 for the default). `rmse` is for the hidden values, `cover` the share inside the 95% interval,
  `gate` the weight of the network, `sec` the time.
- `summary.R`, `summary.txt`: the summary, and what it printed.
- `several-covariates.R`, `several.rds`, `several.txt`: one trait and five covariates, with curves and interactions, after our
  simulations of April 2026 (`useful/phase1_lambda_sweep_verdict.md`). `regression` is an ordinary regression with the squares and products
  of the covariates, `squares` the default of pigauto with the same columns. `Rscript several-covariates.R several.rds 40 30`.
- `weaker-curves.R`, `weaker.rds`, `weaker.txt`: curves that make up 5% to 40% of the variation. `Rscript weaker-curves.R weaker.rds 100 60`.
- `growth.R`, `growth_page.rds`, `growth_repeat.rds`, `growth_repeat.txt`: the worked example with `growth_sim`, and the same with 100
  new versions of its data. `growth-figure.R` draws the figure of the page.
- `bird-and-28-settings/`: the first comparison of the page (28 settings: curves, straight lines, mixed tables and the birds, 200 tables each), run
  on 27 December 2026 with a development version before 0.14.0. `net-sim2.R` reads `defaults-sim.R`. `net2-*.rds`: one row per
  table, trait and `arm` (`none`: the default; `B`: the network as it is in 0.14.0; `B0`: the network with one width of interval for each trait).
  `summary.R`, `summary.txt`: the means. `clade_y` is whole groups missing, `mar` gaps that depend on another trait, `mcar` scattered gaps.
