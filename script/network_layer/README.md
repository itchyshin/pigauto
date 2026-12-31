# Is the graph layer worth keeping with several rows per species? (0.15.0, 31 December 2026)

With several rows per species the network has one graph layer by default, a transformer block across species. `layer.R` compares it with `n_gnn_layers = 0`
on 1,120 simulated tables (100 or 300 species, five rows each; seven kinds of relation; single rows or whole species hidden; 40 tables of each). The rule is at the top of
the script, written before the run. `summary.txt`: `none` is the error without the layer, `change` the difference in percent (positive: worse without it), `sl` and `sn` the seconds.

Result: **kept**. Without the layer the error was on average 0.7% higher, within the limit of 1%, but it was clearly more than 3% higher in five settings, and the rule allowed one. The largest
losses were where the slope or the best value differed among species and followed the tree (8% and 6% with 300 species, single rows hidden). Where whole species were hidden and all species shared
one curve, it was up to 7% lower without the layer. Fits took about a third of the time.

Without the layer the network also chooses its columns, so this compares two settings of `n_gnn_layers`, not the layer alone.
