# A squared term after multi_impute()

31 December 2026, development version after 0.15.0. `square.R`: 100 simulated tables, 200 species, 30% gaps, 20 completed data sets each. True slope of the squared term: 0.5. Columns: mean slope of the squared term, and the share of tables whose 95% interval held 0.5.

| Gaps | as now | square as a trait of its own | full data |
|:--|:--|:--|:--|
| outcome, at random | 0.35, 22% | 0.50, 98% | 0.50, 96% |
| predictor, at random | 0.37, 57% | 0.50, 93% | 0.50, 96% |
| predictor, depending on the outcome | 0.30, 35% | 0.59, 63% | 0.50, 96% |

The regression used the true tree signal (0.6). One shape of curve, one table size, one amount of gaps.
