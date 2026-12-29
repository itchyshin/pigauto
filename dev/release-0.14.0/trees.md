# Pooling over trees: multi_impute_trees() with joint draws

**Method.** `multi_impute()` on each tree; each data set is one draw of the tree and of the gaps given the tree. Rubin's rules over all data sets
(Nakagawa and de Villemereuil 2019, doi 10.1093/sysbio/syy089: 50 trees or more). Default: 50 trees, one data set each.

**Simulation (28 December 2026, Totoro, 400 tables).** 120 species. A base tree (`rcoal`); the true tree and 50 given trees are drawn from it in the same way (branch lengths times
exp(N(0, 0.5)), 10% of inner branches with a swapped neighbour). y = 0.5 x + 0.5 yes + tree-structured error. Gaps in x and yes with probability plogis(-1.1 + scaled y). GLS with
the tree of each data set, lambda fixed at 1. 95% intervals:

| Way | term | bias | true SD | mean SE | holds % |
|:--|:--|--:|--:|--:|--:|
| no gaps, true tree | x | -.003 | .098 | .094 | 94.5 |
| no gaps, 50 trees | x | .001 | .208 | .194 | 91.5 |
| complete species, 50 trees | x | -.026 | .209 | .204 | 95.2 |
| multi_impute_trees, 50 trees x 1 | x | -.022 | .205 | .254 | 95.0 |
| multi_impute_trees, 5 trees x 10 | x | -.018 | .212 | .237 | 92.2 |
| multi_impute, one given tree | x | -.013 | .248 | .196 | 81.0 |
| no gaps, true tree | yes | .004 | .274 | .246 | 95.0 |
| no gaps, 50 trees | yes | -.002 | .267 | .301 | 95.2 |
| complete species, 50 trees | yes | -.029 | .352 | .389 | 95.2 |
| multi_impute_trees, 50 trees x 1 | yes | -.136 | .246 | .361 | 95.2 |
| multi_impute_trees, 5 trees x 10 | yes | -.135 | .242 | .370 | 94.8 |
| multi_impute, one given tree | yes | -.128 | .269 | .371 | 91.8 |

Monte Carlo error of the last column: about 1.1 points. Median time 18.5 s for 50 trees on one core.

**Limits.** One kind of table, one level of difference between trees, 120 species. Class slopes are too close to zero, as with one tree. The multiple
imputation was no more precise than complete species for x here.

**Birds** (`trees300`, 300 species, 7 traits, ten masses hidden): pooled slope .3552 (SE .0098) over 50 trees, .3566 (.0096) on one tree; 363 s, 7 s per tree.
