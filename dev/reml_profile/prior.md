# Prior of the correlations: the fit and the draws

`impute()` takes the centre and the spread of the prior of the total correlations from the pairs of
traits themselves (empirical Bayes, `.z_prior_pairs()`). That gives good fills. The draws of
`multi_impute()` used the same prior and carried the uncertainty of the spread, but not that of the centre.
With three traits the centre is found from the same three correlations that it then holds in place.

Measured (60 species, exact chains and the package's sampler agree): 95% intervals of a total correlation held
the true one in 29% to 54% of tables with three traits, and in 74% on average over 96 settings (3 and 5
traits; 60, 100, 300 species; correlations equal, unequal, of mixed signs, zero; 19,200 tables). Pooled slopes
suffered less: 97% (90% to 99.9% by setting), standard errors 13% too large on average.

The draws now take the prior of a pair fitted alone for every total correlation: Fisher z ~ N(0, 1).
The prior of the difference between the tree and the non-tree correlation is unchanged (changed later for two traits: last section). In the study of the
cause this gave 93% to 96%. One and two traits had this prior already. `impute()` is unchanged.

Traits with classes that fall back to a normal distribution around the fit get the same prior by one Newton step
per draw component, as the fit does. (The penalty for three and four traits, below, only decides how far this step is
taken; it is not in its direction or in the spread. The simulations by trait type were run with exactly this.) In the same place the scale of a threshold trait, which the model does not have,
is taken out of the covariance of the parameters (it was drawn with variance 1/4 in the log, and made the
correlations of these traits too variable).

## Three and four traits: away from a singular matrix

A second fault remained after the wider prior. With three traits and tree shares 0.1, 0.5 and 1, intervals of
one correlation held the true one in 63% to 71% of tables at every number of species, with exact chains too. MCMC with its own
prior held 96% (50 tables). Nothing kept the tree and the non-tree matrix from being singular with three traits
(the penalty is (K - 3) / 4), so the model gave all the tree signal of the weak trait to another one.

The draws of three and four traits now have the penalty 0.5, as five traits do. Rules were written before the runs
(P1: 95% intervals of correlations hold 92.5% to 98% per pattern, and no setting clearly below). Batch 1, 60 tables per setting
(two traits: 60 to 100), 48 settings per number of traits:

| Traits | Settings clearly below: before | 0.5 | 1 |
|:--|:--|:--|:--|
| 2 | 2 | 6 | 6 |
| 3 | 5 | 0 | 3 |
| 4 | 3 | 5 | 5 |

So two traits keep the prior they had. Pooled slopes passed (no setting clearly below 93%) with 0.5. What stays: with very unequal
tree shares, correlations of mixed sign and four traits hold 85% to 88%, and two traits 82% to 89% on average.
Chains for every table (without the weights) held 88% to 91% and failed.

## Confirmation on new tables

Batch 2: the final prior, 192 settings with 60 new tables each (11,520). Rules were fixed before the run.

| | Slopes hold | Correlations hold |
|:--|:--|:--|
| All | 96.0% (no setting clearly below 95%) | 93.6% |
| 2 traits, equal and very unequal lambda | 96.8% | 95.6%, 84.9% |
| 3 traits | 96.6% | 95.2%, 94.3% |
| 4 traits | 95.1% | 94.8%, 93.0% |
| 5 traits | 96.1% | 93.6%, 93.3% |

Correlations are clearly below 92.5% (the limit of the rule) in 13 settings: 6 of the 48 with two traits (all with lambda 0.1 and 1), 3 of those with
four and 4 of those with five. So two traits with very unequal lambda miss the rule for correlations (92.5% to 98%), and pass the one for slopes.
On 396 of these tables (100 and 300 species) the Markov chain (`draws_method = "posterior"`) held 97% of the correlations, against 81% here;
slopes held 98% with both, with equal standard errors (101 s against 0.7 s per table).

Slopes that are not zero were 0.009 (2.3%) too small on average: 3.8%, 2.3% and 0.9% with 60, 100 and 300 species.

More traits, 40 and 60 species (480 tables): slopes hold 97%; correlations hold 90% with six and eight traits, and only 73% to 83% where all
correlations are 0.6. The check of the weights failed in 99% of these tables, and the short chains then settled in all of them; it took 16 s on average, 35 s at most.

Against long chains (four per table), the ends of the 95% range of a correlation were off by up to 2.6 SD in tables that passed the
check, by chance, when the weighted draws stopped at a worth of 200. They now aim for 800 (up to 2,000 species; often not reached with four
or five traits: 200 is still enough to pass), and a pass is taken back when later points fail it. On 38 new tables with four runs each the largest was 0.96 SD in those that passed.

The final sampler on 10 tables of every setting (1,920), against the run above on the same tables: slopes hold 95.6% (96.4%), correlations 93.2%
(93.4%), standard errors equal within 1%. Short chains ran in 0% of tables with two traits, 0.2% with three, 48% with four and 78% with five (before: 0%, 0%, 8%
and 61%). Mean time 1.0, 2.4, 5.8 and 11.2 s; 95% of the tables with 300 species took at most 33 s with five traits.

## Two traits: tree minus non-tree correlation, SD 2 (28 December 2026)

The runs above left one fault: with two traits and lambda 0.1 and 1, intervals of the total correlation held 85%. The draws took the tree and the
non-tree correlation as alike (difference of the Fisher z ~ N(0, 0.5^2)). With such lambda one trait says little about the tree part and the other
nothing about the rest, so this prior decided the answer. Rules were written before the runs (C1 to C4, D1 to D5).

Stage 1, two traits, 7,200 tables with each prior: 95% intervals of the total correlation.

| Draws | Percentiles | Fisher z, mean +/- 1.96 SD |
|:--|--:|--:|
| SD 0.5 (before) | 90.1% | 90.4% |
| SD 1 | 92.9% | |
| SD 2 | 93.9% | |
| SD 5 | 93.8% | |
| t, 1 df, scale 0.5 | 92.4% | |
| t, 3 df, scale 0.5 | 91.6% | |

So a Fisher z interval does not repair it, and the prior does. SD 2 had the best interval score.

Stage 2, 3 to 6 traits (4,800 tables, each with three priors), intervals of the total correlation:

| Traits | SD 0.5 or learned (now) | SD 2 | SD 5 |
|--:|--:|--:|--:|
| 3 | 94.7% | 95.2% | 95.0% |
| 4 | 92.2% | 92.8% | 92.7% |
| 5 | 90.6% | 90.9% | 90.6% |
| 6 | 88.8% | 89.6% | 89.6% |

SD 2 helps where the two correlations differ (related along the tree only: 91.5% against 86.4%) and harms where they agree (86.5% against 89.9%). Its interval score was
2.5% worse. It fails C1, so three and more traits keep what they had.

Confirmation, two traits, new tables (48 settings, 200 tables each, both priors on the same tables):

| | SD 0.5 | SD 2 |
|:--|--:|--:|
| Correlations hold, all | 89.9% | 93.3% |
| equal lambda, very unequal lambda | 96.1%, 83.7% | 94.8%, 91.9% |
| settings clearly below 92.5% | 20 | 3 |
| Interval score of the correlation | 0.515 | 0.520 |
| Slopes hold | 96.4% | 96.4% |
| Slopes that are not zero too small by | 1.2% | 0.8% |

A complete number and a yes/no, ordered, count or proportion trait with 30% gaps (16 settings, 200 tables, both priors): slopes the same within 1.3 points
of coverage and 0.003 of bias. On 480 tables with lambda 0.1 and 1 the intervals held 92%, against 82% before and 97% with the Markov chain (96 s against 0.8 s
per table).

The wider prior is for two traits of one column each. A zero-heavy count alone also has two columns but keeps SD 0.5. Not tested: two yes/no or ordered traits together. If both the
weighted draws and the short chains fail for a table with classes, the normal draws around the fit still have SD 0.5 with two columns (in 0 of 50 small tables).

Not solved: with five or six related traits and equal lambda the intervals hold 82% to 90% by kind of table. The prior of the total correlations, each centred at zero, is the likely cause (estimates are
too close to zero); not tested.
