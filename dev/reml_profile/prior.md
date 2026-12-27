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
The prior of the difference between the tree and the non-tree correlation is unchanged. In the study of the
cause this gave 93% to 96%. One and two traits had this prior already. `impute()` is unchanged.

Traits with classes that fall back to a normal distribution around the fit get the same prior by one Newton step
per draw component, as the fit does. In the same place the scale of a threshold trait, which the model does not have,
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
