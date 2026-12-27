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
