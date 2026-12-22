# pigauto: Phylogenetic Imputation by Graph AUTO-encoder

pigauto fills gaps in a species trait table using a phylogenetic tree and,
where it can, the other traits you measured. It handles
[many trait types in one call](articles/mixed-types.html), including
measurements, counts, yes/no traits and categories.

You need a trait table and a tree with the same species names. The simplest
table has one row per species;
[repeated measurements](articles/common-pitfalls.html#repeated-observations-seeds-and-interval-widths)
also work. Install the package once with `install.packages("pigauto")`, or
[install a newer version from GitHub](https://github.com/itchyshin/pigauto#installation).

This example hides one bird's body mass (300.7 g) and fills it from its
relatives and its other traits:

```r
library(pigauto)

traits <- avonet300
rownames(traits) <- traits$Species_Key
traits$Species_Key <- NULL
traits["Nothoprocta_pentlandii", "Mass"] <- NA

result <- impute(traits, tree300, seed = 42)
completed_data(result)["Nothoprocta_pentlandii", "Mass"]
#> [1] 283.5175
```

`impute()` also prints its progress and a warning about another trait,
`Migration`. [Common pitfalls](articles/common-pitfalls.html) explains that
warning.

**[Get started with one missing bird body mass](articles/getting-started.html)**
explains each step, checks the inputs and draws the prediction interval.

## Choose the result you need

- For one filled value and its uncertainty, use the
  [prediction interval in Getting started](articles/getting-started.html#fill-the-missing-value).
  It is reliable only if the known values hidden for checking resemble the gaps
  you want to fill.
- For the range of plausible values,
  [look at a predictive distribution](articles/multiple-imputation.html#predict-one-missing-bird-body-mass)
  for one missing measurement.
- For a regression with missing traits, see
  [how to fit and pool completed tables](articles/multiple-imputation.html#impute).
  This is experimental, so read the validation limits there first.
- For a very large tree, try the
  [experimental Sparse Joint engine](articles/large-tree-imputation.html). It is
  a separate preview build. The standard package uses the engine we call Classic.

pigauto can also train a neural network and blend its predictions with those of
the phylogenetic model. It is off by default (`gnn = FALSE`). It helped in our tests
when species had repeated measurements and informative covariates, and made
predictions worse with one row per species. To decide for
your own data, see
[when the network is worth trying](articles/gnn-architecture.html#when-is-the-gnn-worth-trying).

pigauto is experimental. The [validation results](articles/validation-results.html)
show what we have tested and what did not work. If something looks wrong in your
own output, start with [Common pitfalls](articles/common-pitfalls.html).
