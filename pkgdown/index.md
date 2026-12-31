# pigauto: Phylogenetic Imputation by Graph AUTO-encoder

Leaving out species with missing traits loses data, and it can bias a comparison.
pigauto fills those gaps with predictions, using a phylogenetic tree and, where
it can, the other traits you measured. It handles
[many trait types in one call](articles/mixed-types.html), including
measurements, counts, yes/no traits and categories.

You need a trait table and a tree with the same species names. The simplest
table has one row per species, but
[repeated measurements](articles/repeated-measurements.html)
also work. Install version 0.15.0 from GitHub with `pak::pak("itchyshin/pigauto@v0.15.0")`
([details](https://github.com/itchyshin/pigauto#installation)). CRAN still has the older 0.11.1.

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
#> [1] 311.6261
```

The prediction (312 g) is close to the measured mass, but one bird
cannot tell us how accurate pigauto is, and the 95% prediction interval is wide (from 131 g
to 740 g). `impute()` also prints its progress and gives two warnings: the relation of mass with another
trait is curved, and `Migration` has very uneven classes. [Common pitfalls](articles/common-pitfalls.html) explains the second.

**[Get started with one missing bird body mass](articles/getting-started.html)**
explains each step, checks the inputs and draws the prediction interval. It uses body mass
alone, so its prediction for the same bird is different (about 926 g).

## Where to go next

| What you want | Page |
|---|---|
| See everything pigauto can do, and choose a route | [Overview](articles/overview.html) |
| Know how wrong the filled values may be | [Check your own predictions](articles/check-accuracy.html) |
| Go from your own files to a Methods paragraph | [From a table with gaps to your Methods](articles/table-to-methods.html) |
| Fit a regression after filling gaps (experimental) | [Regression with filled traits](articles/multiple-imputation.html) |
| Decide which species to measure next | [What to measure next](articles/what-to-measure-next.html) |
| Fill gaps for thousands of species | [Large trees](articles/large-tree-imputation.html) |
| Find out what does and does not work | [Roadmap](articles/roadmap.html) |

pigauto can also train a neural network and blend its predictions with those of
the phylogenetic model (off by default, `gnn = FALSE`). It can learn a curve between
traits. In simulations with one row per species it cut the error by 21% to 58% when a trait
followed a strong curve in another trait or in a covariate, and gained nothing when relations were straight or
absent. To decide for your own data, see
[when the network is worth trying](articles/gnn-architecture.html#when-is-the-gnn-worth-trying).

If something looks wrong in your output, start with
[Common pitfalls](articles/common-pitfalls.html). pigauto is experimental, and the
[validation results](articles/validation-results.html) show what we have tested and
what did not work.
