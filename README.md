# pigauto: Phylogenetic Imputation by Graph AUTO-encoder <img src="https://raw.githubusercontent.com/itchyshin/pigauto/main/man/figures/logo.png" align="right" height="139" alt="pigauto logo"/>

<!-- badges: start -->

[![R-CMD-check](https://github.com/itchyshin/pigauto/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/itchyshin/pigauto/actions/workflows/R-CMD-check.yaml)
[![Tests](https://img.shields.io/github/actions/workflow/status/itchyshin/pigauto/test-coverage.yaml?branch=main&label=tests&logo=github)](https://github.com/itchyshin/pigauto/actions/workflows/test-coverage.yaml)
[![Coverage](https://img.shields.io/codecov/c/github/itchyshin/pigauto?label=coverage&logo=codecov)](https://app.codecov.io/gh/itchyshin/pigauto)
[![pkgdown](https://github.com/itchyshin/pigauto/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/itchyshin/pigauto/actions/workflows/pkgdown.yaml)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

If you compare species, gaps in your trait table soon become a problem: leaving
out the incomplete species loses data, and it can bias a slope. pigauto fills
those gaps with predictions. You give it a table with missing values and a
phylogenetic tree of the same species, and it predicts each gap from the
species' relatives and, where it can, from the other traits you measured. You
get back the same table with the gaps filled, prediction intervals for most
numeric traits, and a check of how well hidden known values were predicted.

One call handles measurements, counts, yes/no traits, categories, ordered
states, proportions, counts with many zeros, and compositions (such as diet
fractions).

> **pigauto is experimental**, and we are still testing it. Use it to fill and
> explore trait tables, but read
> [what we have tested so far](https://itchyshin.github.io/pigauto/articles/validation-results.html)
> before you rely on an interval or a regression built on filled values.

## Installation

```r
install.packages("pigauto")
packageVersion("pigauto")
```

Compare the number that `packageVersion()` prints with this table:

| Your version | What works |
|---|---|
| 0.11.1 or later | The first example, under Start here |
| 0.12.0 or later | Everything on this page except what the next two rows add |
| 0.13.0 or later | Also yes/no traits stored as 0/1 numbers, partly observed compositions, `calibrate_probabilities` and `trait_signal()` |
| 0.13.0.9000 (development version) | Also the optional joint model for all traits (see `?impute`) and the other changes at the top of the [changelog](https://itchyshin.github.io/pigauto/news/index.html) |

If your number is too low, install from GitHub:

```r
# install.packages("pak") # once, if needed
pak::pak("itchyshin/pigauto@v0.13.0") # latest GitHub release
pak::pak("itchyshin/pigauto")         # or the development version
```

## Start here

The package comes with traits for 300 bird species (from AVONET) and a matching
tree. We hide the body mass of one bird, the Andean tinamou, and ask pigauto to
fill it (this takes a few seconds).

```r
library(pigauto)

# One row per species, with species names as row names
traits <- avonet300
rownames(traits) <- traits$Species_Key
traits$Species_Key <- NULL
tree   <- tree300

# Hide one known body mass (300.7 g)
bird <- "Nothoprocta_pentlandii"
traits[bird, "Mass"] <- NA

# Check that the names match and see what is missing
check_pigauto(traits, tree)

# Fill the gaps
result <- impute(traits, tree, seed = 42)
completed <- completed_data(result)
completed[bird, "Mass"]
#> [1] 285.5777

# A 95% prediction interval for that value, in grams
c(result$prediction$conformal_lower[bird, "Mass"],
  result$prediction$conformal_upper[bird, "Mass"])
#> [1]   63.23558 1289.69508
```

The numbers on this page came from version 0.13.0.
Other versions can give different ones.

pigauto predicts 286 g for a bird that weighs 301 g, using its wing, beak and leg
lengths and the masses of its relatives. The
[Getting started](https://itchyshin.github.io/pigauto/articles/getting-started.html) tutorial hides
the same value but gives pigauto body mass alone, so it cannot use this bird's other measurements
and predicts about 926 g. Is it always this close? One bird tells us
little, and the interval is far less reassuring than the point (it runs from 63 g to
about 1.3 kg).

To judge accuracy we need many hidden values. `impute()` already sets aside some
measured values while it fits, and then predicts them:

```r
scores <- evaluate(result$fit) # one row per trait and score
subset(scores, trait == "Mass" & method == "pigauto")
#>    method trait       type                metric     value n_test
#> 1 pigauto  Mass continuous                  rmse 0.1971356     40
#> 2 pigauto  Mass continuous             pearson_r 0.9832635     40
#> 3 pigauto  Mass continuous                   mae 0.1476908     40
#> 4 pigauto  Mass continuous conformal_coverage_95 1.0000000     40

pigauto_report(result$fit)     # the scores and plots as an HTML report
```

Across 40 hidden birds (`n_test`), predicted and measured body mass had a
correlation (`pearson_r`) of 0.98. The typical error (`rmse`) was 0.20 on the
scale the model uses (standardised log mass), which is a fifth of a standard
deviation and not 0.20 g. All 40 masses fell inside their 95% intervals
(`conformal_coverage_95`), but 40 birds give only a rough check.

The full table also has rows with the method `baseline`, which score the
phylogenetic model alone. Here they repeat the `pigauto` scores, because the
optional neural network is off. The report is saved as `pigauto_report.html` in
your working folder and opens in a browser.

R also warns that another trait, `Migration`, may be predicted as its commonest
class. This is because most of these birds are residents, so a model can be right
most of the time by always saying "resident". If migration matters
to you, check each class separately, as shown in
[Common pitfalls](https://itchyshin.github.io/pigauto/articles/common-pitfalls.html).

## Use your own data

Your table needs one species in each row, `NA` for each missing value, and the
same species names as the tree. If the missing cells in your CSV file are blank, read it with
`read_traits("traits.csv", na.strings = c("", "NA"))`, because a blank in a text
column otherwise counts as a class of its own and is not filled. `read_traits()` moves the
species column into the row names.

`read_tree()` reads Newick and NEXUS files. The tree needs branch lengths. Polytomies are
fine, and it does not have to be rooted (except for `cross_validate(holdout = "clade")` and
`trait_signal()`). If something is wrong, `check_pigauto()` tells you.

```r
traits <- read_traits("traits.csv", species_col = "species")
tree <- read_tree("tree.nwk")
check_pigauto(traits, tree)
result <- impute(traits, tree)
```

If your table is already in R and the species names sit in a column, move them
into the row names first. If you read the table with readr or readxl, run
`traits <- as.data.frame(traits)` before this step, because a tibble does not keep row names.
The bundled table needs this step too:

```r
traits <- avonet300
rownames(traits) <- traits$Species_Key
traits$Species_Key <- NULL
```

Or leave them there, and pass the name of the column as `species_col`. This works with
one row per species, and you need it when a species has several rows ([see below](#repeated-species-observations)). With several rows,
pigauto treats them as repeated measurements, and some functions stop.

### When data and tree species names do not match

pigauto matches names letter for letter, so `Parus major` in the table does not
match `Parus_major` in the tree. A species that is only in the table keeps its
row, but its gaps stay empty. Ask the check which names fall where:

```r
check <- check_pigauto(traits, tree)
check$species$matched$count    # species in both: their gaps can be filled
check$species$data_only$names  # only in the table: kept, but not filled
check$species$tree_only$names  # only in the tree: no row in the output
```

Correct the `data_only` names and run the check again
([prepR4pcm can help](https://itchyshin.github.io/pigauto/articles/species-names.html)).
To predict a species that
is only in the tree, add a row for it with `NA` in every trait:

```r
new <- c("Species_a", "Species_b")   # names as in the tree
traits[new, ] <- NA
```

You do not need rows for the other tips
([which species to include](https://itchyshin.github.io/pigauto/articles/large-tree-imputation.html#few-targets)).

## Tell pigauto what each trait is

pigauto guesses the type of a trait from its column class. You can see each guess
in `check$traits`, and you declare the type when the class is not enough.

| Your trait | Column in R | What you declare |
|---|---|---|
| Measurement, such as body mass | numeric | Nothing |
| Measurement stored as whole numbers | integer | `trait_types = c(body_length_mm = "continuous")` |
| Count, such as clutch size | integer | Nothing |
| Yes/no | logical, or a factor or text with two values (ordered or not) | Nothing |
| Yes/no stored as 0/1 | numeric or integer | `trait_types = c(migratory = "binary")` |
| Categories without an order | factor or text | Nothing |
| Ordered states | ordered factor with three or more levels | Nothing, or `ordinal_levels` for a text column |
| Proportion between 0 and 1 | numeric | `trait_types = c(habitat_cover = "proportion")` |
| Count where zero is a separate process | integer | `trait_types = c(parasite_load = "zi_count")` |
| Composition that sums to 1 | several numeric columns | `multi_proportion_groups` |

Measurements that are all positive are logged before fitting and converted back
afterwards. A filled value for such a trait estimates the median of the plausible values,
not their mean, which is larger. If yours are already logged, set `log_transform = FALSE`.
One zero or negative value switches the logging off for the whole trait. If only a few values
do so, the development version names their species.

### Ordered ecological states

You need to give the order yourself, because alphabetical order (CR, EN, LC, NT,
VU) would be wrong for threat status.

```r
result <- impute(traits, tree, ordinal_levels = list(
  threat_status = c("LC", "NT", "VU", "EN", "CR")))
```

`read_traits()`, `check_pigauto()` and `multi_impute()` take the same argument.
A misspelled level stops with an error, so no value is lost silently
(`check_pigauto()` lists the error in its report instead of stopping).

### Integer-valued continuous measurements and other declared types

Name every trait that needs a declaration in one vector. Without it, a column of
whole numbers from a CSV file (including 0/1) is read as a count, and a numeric
0/1 column already in R is read as a measurement.

```r
result <- impute(traits, tree, trait_types = c(
  body_length_mm = "continuous",
  migratory      = "binary",
  habitat_cover  = "proportion",
  parasite_load  = "zi_count"
))
```

### Compositions

Here you name the columns that together make one trait (each fully observed row
must sum to 1).

```r
result <- impute(traits, tree, multi_proportion_groups = list(
  diet = c("diet_insect", "diet_fruit", "diet_seed")))
```

If a row has some components and not others, the observed ones are kept and the
missing ones share the remainder. With the default settings, a composition stops most
other traits in the same call from informing each other, so fill compositions in a separate call
([how compositions affect other traits](https://itchyshin.github.io/pigauto/articles/mixed-types.html#compositions)).
The exception is a category without an order, which can still use the numeric, yes/no
and ordered traits. With `options(pigauto.mar_shift = TRUE)` the other traits keep informing
each other. The composition itself is always filled separately, from relatives and any covariates.

The [guide to trait types](https://itchyshin.github.io/pigauto/articles/mixed-types.html)
works through each type.

### Repeated species observations

If you have several measurements for a species, keep one measurement per row and
name the species column. Read the file with `read.csv()`, because
`read_traits()` needs unique species.

```r
traits_obs <- read.csv("traits_repeated.csv", stringsAsFactors = FALSE)
check_pigauto(traits_obs, tree, species_col = "species")
result <- impute(traits_obs, tree, species_col = "species")
```

By default the model works with one summary per species, so every gap for the
same trait in the same species gets the same value. Numeric `se` is `NA` for
these data, because a species summary cannot tell us the uncertainty of a single
record. Prediction intervals are still returned.

A bird recorded as migratory in 6 of 10 rows gets a less certain probability than
one recorded so in all 10. How certain depends on how often rows of one species
agree in your table.

If the rows differ in something you measured, such as test temperature, supply it
through `covariates`. By default they are at best averaged within species, and they are
left out when traits are modelled together. For predictions that differ among the rows of a
species, you have two choices:

- `gnn = TRUE` adds the network, which reads covariates row by row.
- `options(pigauto.mar_shift = TRUE)` switches on the
  [joint model for all traits](https://itchyshin.github.io/pigauto/reference/impute.html).
  It needs no network. It fits a straight line within species for each number (a
  measurement, count or proportion). Classes still get one prediction per species.

With the network, numeric `se` stays `NA` for repeated rows. The joint model without the
network gives an SE for each row, if enough species have several rows. See
[the repeated-measurements tutorial](https://itchyshin.github.io/pigauto/articles/repeated-measurements.html).

## Read the result

- **`completed_data(result)`** is your table with the gaps filled. Measured
  values and the order of your rows are unchanged. `result$imputed_mask` marks
  the cells that were missing, for species that are also in the tree.
- **`result$prediction`** holds the values below. Its rows follow the tree, not
  your table, so look a species up by name, as in the first example. For the order of your
  table, use `i <- match(seq_len(nrow(traits)), result$data$input_row_order)` and then
  `result$prediction$imputed[i, ]`, which gives `NA` for species that are not in the tree.
- **`result$prediction$conformal_lower` and `conformal_upper`** are the 95%
  prediction limits. You get them for measurements, counts, ordered states and
  proportions. For `zi_count` traits they describe the count when it is not
  zero, so read them with the probability that it is not zero. There are none
  for binary, categorical or compositional traits.
- **`result$prediction$se`** depends on the trait. For measurements, counts and
  proportions it is a model-based standard deviation. For binary and categorical
  traits it is an uncertainty score (0 means certain) and not a standard error,
  so use `result$prediction$probabilities` for those traits. For ordered
  states it is the standard deviation of the position of the state (1, 2, 3, ...).
  One of the older methods does not calculate it and gives 0 for a gap, which does not
  mean certain; the prediction limits are then the better guide.

### How far can you trust the 95%?

Not all the way. Across 82 simulated prediction scenarios, the limits held 91% to
92% of the hidden values on average, depending on the trait type. The lowest was 69.5%,
for one trait in a scenario with 100 species, whole groups missing and the strongest
phylogenetic signal
([prediction-interval results](https://itchyshin.github.io/pigauto/articles/validation-results.html#prediction-interval-results)).

The limits are *conformal* (i.e., pigauto hides some known values, predicts them,
and sets the width from its errors). This works only if those errors
represent errors at the predicted cells (the *exchangeability* condition), and gaps that fill a whole clade can break
it. In our tests on bird data with whole groups missing, the limits held 69% of the values of
continuous traits. With `impute(..., interval_method = "se")` they held 92%, which is better but
still below 95% (see `?fit_pigauto` for when you can use it).
pigauto also uses the same hidden values to choose between prediction methods, which
weakens the usual guarantee. If a trait has fewer than 19 hidden values to set its limits from,
95% is out of reach, and pigauto warns you. To check your own data, hide whole species or
clades with `cross_validate()`.

## Which function should I use?

| Your task | Function |
|---|---|
| Read trait and tree files | `read_traits()`, `read_tree()` |
| Check names, trait types and gaps before fitting | `check_pigauto()` |
| See where values are missing | `preprocess_traits()`, then `plot_missingness()` |
| Fill the gaps once, to report or explore values | `impute()`, then `completed_data()` |
| Score predictions of hidden known values | `evaluate(fit)`, or `pigauto_report(fit)` for an HTML report |
| Score predictions for whole species or clades | `preprocess_traits()`, then `cross_validate()` with `holdout = "species"` or `"clade"` |
| Make several completed tables for a regression | `multi_impute()`, then `with_imputations()` and `pool_mi()` |
| Allow for one incomplete continuous predictor in an `lm`, logistic `glm` or random-intercept `lmer` (experimental; it uses neither the tree nor the pigauto model, and assumes values are missing at random) | `multi_impute_analysis()` |

The [function reference](https://itchyshin.github.io/pigauto/reference/index.html)
lists everything else.

## Before you analyse filled values

A filled value is a prediction. If you fit a regression to one filled table as
if every value had been measured, your confidence intervals can be too narrow
and your estimates biased.

*Multiple imputation* deals with this by making several completed tables, each
with different plausible values. You fit the same model to each table, then
combine the estimates with Rubin's rules. With the default settings, only the tables that
`multi_impute()` makes from *posterior draws* may be combined this way. These are
values sampled from a Bayesian phylogenetic model, and they carry the
uncertainty in its parameters. `multi_impute(traits, tree, m = 20, draws_method = "posterior")`
makes them when

- every trait is continuous,
- there is one row per species, with species names as row names, and
- there are no covariates or compositions.

Otherwise it stops and tells you why. It stops on the bundled bird table, for
example, because that table has categories and ordered states. The
[multiple-imputation guide](https://itchyshin.github.io/pigauto/articles/multiple-imputation.html#impute)
runs the whole route on its four measurements (about ten minutes).

The optional joint model gives a second kind that may be combined, for the same tables. After
`options(pigauto.mar_shift = TRUE)`, `draws_method = "auto"` draws from it, and
`mi$draws_method` is `"joint"`. It is fitted by restricted maximum likelihood, and only its covariances are
drawn anew for each table. We tested its pooled slopes in two simulated settings only, and the
results below are not about it (see "Draws from one joint model" in `?multi_impute`).

Two other kinds of draw (`draws_method = "conformal"` and `"mc_dropout"`) are
only for looking at the spread of predictions. In simulations of a phylogenetic
regression, slopes pooled from conformal draws were pulled towards zero, and their 95% confidence
intervals contained the true slope in at most 17% of data sets.
`with_imputations()` refuses both kinds. Setting `n_imputations` in `impute()`
does not help either, because you still get one table.

How good are slopes pooled from posterior draws? It depends on the data. In October, none of eight settings met our criteria, but in four of them
[our test used the wrong regression](https://itchyshin.github.io/pigauto/articles/validation-results.html#why-the-controls-failed).
In December we ran a larger test, with the regression estimating Pagel's lambda (how closely
the traits follow the tree, from 0 to 1): 4,000 new datasets in each of six settings, with two
continuous traits (a predictor and an outcome) and 30% missing. Four settings, all with a lambda of 0.5, met our
three criteria, and their 95% intervals held the true slope in 94.3% to 95.4% of datasets. With a
lambda of 0.9 and 300 species the slope was 1.2% too small, which failed our limit on bias. With 1,000
species it was 0.3% too small, and the result was too close to call. This covers 300 to
1,000 species of simulated Brownian-type data only. It does not show that pooling works
elsewhere, and at a lambda of 1 pooled slopes are still slightly too small (see the
[results](https://itchyshin.github.io/pigauto/articles/validation-results.html#pooled-slope-december)).
This part of pigauto needs the most care. So treat a pooled estimate as exploratory, estimate
lambda in your regression (fixing it at 1 failed even with no values missing), and
check that the sampler converged
(`mi$posterior$converged`, where `mi` is what `multi_impute()` returns). Your
regression must also suit the imputation (e.g., a trait that was logged for imputation
should enter the regression as its log). All the conditions are in
[which imputations can be pooled](https://itchyshin.github.io/pigauto/articles/multiple-imputation.html#choose-a-route). If your regression is itself Bayesian (e.g., brms),
[stack its posterior draws](https://itchyshin.github.io/pigauto/articles/multiple-imputation.html#bayesian-models-concatenate-do-not-pool)
instead of using Rubin's rules.

## How pigauto works

1. Each trait is converted to numbers on a common scale. We call this the
   *latent* scale. Predictions are converted back to your units and labels at
   the end.
2. Some measured values are hidden, so that predictions can be checked against
   known answers.
3. A phylogenetic model predicts the gaps. It relies on *phylogenetic signal*,
   the tendency of close relatives to have similar trait values. When traits can
   be modelled together, a bird's wing length also informs its mass.
4. Intervals are set from the errors on the hidden values. The gaps in your table
   are then filled using all your data.

### Should you turn on the neural network?

Usually not at first. With `gnn = TRUE`, a graph neural network makes a second
prediction for each gap, and the hidden values then set its weight (the *gate*) for
each trait (the weight can be zero). The network is off by default because, with one
row per species and no covariates, it made predictions worse in all ten simulated and bird settings we
compared, by about 1% to 23%
([one row per species](https://itchyshin.github.io/pigauto/articles/validation-results.html#gnn-one-row-per-species)).
In our bird example it was also worse, in all five sets of 60 hidden masses
([comparison with and without the network](https://itchyshin.github.io/pigauto/articles/gnn-architecture.html#compare-the-baseline-with-the-gnn)),
and it takes longer.

The network did help in a different set of simulations, with repeated observations and
informative covariates. There, a separately fitted phylogenetic regression did better in one
of the two main scenarios, and the network made predictions very slightly worse
(by 0.2%) when the covariates carried no signal
([neural network results](https://itchyshin.github.io/pigauto/articles/validation-results.html#when-does-the-neural-component-add-predictive-value)).
To try it, run `torch::install_torch()` once, then compare both options on the
same hidden values. You do not need this step for the default model.

The page [How it works](https://itchyshin.github.io/pigauto/articles/how-it-works.html)
gives the equations for the phylogenetic model and the network.

## Advanced controls

Start with the defaults. If you need to change how the model is fitted, look at
these arguments first:

```r
result <- impute(
  traits, tree,
  predict_method = "exact",       # use the other traits for every prediction, if possible
  safety_floor = TRUE,            # allow the trait mean as a fallback
  conformal_split_val = TRUE,     # separate hidden values for weights and intervals
  calibrate_probabilities = TRUE  # rescale class probabilities
)
```

See `?impute`, `?fit_baseline` and `?fit_pigauto` for what each one costs.

## More help

The [overview](https://itchyshin.github.io/pigauto/articles/overview.html) shows which page answers your question.
The pages most people need are:

- [Getting started](https://itchyshin.github.io/pigauto/articles/getting-started.html):
  one missing value, step by step.
- [Check your own predictions](https://itchyshin.github.io/pigauto/articles/check-accuracy.html):
  how wrong the filled values may be in your data.
- [From a table with gaps to your Methods](https://itchyshin.github.io/pigauto/articles/table-to-methods.html):
  the whole route, from files to what to report.
- [Common pitfalls](https://itchyshin.github.io/pigauto/articles/common-pitfalls.html):
  when the output looks wrong.
- [Roadmap](https://itchyshin.github.io/pigauto/articles/roadmap.html):
  what works, what is experimental and what is not available.
- [Report a problem](https://github.com/itchyshin/pigauto/issues) on GitHub.

For a small script you can run from start to finish, open
`system.file("examples", "novice-workflow.R", package = "pigauto")`.

## Citation

Run `citation("pigauto")` in R for the current citation.

The bird traits come from AVONET (Tobias et al. 2022, *Ecology Letters*). The
bundled tree is one posterior sample from BirdTree (Jetz et al. 2012, *Nature*),
included for teaching. For a real analysis, choose your own tree, for example
from the [BirdTree downloads page](https://birdtree.org/downloads/), and cite
Jetz et al. (2012) and BirdTree.org.
