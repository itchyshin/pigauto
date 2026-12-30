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
# install.packages("pak") # once, if needed
pak::pak("itchyshin/pigauto@v0.14.0")
packageVersion("pigauto")
```

This page is about version 0.14.0, which is on GitHub. It contains C++ code, so R needs a C++ compiler to
install it: Rtools on Windows, the Command Line Tools on a Mac (`xcode-select --install`). CRAN
(`install.packages("pigauto")`) still has version 0.11.1, which uses older methods and gives other numbers.
For the newest code, use `pak::pak("itchyshin/pigauto")`. What changed is in the
[changelog](https://itchyshin.github.io/pigauto/news/index.html).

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
#> [1] 311.4352

# A 95% prediction interval for that value, in grams
c(result$prediction$interval_lower[bird, "Mass"],
  result$prediction$interval_upper[bird, "Mass"])
#> [1] 141.9055 683.4959
```

pigauto fits one joint model to all traits and gives each gap its own interval. It predicts 311 g for a bird that weighs 301 g, using its wing, beak and leg
lengths and the masses of its relatives. The
[Getting started](https://itchyshin.github.io/pigauto/articles/getting-started.html) tutorial hides
the same value but gives pigauto body mass alone, so it cannot use this bird's other measurements
and predicts about 926 g. Is it always this close? One bird tells us
little, and the interval is far less reassuring than the point (it runs from 142 g to
683 g).

To judge accuracy we need many hidden values. `impute()` already sets aside some
measured values while it fits, and then predicts them:

```r
scores <- evaluate(result$fit) # one row per trait and score
subset(scores, trait == "Mass" & method == "pigauto")
#>    method trait       type                metric     value n_test
#> 1  pigauto  Mass continuous                  rmse 0.2801034     25
#> 2  pigauto  Mass continuous             pearson_r 0.9724227     25
#> 3  pigauto  Mass continuous                   mae 0.1945529     25
#> 4  pigauto  Mass continuous conformal_coverage_95 0.8000000     25
#> 30 pigauto  Mass continuous  interval_coverage_95 0.8800000     25

pigauto_report(result$fit)     # the scores and plots as an HTML report
```

Across 25 hidden birds (`n_test`), predicted and measured body mass had a
correlation (`pearson_r`) of 0.97. The typical error (`rmse`) was 0.28 on the
scale the model uses (standardised log mass), which is just over a quarter of a
standard deviation and not 0.28 g. The intervals that you get held 22 of the 25
masses (88%, `interval_coverage_95`), but 25 birds give only a rough check.
`conformal_coverage_95` is for the older rule, with one width for all gaps.

The full table also has rows with the method `baseline`, which score the
phylogenetic model alone. Here they repeat the `pigauto` scores, because the
optional neural network is off. The report is saved as `pigauto_report.html` in
your working folder and opens in a browser.

R warns that the relation between mass and another trait is curved (see the
limits in `?impute`). It also warns that another trait, `Migration`, may be predicted as its commonest
class. This is because most of these birds are residents, so a model can be right
most of the time by always saying "resident". If migration matters
to you, check each class separately, as shown in
[Common pitfalls](https://itchyshin.github.io/pigauto/articles/common-pitfalls.html).

## Use your own data

Your table needs one species in each row, `NA` for each missing value, and the
same species names as the tree. If the missing cells in your CSV file are blank, read it with
`read_traits(read.csv("traits.csv", na.strings = c("", "NA")))`, because a blank in a text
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
do so, a message names their species.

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
missing ones share the remainder.
The composition is part of the joint model, so its parts and the other traits inform each other.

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

pigauto estimates how much rows of one species scatter, and gives numeric traits a
standard error (`se`) for each row, if enough species have several rows. Each gap in a number or an
ordered state gets its own 95% prediction interval.

A bird recorded as migratory in 6 of 10 rows gets a less certain probability than
one recorded so in all 10. How certain depends on how often rows of one species
agree in your table. Yes/no, ordered, unordered-class and zero-heavy count traits
with several rows are part of the joint model too, in both `impute()` and `multi_impute()`, with or without
covariates.

If the rows differ in something you measured, such as test temperature, supply it
through `covariates`. The joint model then uses it within species, so gaps in one species can get different
predictions, also for classes. They can also differ when other traits measured in the same row differ. A class
that never differs within a species is filled with one value per species (if at least 20 species have two or
more measured rows of it). With `gnn = TRUE`, the model under the network still works with one value per species
for classes and zero-heavy counts. For a curved effect, add a squared column to the
covariates, or try the network (`gnn = TRUE`), which can learn the curve. Under the network, an ordered trait with
several rows has one interval width for all its gaps. A trait that the network helps to fill has
no numeric `se` when species have several rows, and one interval width for all its gaps.

If species respond differently, add `species_slopes = "year"` (with the name of your covariate), and each species
gets its own slope. `row_group = "study"` adds an effect of the study or observer. `multi_impute()` takes the same arguments and
makes completed data sets for a regression ([how to](https://itchyshin.github.io/pigauto/articles/repeated-measurements.html#species-slopes)).
These two arguments take numeric traits only. With several rows per species the model takes at most 24 columns
(an unordered trait takes one fewer than it has classes), or 12 columns with `species_slopes`.

In our timings, a table with 200 species, 600 rows and 3 traits
took 2 to 8 s with `impute()` and under 1 s to 3 s with `multi_impute()`, and one with 1,000 species 10 to 33 s and 2 to 11 s. More class traits
take longer.
See [the repeated-measurements tutorial](https://itchyshin.github.io/pigauto/articles/repeated-measurements.html).

## Read the result

- **`completed_data(result)`** is your table with the gaps filled. Measured
  values and the order of your rows are unchanged. `result$imputed_mask` marks
  the cells that were missing, for species that are also in the tree.
- **`result$prediction`** holds the values below. Its rows follow the tree, not
  your table, so look a species up by name, as in the first example. For the order of your
  table, use `i <- match(seq_len(nrow(traits)), result$data$input_row_order)` and then
  `result$prediction$imputed[i, ]`, which gives `NA` for species that are not in the tree.
- **`result$prediction$interval_lower` and `interval_upper`** are the 95%
  prediction limits (`conformal_lower` and `conformal_upper` hold the same numbers
  under the older names). You get them for measurements, counts, ordered states and
  proportions. For `zi_count` traits they describe the count when it is not
  zero, so read them with the probability that it is not zero. There are none
  for binary, categorical or compositional traits.
- **`result$prediction$se`** depends on the trait. For measurements, counts and
  proportions it is a model-based standard deviation. For binary and categorical
  traits it is an uncertainty score (0 means certain) and not a standard error,
  so use `result$prediction$probabilities` for those traits. For ordered
  states it is the standard deviation of the position of the state (1, 2, 3, ...).

### How far can you trust the 95%?

Not all the way. By default each gap gets its own interval: the filled value plus or minus
1.96 standard errors, made on the scale the model uses. It is wider where less is measured near
the gap. In simulations with 100 species (120 to 200 tables per setting), 95% intervals
for whole missing clades (a branch with all its species) held 95% of the hidden values, also for counts.

The width shows how much is known near a gap. It does not know that some clades vary more than
others: with one clade twice as variable, the intervals held 75% there and 98% elsewhere. A
missing clade that had evolved 4 times as fast was covered about 70% of the time.

This holds with several rows per species too, also for counts, proportions, ordered states and
zero-heavy counts. In a few cases, pigauto uses one width for all gaps of a trait (a *conformal* interval);
`?impute` lists them.

To check your own data, hide whole species or clades with `cross_validate()`.

## Which function should I use?

| Your task | Function |
|---|---|
| Read trait and tree files | `read_traits()`, `read_tree()` |
| Check names, trait types and gaps before fitting | `check_pigauto()` |
| See where values are missing | `preprocess_traits()`, then `plot_missingness()` |
| Fill the gaps once, to report or explore values | `impute()`, then `completed_data()` |
| Score predictions of hidden known values | `evaluate(fit)`, or `pigauto_report(fit)` for an HTML report |
| Score predictions for whole species or clades | `preprocess_traits()`, then `cross_validate()` with `holdout = "species"` or `"clade"` |
| Make several completed data sets for a regression | `multi_impute()`, then `with_imputations()` and `pool_mi()` |
| Allow for one incomplete continuous predictor in an `lm`, logistic `glm` or random-intercept `lmer` (experimental; it uses neither the tree nor the pigauto model, and assumes values are missing at random) | `multi_impute_analysis()` |

The [function reference](https://itchyshin.github.io/pigauto/reference/index.html)
lists everything else.

## Before you analyse filled values

A filled value is a prediction. If you fit a regression to one filled data set as
if every value had been measured, your confidence intervals can be too narrow
and your estimates biased.

*Multiple imputation* deals with this by making several completed data sets, each
with different plausible values. You fit the same model to each data set, then
combine the estimates with Rubin's rules. The completed data sets that
`multi_impute(traits, tree, m = 20)` makes by default may be combined this way. They are drawn from
the joint model that `impute()` uses, with new covariances for each data set. It takes every trait type,
compositions included, but we recommend pooling only when every trait in the table is a measurement, a count or a proportion
([why](https://itchyshin.github.io/pigauto/articles/multiple-imputation.html#the-short-answer)). With one row per species, give species names as row names. `multi_impute()` also takes
[covariates](https://itchyshin.github.io/pigauto/articles/covariates.html). With several rows per species, it uses a [joint model for rows](https://itchyshin.github.io/pigauto/articles/repeated-measurements.html#filled-tables), which takes every trait type too. When it cannot make them, it stops and tells you why.

In our simulations, slopes on a filled category or zero-heavy count came out too close to zero, and so did
slopes on a filled yes/no or ordered trait that followed the tree closely. When such a trait has gaps,
`multi_impute()` says so. The
[multiple-imputation guide](https://itchyshin.github.io/pigauto/articles/multiple-imputation.html#impute)
runs the whole route on its four measurements.

Two other kinds of draw (`draws_method = "conformal"` and `"mc_dropout"`) are
only for looking at the spread of predictions. In simulations of a phylogenetic
regression, slopes pooled from conformal draws were pulled towards zero, and their 95% confidence
intervals contained the true slope in at most 17% of data sets.
`with_imputations()` refuses both kinds. Setting `n_imputations` in `impute()`
does not help either, because you still get one table.

The default completed data sets have been tested mainly in simulations
([results](https://itchyshin.github.io/pigauto/articles/validation-results.html#present-default)),
so treat a pooled estimate as exploratory. Your
regression must also suit the imputation (e.g., a trait that was logged for imputation
should enter the regression as its log). All the conditions are in
[which imputations can be pooled](https://itchyshin.github.io/pigauto/articles/multiple-imputation.html#choose-a-route). If your regression is itself Bayesian (e.g., brms),
[stack its posterior draws](https://itchyshin.github.io/pigauto/articles/multiple-imputation.html#bayesian-models-concatenate-do-not-pool)
instead of using Rubin's rules.

`multi_impute(..., draws_method = "posterior")` takes its draws from a long Markov chain instead. It is slower and takes
continuous traits only, with one row per species and no covariates. For new work, leave `draws_method` at its
default ([results for both](https://itchyshin.github.io/pigauto/articles/validation-results.html#pooled-slope-december)).

## How pigauto works

1. Each trait is converted to numbers on a common scale. We call this the
   *latent* scale. Predictions are converted back to your units and labels at
   the end.
2. Some measured values are hidden, so that predictions can be checked against
   known answers.
3. One joint model of all your traits predicts the gaps. It relies on *phylogenetic signal*,
   the tendency of close relatives to have similar trait values, and on the links
   between traits, so a bird's wing length also informs its mass.
4. The gaps in your table are then filled using all your data. A gap in a number usually gets
   a 95% interval, from its own standard error where it has one, and a gap in a class gets the
   probability of each class.

### Should you turn on the neural network?

Try it when one trait follows a curve in another (`impute()` warns when it finds one), and leave it
off otherwise. With `gnn = TRUE`, a graph neural network makes a second
prediction for each gap, and the hidden values then set its weight (the *gate*) for
each trait. The weight can be zero, and with one row per species the fills are then the same as without the network.

The default model draws straight lines between traits, and the network can learn a curve. In simulations with one
row per species (200 tables per setting, 100 to 1,000 species), it cut the error by 21% to 48% when one trait
depended strongly on the square of the other. When relations were straight or absent, and for our bird data, it gained nothing
(the error changed by at most 0.3% on average) and took about 40 to 80 seconds, against 1 to 15 without it
([results and limits](https://itchyshin.github.io/pigauto/articles/gnn-architecture.html#new-network-results)).
We have not tested it with more than 1,000 species, and these simulations had no repeated rows or covariates.

To try the network, run `torch::install_torch()` once, then compare both options on the
same hidden values. You do not need this step for the default model.

The page [How it works](https://itchyshin.github.io/pigauto/articles/how-it-works.html)
gives the equations for the phylogenetic model and the network.

## Advanced controls

Start with the defaults. If you need to change how the model is fitted, look at
these arguments first:

```r
result <- impute(
  traits, tree,
  safety_floor = TRUE,            # allow the trait mean as a fallback
  calibrate_probabilities = TRUE  # rescale class probabilities
)
```

See `?impute`, `?fit_baseline` and `?fit_pigauto` for what each one costs.

`trait_model = "older"`, and the settings that only the older model has, are deprecated
and will be removed in the next version, so leave them out. To repeat an old analysis, see `trait_model` in `?impute`.

pigauto asks for at most 2 processor threads by default. To change that, or to run several analyses on a
shared server, see
[Processor cores and memory](https://itchyshin.github.io/pigauto/articles/processor-cores.html).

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
