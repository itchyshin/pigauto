# pigauto: Phylogenetic Imputation by Graph AUTO-encoder <img src="https://raw.githubusercontent.com/itchyshin/pigauto/main/man/figures/logo.png" align="right" height="139" alt="pigauto logo"/>

<!-- badges: start -->

[![R-CMD-check](https://github.com/itchyshin/pigauto/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/itchyshin/pigauto/actions/workflows/R-CMD-check.yaml)
[![Tests](https://img.shields.io/github/actions/workflow/status/itchyshin/pigauto/test-coverage.yaml?branch=main&label=tests&logo=github)](https://github.com/itchyshin/pigauto/actions/workflows/test-coverage.yaml)
[![Coverage](https://img.shields.io/codecov/c/github/itchyshin/pigauto?label=coverage&logo=codecov)](https://app.codecov.io/gh/itchyshin/pigauto)
[![pkgdown](https://github.com/itchyshin/pigauto/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/itchyshin/pigauto/actions/workflows/pkgdown.yaml)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

pigauto fills the gaps in a species trait table. You give it the table and a phylogenetic tree of the same
species. It predicts each gap from the species' relatives and, where it can, from the other traits you measured.
You get back the same table with the gaps filled, prediction intervals for most numeric traits, and a check of how
well hidden known values were predicted. One call handles measurements, counts, yes/no traits, categories,
ordered states, proportions, counts with many zeros, and compositions (such as diet fractions).

> **pigauto is experimental.** Read
> [what we have tested so far](https://itchyshin.github.io/pigauto/articles/validation-results.html)
> before you rely on an interval or a regression built on filled values.

## Installation

```r
# install.packages("pak") # once, if needed
pak::pak("itchyshin/pigauto@v0.15.1")
packageVersion("pigauto")
```

This page is about version 0.15.1, which is on GitHub. It contains C++ code, so R needs a C++ compiler to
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
#> [1] 311.6261

# A 95% prediction interval for that value, in grams
c(result$prediction$interval_lower[bird, "Mass"],
  result$prediction$interval_upper[bird, "Mass"])
#> [1] 131.1680 740.3543
```

pigauto predicts 312 g for a bird that weighs 301 g, using its wing, beak and leg lengths and the masses of its
relatives. The interval is much less reassuring than the point: it runs from 131 g to 740 g. The
[Getting started](https://itchyshin.github.io/pigauto/articles/getting-started.html) tutorial gives pigauto body
mass alone for the same bird, and predicts about 926 g.

To judge accuracy we need many hidden values. `impute()` already sets aside some
measured values while it fits, and then predicts them:

```r
scores <- evaluate(result$fit) # one row per trait and score
subset(scores, trait == "Mass" & method == "pigauto" &
         metric != "conformal_coverage_95")  # (an older kind of interval, not used by default)
#>    method trait       type                metric     value n_test
#> 1  pigauto  Mass continuous                  rmse 0.2721101     25
#> 2  pigauto  Mass continuous             pearson_r 0.9737145     25
#> 3  pigauto  Mass continuous                   mae 0.1893130     25
#> 30 pigauto  Mass continuous  interval_coverage_95 0.8800000     25

pigauto_report(result$fit)     # the scores and plots as an HTML report
```

Across 25 hidden birds (`n_test`), predicted and measured body mass had a
correlation (`pearson_r`) of 0.97. The typical error (`rmse`) was 0.27 on the
scale the model uses (standardised log mass), which is just over a quarter of a
standard deviation and not 0.27 g. The intervals that you get held 22 of the 25
masses (88%, `interval_coverage_95`), but 25 birds give only a rough check.

The report is saved as `pigauto_report.html` in your working folder. R warns that the relation between mass and
another trait is curved (see the limits in `?impute`), and that `Migration` may be predicted as its commonest
class ([why](https://itchyshin.github.io/pigauto/articles/common-pitfalls.html#my-ordinal-trait-predicted-100-majority-class)).

## Use your own data

Your table needs one species in each row, `NA` for each missing value, and the same species names as the tree.
`read_traits()` moves the species column into the row names. `read_tree()` reads Newick and NEXUS files. The tree
needs branch lengths, may have polytomies, and need not be rooted (except with `holdout = "clade"` in
`cross_validate()` and `compare_network()`).

```r
traits <- read_traits("traits.csv", species_col = "species")
tree <- read_tree("tree.nwk")
check_pigauto(traits, tree)
result <- impute(traits, tree)
```

If the missing cells in your CSV file are blank, read it with
`read_traits(read.csv("traits.csv", na.strings = c("", "NA")))`, because a blank in a text column otherwise counts
as a class of its own and is not filled. If your table is already in R with the species names in a column, move
them into the row names, or pass the column name as `species_col`. A tibble (from readr or readxl) does not keep
row names, so run `traits <- as.data.frame(traits)` first. The bundled table needs this step too:

```r
traits <- avonet300
rownames(traits) <- traits$Species_Key
traits$Species_Key <- NULL
tree <- tree300
```

### When data and tree species names do not match

pigauto matches names letter for letter, so `Parus major` does not match `Parus_major`. A species that is only in
the table keeps its row, but its gaps stay empty. Ask the check which names fall where:

```r
check <- check_pigauto(traits, tree)
check$species$matched$count    # species in both: their gaps can be filled
check$species$data_only$names  # only in the table: kept, but not filled
check$species$tree_only$names  # only in the tree: no row in the output
```

Correct the `data_only` names and run the check again
([prepR4pcm can help](https://itchyshin.github.io/pigauto/articles/species-names.html)). To predict a species that
is only in the tree, add a row for it with `NA` in every trait:

```r
new <- c("Species_a", "Species_b")   # names as in the tree
traits[new, ] <- NA
```

You do not need rows for the other tips
([which species to include](https://itchyshin.github.io/pigauto/articles/large-tree-imputation.html#few-targets)).

## Tell pigauto what each trait is

pigauto guesses the type of a trait from its column class. You can see each guess
in `check$traits`, and you declare the type when the class is not enough. The code from here on is a set of separate
templates: replace the column and file names with your own, and use only the ones you need.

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

Measurements that are all positive are logged before fitting and converted back afterwards, so a filled value
estimates the median of the plausible values ([details](https://itchyshin.github.io/pigauto/articles/mixed-types.html#other-cases-to-watch)).

### Ordered ecological states

Give the order yourself, because alphabetical order (CR, EN, LC, NT, VU) would be wrong for threat status.

```r
result <- impute(traits, tree, ordinal_levels = list(
  threat_status = c("LC", "NT", "VU", "EN", "CR")))
```

`read_traits()`, `check_pigauto()` and `multi_impute()` take the same argument. A misspelled level stops with an error, and
`check_pigauto()` lists it.

### Integer-valued continuous measurements and other declared types

Without a declaration, a column of whole numbers from a CSV file (including 0/1) is read as a count, and a numeric
0/1 column already in R is read as a measurement. Name every trait that needs a declaration in one vector.

```r
result <- impute(traits, tree, trait_types = c(
  body_length_mm = "continuous",
  migratory      = "binary",
  habitat_cover  = "proportion",
  parasite_load  = "zi_count"
))
```

### Compositions

Name the columns that together make one trait. Each fully observed row must sum to 1.

```r
result <- impute(traits, tree, multi_proportion_groups = list(
  diet = c("diet_insect", "diet_fruit", "diet_seed")))
```

The [guide to trait types](https://itchyshin.github.io/pigauto/articles/mixed-types.html) works through each type.

### Repeated species observations

Keep one measurement per row and name the species column. Read the file with `read.csv()`, because `read_traits()`
needs unique species.

```r
traits_obs <- read.csv("traits_repeated.csv", stringsAsFactors = FALSE)
check_pigauto(traits_obs, tree, species_col = "species")
result <- impute(traits_obs, tree, species_col = "species")
```

To use measurements that differ between rows (such as test temperature), give them as `covariates`. See
[repeated measurements](https://itchyshin.github.io/pigauto/articles/repeated-measurements.html).

## Read the result

- **`completed_data(result)`** is your table with the gaps filled. Measured values and the order of your rows are
  unchanged. `result$imputed_mask` marks the cells that were missing, for species that are also in the tree.
- **`result$prediction$interval_lower` and `interval_upper`** are the 95% prediction limits for measurements,
  counts, ordered states, proportions and the non-zero size of `zi_count` traits. There are none for binary,
  categorical or compositional traits, which have `result$prediction$probabilities` instead: class probabilities, or the
  predicted proportions of a composition. (`conformal_lower` and
  `conformal_upper` are old copies that will be removed in a later version.)
- **`result$prediction$se`** is a standard deviation for numeric traits. For binary and categorical traits it is an
  uncertainty score (0 means certain), not a standard error
  ([more](https://itchyshin.github.io/pigauto/articles/gnn-architecture.html#the-se-column)).
- The rows of `result$prediction` follow the tree, not your table, so look a species up by name. For the order of
  your table, use `i <- match(seq_len(nrow(traits)), result$data$input_row_order)` and then
  `result$prediction$imputed[i, ]`, which gives `NA` for species that are not in the tree.

### How far can you trust the 95%?

Not all the way. By default each gap gets its own interval, which is wider where less is measured near the gap
([a few cases](https://itchyshin.github.io/pigauto/articles/how-it-works.html#technical-details-conformal-calibration) get one width for all gaps of a trait). In
simulations with 100 species (120 to 200 tables per setting), 95% intervals for whole missing clades (a branch with
all its species) held 95% of the hidden values. For counts they can hold more, because their limits are whole
numbers. Because some clades vary more than others, intervals are widened in a clade whose measured species show it. With one clade twice as
variable, they held about 90% there in tables of 500 species, 84% with 150 and 79% with 60. A missing clade that had evolved 4 times as fast was covered about 70%
of the time. To check your own data, hide whole species or clades with `cross_validate()`
([how](https://itchyshin.github.io/pigauto/articles/check-accuracy.html)).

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

The [function reference](https://itchyshin.github.io/pigauto/reference/index.html)
lists everything else.

## Before you analyse filled values

A filled value is a prediction. A regression on one completed data set treats it as a measurement, so its
confidence intervals can be too narrow and its estimates biased. *Multiple imputation* makes several completed data
sets with `multi_impute()`, fits your model to each, and combines the estimates with Rubin's rules. This route is
experimental and was tested mainly in simulations. We recommend pooling only when every trait in the table is a
measurement, a count or a proportion. Read
[which imputations can be pooled](https://itchyshin.github.io/pigauto/articles/multiple-imputation.html#choose-a-route)
first.

## Advanced controls

Most users can keep the defaults. `gnn = TRUE` adds an optional neural network. Try it when a trait follows a
curve in another trait (`impute()` warns when it finds one) or in a covariate, or when covariates act together. It
needs `torch::install_torch()` once ([when it helps](https://itchyshin.github.io/pigauto/articles/gnn-architecture.html#when-is-the-gnn-worth-trying)).
See `?impute` before you change how the model is fitted. `trait_model = "older"`, and the settings that only the
older model has, are deprecated and will be removed in a later version. pigauto asks for at most 2 processor
threads by default ([to change that](https://itchyshin.github.io/pigauto/articles/processor-cores.html)).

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
- [How it works](https://itchyshin.github.io/pigauto/articles/how-it-works.html):
  the steps and the equations.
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
