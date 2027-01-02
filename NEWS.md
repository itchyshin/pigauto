# pigauto 0.15.1.9000

- `impute()` is faster with many species: the sums over relatives behind the wider intervals are now computed in C++. With four traits of birds, no network and one core, the whole call took 1.84 s instead of 2.34 s for 3,000 species and 1.09 s instead of 1.20 s for 1,200. Filled values and standard errors do not change beyond rounding.
- Intervals are wider where a group of relatives varies more than the rest of the tree. `impute()` already hides measured values to see how large its errors are; it now also looks at where in the tree they
  are large. In the bundled data on 9,993 birds, intervals for the body mass of gulls and auks held 87% of hidden values and now hold 95%
  ([#422](https://github.com/itchyshin/pigauto/issues/422)). Filled values do not change.
- `trait_signal()` now works for all trait types and gives the same measure for each: lambda, from 0 to 1. For yes/no and ordered traits it is the lambda of the unseen trait behind the classes. A factor without an
  order gets one lambda per class. Yes/no traits had another measure before, alpha, which could not be compared with lambda; `classes = "alpha"` still gives it
  ([#419](https://github.com/itchyshin/pigauto/issues/419)).
- Ordered traits with three or more classes, one row per species: the cut points between the classes are now estimated from the data, as in the threshold model
  ([Hadfield & Nakagawa 2010](https://doi.org/10.1111/j.1420-9101.2009.01915.x); [Mizuno et al. 2025](https://doi.org/10.1093/jeb/voaf116)). Before, they came from how common each class is, as if species were unrelated. They were
  too far apart, and lambda was too low: 0.59 on average for a true 0.7 in simulated tables, now 0.65. Filled classes are right a little more often. For migration in 9,993 birds it is 83.0% of hidden
  values, from 82.5%. Tables with several rows per species already worked this way.
- New page [How much phylogenetic signal do your traits have?](https://itchyshin.github.io/pigauto/articles/phylogenetic-signal.html).

# pigauto 0.15.1

- New `compare_network()` hides some of the values you measured, fills them with and without the neural network, and advises for each trait
  whether to use it. It can hide single values, whole species or groups of relatives.
  The last two hide all traits of a species. If only some traits have gaps, they can miss a real gain. The help page and the new page below say what to use then.
- New page [Use the neural network on your own data](https://itchyshin.github.io/pigauto/articles/use-the-network.html). It shows how to decide, with an example where the network helps and
  eight tables of real species: there it lowered the error clearly for 2 of 37 traits and made none clearly worse.
- `cross_validate()` has a new argument `row_group`, with one label per row. It hides all rows of a group together, such as those of one research group,
  and gives the error and interval coverage of each group in `by_group`
  ([#418](https://github.com/itchyshin/pigauto/issues/418)).
- `check_pigauto()` and `impute()` now warn when a text column holds mostly numbers, such as a body mass with one `"n/a"` or `"1,200"`. pigauto took each number for a class
  before, and the check said `ready`. `multi_impute()` stops with the same message. If your classes are number codes, ten or more of them, declare the trait in `trait_types`.
- Several rows per species: the fill of a gap no longer depends on how the levels of a factor covariate are named. It did when no row with that level had a measured value of the trait.
  In simulated tables with a factor of four levels the fills changed by at most 0.03 standard deviations of the trait. Where a level had no measured value of the trait, the intervals had been about half as wide as
  they should be. With one row per species, number covariates or factors with two levels nothing changes.
- Several rows per species: the weak prior on the effects of covariates on a composition now follows the spread of the composition. It was too weak for a composition that varies little and too
  strong for one that varies a lot.
- With `gnn = TRUE`, the warning about fills beyond the measured data now says which intervals were widened. It never did. The warning that a simpler model was fitted to the species means now says correctly
  what still differs between rows.
- The page [How it works](https://itchyshin.github.io/pigauto/articles/how-it-works.html) was checked line by line against the code and corrected. It now says when the search uses AI-REML, and that `impute()` widens
  standard errors where its errors on hidden values are larger than expected. The equations of the older model are in the
  [0.14.0 source of the page](https://github.com/itchyshin/pigauto/blob/v0.14.0/vignettes/articles/how-it-works.Rmd).
- "Common pitfalls" has a new section on zeros that mean "does not apply", such as the wood density of a herb.
- `trait_signal()` takes the same trees as `impute()`: branches of length zero, trees without a root and trees with a branch below the root no longer stop it, and species that are not on the
  tree are left out with a message ([#419](https://github.com/itchyshin/pigauto/issues/419)).
- `impute()` no longer warns about a curved relation between traits when none of the species with a gap has another trait measured, because the curve then says little about
  the filled values. With one row per species, `multi_impute()` now does warn about curves, because a regression uses the relation itself; it never did before.
  In simulated tables the slope of a squared term came out about a quarter too small. The page on regression shows what to do about it. Suggested in [#387](https://github.com/itchyshin/pigauto/issues/387).
- `cross_validate()` stops when `seeds` is empty, uses a repeated seed once with a warning, and warns when some folds hold no value of a trait. Before, a repeated seed counted the same folds twice.
- Clearer messages for a column without a name, for a yes/no trait coded 1 and 2, and for a table whose only gaps are in species that are not on the tree.
- The old functions and settings that 0.15.0 announced as going in the next version all still work. Their messages now say that they go in a later version.
- `completed_data()` says what to use for a result of `multi_impute()`, and the note about a thread limit gives the full option to set.

# pigauto 0.15.0

## The neural network chooses its columns

- With `gnn = TRUE` and one row per species, each trait now has a small network of its own. It reads only the columns that help to explain what
  the default model missed. Before, one network read every column, and useless columns took its gain away.
- pigauto tests each column alone, then two or three together, and then each again once the strongest are accounted for. So it finds columns that
  matter only together, such as rain that helps only where it is warm, or a curve that differs between groups. If none stands out, all are read when there
  are at most eight.
- It also tests whether a related trait matters by where it is missing. There the default model cannot use that trait, so the network has more to correct.
- We compared it with the network of 0.14.0 on 27 kinds of new simulated tables. With 300 species the error was clearly lower in 24 kinds (by 4% to 32%) and 1% higher in one.
  Two kinds of table went the other way elsewhere: 13% higher with 100 species when a trait depends on differences between covariates, and 2% to 3% higher with 1,000 species when many
  traits each say a little about one hidden cause.
- Fits take longer in tables with many traits: up to about three times as long as with the old network for 1,000 species.
- `fit$model_config$net_reads` shows which columns each network reads. With several rows per species nothing changed.

## `check_pigauto()` prints more

- The printed check now shows the type of each trait, says what was checked, and names up to five species with several rows (and how many more there are).

## The neural network is about ten times as fast for small tables

- With `gnn = TRUE`, all networks of a fit are now trained together in one compiled torch function. On one processor core, 300 species with two
  traits took 3 seconds in place of about 30 to 45, and 100 species with five rows each 11 seconds in place of almost 2 minutes. Large trees gain most from an NVIDIA graphics
  card: 10,000 species took 1 to 3 minutes on one core and 8 seconds on the card.
- The compiled code does not change the accuracy. We filled 3,660 simulated tables with the R code and with the compiled code, before we gave each trait a network
  of its own, and the error was on average the same to within 0.1%. The random numbers are drawn in another way, so with the same `seed` the filled values differ from those of 0.14.0
  where the network has weight.
- If the compiled code does not run on a computer, pigauto trains in R as before and says so with `verbose = TRUE`.

## `suggest_next_observation()` uses the fitted model

- The scores now come from the joint model that filled the gaps: the tree signal of each trait, the links between traits,
  the covariates, and what classes tell. Before, they took one trait at a time with full tree signal. A number now counts for the gaps of
  related numeric traits too, and all numeric traits count in units of their own variance.
- In 200 simulated tables with three related traits and scattered gaps, ten values picked one at a time removed 15% of the squared error in the gaps, against 8% with
  the old scores and 7% for ten chosen by chance. With unrelated traits the gain over the old scores was small. For diet in the bird table with whole
  groups missing, ten picked birds gave 71% right classes, against 68% for ten birds chosen by chance and 64% with the old scores. For
  lifestyle in the same setting the old and new scores were alike (71% and 70%).
- With `by = "species"`, the total is for measuring all missing numbers of a species together, which is less than the sum of the
  single scores.
- It no longer needs a table of all pairs of species, so it works for more than 30,000 species when all traits are in the joint model. Results of the older model
  (`trait_model = "older"`) and of `row_group` or `species_slopes` keep the old scores, and a message names any other trait that does.

## `multi_impute_trees()` can fit several trees side by side

- With `threads` above 1, `multi_impute_trees()` (with its default draws) now fits several trees at once, each in its
  own forked R process. It used to run one tree after the other. In one run each on a busy Linux server,
  50 trees of 300 birds took 465 seconds with 1 thread, 120 with 4 and 63 with 8. 20 trees of 2,000 species with
  4 mixed traits took 273, 74 and 42 seconds. Peak memory rose from about 0.25 to 0.8 and 1.5 GB for the birds,
  and from 0.4 to 1.3 and 2.2 GB for the larger table.
- With the same `seed`, the results are the same as with 1 thread, apart from the recorded run times. With
  `seed = NULL` they are not, because one seed for the trees is then drawn from the current random-number stream.
- Each process holds its own fit, so memory grows with the number of processes. If you kill the main R process from outside (not with
  Ctrl-C), stop the processes of the trees too.
- Without `threads` (and without `options(pigauto.threads = )`), and on Windows, in RStudio, with Apple's matrix
  library or once torch is loaded, the trees run one after the other as before.

## Old parts that will go in the next version

Everything below still works and gives the same results (but `plot_history_gg()` needs a fit with `network = "legacy"`, because the default
network records no validation loss). A function or setting that you use now says once per session
that it is deprecated, and what to use. Nothing warns unless you use it. The old result names at the end give no message.

| Old | Use instead |
|:--|:--|
| `plot_history_gg()` | `plot(fit, type = "history")` |
| `mask_missing()` | `!is.na(X)` |
| `simulate_non_bm()`, `simulate_benchmark()` | `cross_validate()` on your own data, with `gnn = TRUE` and `FALSE`. It does not simulate data; `ape::rTraitCont()` does |
| `compare_methods()` | `cross_validate()`, with `gnn = TRUE` and `FALSE` |
| `multi_impute_analysis()` | `multi_impute()`, which needs a tree. Without a tree, use a package such as `smcfcs` or `jomo` |
| `build_phylo_graph()` | nothing: `fit_pigauto()` builds what it needs (there is no replacement for its `cache_path`) |
| `draws_method = "mc_dropout"` | the default draws; for a prediction on each tree, `impute()` on each tree |
| `draws_method = "conformal"` | the default draws |
| `gnn`, `epochs`, `missing_frac`, `share_gnn`, `reference_tree` in `multi_impute()` and `multi_impute_trees()` | leave them out (only the two draw methods above use them) |
| `n_imputations` above 1, `pool_method` | `multi_impute()` |
| `match_observed`, `pmm_K` | leave them out |
| `safety_floor = TRUE`, `phylo_signal_gate = TRUE`, `phylo_signal_threshold`, `phylo_signal_method` | leave them out |
| `trait_model = "older"` and the settings that select the older model | the default |
| `network = "legacy"` and the settings that only it uses | the default network |
| `em_tol`, `em_offdiag` without `em_iterations` | leave them out |
| `interval_method = "conformal"`, `conformal_split_val`, `conformal_method` | leave them out |
| `model = "OU"` | leave `model` out |
| `conformal_lower`, `conformal_upper` in results | `interval_lower`, `interval_upper` |
| `conformal_coverage` from `cross_validate()` | `interval_coverage` |

## Easier to find your way

- The function list on the website is grouped by what you want to do, in the order you do it. Old functions have their
  own group at the end.
- Help pages and articles say "completed data set" for a filled copy of your table that `multi_impute()` makes.
- [Phylogenetic models for completed data sets](https://itchyshin.github.io/pigauto/articles/downstream-models.html) now fits one regression with the tree in nlme,
  glmmTMB, drmTMB, phylolm and MCMCglmm, and several traits at once in gllvmTMB. It used to show models without the tree.
- The help pages of the five main functions and the README are about a third shorter.
- The pages on species names and processor cores now end with a next step. Results from earlier versions and notes
  on deprecated routes are in an "Older versions" section near the end of their page.

## One changed default: `trait_signal()`

- `trait_signal()` now has `log_transform = TRUE`, as `impute()` does. A trait whose measured values are all positive is
  logged, and other numeric traits are not. Before, the default was `FALSE`, so estimates for positive traits can differ.
  Set `log_transform = FALSE` for the old result. If you write `TRUE` yourself, every numeric trait must be positive.

## `multi_impute()` can use more cores

- With `threads` above 1, `multi_impute()` now runs several short chains side by side for tables of more than 100 species with yes/no,
  ordered, unordered or zero-heavy traits. In our timings on a busy Linux server (50 data sets, 300 to 100,000 species),
  4 threads were about 1.6 to 2.9 times as fast as 0.14.0, and 8 gave little more than 4. The first fit still runs on one
  core, and so do the chains of tables with more than 16 model columns (an unordered trait with K classes takes K - 1).
  `impute()` is unchanged. The two tables of 50,000 species and 11 mixed traits below, which took 36 and 67 minutes with 0.14.0,
  took 12 and 32 minutes with 4 threads. A third, harder one took 131 minutes; on one core it was not finished after 3 hours, when we stopped it.
- For a seed, the number of threads no longer changes the data sets of the default draws. `multi_impute()` now keeps the matrix library on one thread, because
  its rounding with more threads could grow into different draws (at 5,000 species with mixed traits it did). This cost no time in our tests:
  the gain comes from the chains. We compared 1 and 4 threads on seven kinds of table, on Linux.
- Tables with yes/no traits or classes give slightly different data sets from 0.14.0 at the same seed, because points computed side by side start
  from other earlier values. Tables with numbers only give the same draws.

## Clearer figures

- `plot(prediction, type = "intervals")` and `plot_uncertainty()` draw one bar for the interval of each filled species.
  They used to join the intervals of neighbours in one shaded area, which seemed to give measured species an interval.
- These plots and the scatter plot use a log axis when all values are above 0 and the largest is more than 50 times the
  smallest. Before, a few large species pushed all others onto a flat line.
- `plot(result)` says why it is empty when no neural network was trained, or when the network improved no trait.
- `plot_history_gg()` (deprecated) stops with a message for the default network, which records no validation loss, in place
  of an empty plot. `plot(fit, type = "history")` shows the training loss.
- With `gnn = TRUE`, the plots drew the network's own guess, and an interval, also for measured values. For the result of `impute()`, the scatter plot
  and its correlation now use the filled values alone, and the interval plots draw no interval at a measured value.
- Keys no longer cover bars or lines, the colours of up to five classes can be told apart with red-green colour blindness, and
  comparison plots say whether lower or higher is better.

## A data set for trying the neural network

- `growth_sim` is a simulated table with four covariates, a peak and an interaction, where `gnn = TRUE` fills gaps
  better than the default. The article "The neural network: should you turn it on?" works through it.
- We tested the network of 0.14.0 on 7,780 new simulated tables: strong and weak curves of several shapes, one or five covariates, several rows per species, and up to
  10,000 species. It cut the error by 21% to 58% where the relation was a strong curve or an interaction, and changed nothing where it was
  straight. With 300 species, a curve that made up 10% of the variation cut it by 12%. Adding the right squares or products to `covariates` was better still, when they described the effect exactly. Averaging five networks (`gnn_fits = 5`) gained at most 3%.

## Settings that do nothing now say so

- With `gnn = TRUE`, settings that only the older network uses, such as `refine_steps` or `patience`, had no effect and no
  message. They now give one warning in a session (except `k_eigen`). So do `em_tol` and `em_offdiag` of `impute()` without `em_iterations`, and
  `model = "OU"` of `fit_baseline()`, which has always fitted Brownian motion.
- A name in `predict_route` that is no trait of the table is now ignored, as the help page says. It used to select the
  older model.
- The help pages now say for each argument when it has an effect and whether it is deprecated.

# pigauto 0.14.0

## One model for `impute()` and `multi_impute()`, and faster

- `impute()` and `multi_impute()` now use the same model for every table: one row or several rows per species, with or
  without covariates. (With one row per species, the draws of `multi_impute()` use somewhat different priors on the correlations; see the article "How it works".) Before, some tables with several rows or covariates were filled by
  different models in the two functions.
- The REML search uses average information (AI-REML; Gilmour, Thompson and Cullis 1995) for several rows per
  species. With 5 or 8 traits the search is several times faster than before.
- The completed data sets come from draws around the REML fit, and no longer from long Markov chains. With
  numbers only, or 100 species or fewer (one row for each), each draw is moved by a few exact steps of its own. With classes and more species four short
  chains take such steps. On one core, 50 data sets of 50,000 species and 11 mixed traits took 36 minutes, and a harder table of that
  size 67 minutes (`impute()`: 6 and 16 minutes). With numbers only, 50 data sets take little longer than one fit. When the draws cannot be made, weighted draws, Markov chains or a normal distribution around
  the fit take their place, with a message or a warning.
- New argument `profile_precision` of `multi_impute()` and `multi_impute_trees()`. `"default"` takes as many points of the likelihood as
  accurate draws need. `"fast"` takes a normal distribution around the fit in place of the short chains, for a first look at a table with classes. In 16 tables each
  of 150, 400 and 1,000 species with 11 traits its pooled standard errors were 7%, 5% and 2% smaller than those of the default on average, with 3,000 and 10,000 species 2% and 11% larger, and a pooled slope was typically 0.2
  standard errors from that of the default (two runs of the default: 0.1). It takes about a quarter of the time.
- An unordered trait with K classes now takes K - 1 columns of the joint model, not K, in both functions and with one or
  several rows per species (Hadfield and Nakagawa 2010). Each species has exactly one class in this model, so the
  probabilities need no rescaling. In about 700 simulated tables the fills were as accurate as before, the
  probabilities closer to the share of correct fills in most settings, and the time up to half. Fills of tables with
  an unordered trait change a little.
- With several rows per species, `fit_pigauto()`, `fit_baseline()` and `cross_validate()` now use the model of `impute()`. They
  used a simpler one.
- More covariates add little time to these draws in tables with several rows per species.
- `multi_impute()` now makes 50 completed data sets by default, not 100, as `multi_impute_analysis()` and
  `multi_impute_trees()` do (Nakagawa and de Villemereuil 2019 recommend at least 50 for trees). Set `m` for more.
- The draws use the number of cores in `threads` (at most 2 unless you ask for more). The results are
  the same for any number.

- Fits with yes/no, ordered or unordered traits are faster again, with the same results to the last digit: 11 mixed traits of a
  harder table took 30% to 45% less time in `impute()` (5,000 to 50,000 species).

## Progress

- `multi_impute_trees()` shows a bar with the number of trees done and the time left. `multi_impute()` names its steps, says when
  a fit will be long, and shows such a bar for the draws of the covariances (the longest step for tables with classes) and of the data sets. In a log or a report the bar is a few lines.
  While the model is
  fitted, where nobody knows how many steps are left, `impute()` and `multi_impute()` show the time so far. `verbose = FALSE` turns all this off.

## Fixes from a review of all main functions

- With several rows per species and a class trait in the table, a trait with one value per species is now copied to the other
  rows of the species also when only one or two species have it. Before, those gaps got the mean.
- `impute()` fills the gaps of a measured species with its own value for such a trait, not with a value next to it.
- Values set aside for checks, in `fit_baseline(splits = )` and `cross_validate()`, no longer have any say in the axes of a composition or in the fill of a
  trait with fewer than 3 other values.
- A proportion that is 0 (or 1) in all measured rows is filled with 0 (or 1), not 0.001 (or 0.999).
- `multi_impute_trees()`: `$pooled_point` gives a class stored as 0/1 its most frequent class, not a fraction. A warning names species that
  are not in every tree, because `pool_mi()` would then pool fits to different species.
- With `scale = FALSE` and very small units, rows that differ are no longer taken for one value per species.
- On a star tree, tables with several rows per species give `NA` for lambda, as those with one row do: the data cannot tell it.
- `suggest_next_observation()`: species whose relatives are all far away no longer look certain, and a composition whose last part
  follows from the others is not counted.
- Accuracy with tied class probabilities is counted for the class that is filled.
- `read_traits()` keeps all levels of a factor. `pull_gbif_centroids()` is right for species on both sides of the date line.
- Clear messages in place of internal errors or silence: branch lengths that are missing or negative, a table without rows, an ordered trait without
  any value, covariates whose row names match nothing, a driver without different values in `make_missing_splits()`, and models with a predictor that follows from others in `pool_mi()`.

## `multi_impute_trees()` is now `multi_impute()` over many trees

- By default `multi_impute_trees()` now runs `multi_impute()` on each tree, with the joint model for all trait types. The
  completed data sets carry the uncertainty of the gaps and of the tree, and `with_imputations()` and `pool_mi()` take them
  (Nakagawa and de Villemereuil 2019). Before, the data sets could not be pooled.
- The default is 50 data sets: 50 trees with one each, spread evenly over a longer sample (new argument `n_trees`), or
  several for each tree when there are fewer trees.
- `with_imputations()` gives your function the tree of each data set when it has an argument `tree`.
- In 400 simulated tables whose true tree was not among those given, 95% intervals of a slope held the truth in 95% of tables with
  50 trees, and in 81% with one tree.
- The predictions of before are there with `draws_method = "mc_dropout"`. `share_gnn` and `reference_tree` work with that
  choice only. `draws_method = "conformal"` is deprecated here too.

## Repeated rows: `impute()` fills as `multi_impute()` does

- With several rows per species, `impute()` now fills a gap with the mean over its draws of the covariances, as `multi_impute()` does,
  not with the value at the best fit. In our checks the two functions then differed no more than two runs of `multi_impute()` with
  other seeds.
- If no species has two measured rows of a trait, the data cannot tell differences between species from differences between rows. A gap in a
  measured species then leans more towards its relatives than before. The errors were 7% to 18% smaller in our tests, except when the rows of a
  species hardly differ (0.05 SD), where they were two to three times larger.

## Where `impute()` and `multi_impute()` differ, they now say so

- `multi_impute()` warns when `impute()` with the same input would use the older model: its completed data sets
  come from the joint model, so from another model than `impute()`'s fill.
- `impute()` says when it fills a table for which `multi_impute()` makes no completed data sets (a trait with fewer
  than 3 measured values).
- The help pages state two differences: the value of a gap in a zero-heavy count, and the standard errors
  with one row per species, which `impute()` widens and the draws do not. No filled value changes.

## One method for covariates in `impute()` and `multi_impute()`

- With one row per species, `multi_impute()` now uses the joint model of `impute()` for tables with covariates,
  and so takes all trait types there. With several rows per species, both use the joint model for rows. Only `impute(gnn = TRUE)` with a
  yes/no, ordered, unordered or zero-heavy trait still works with one value per species.
- The article "Covariates" now describes the present model, with its equations.

## Asking for the older model is deprecated

- `trait_model = "older"`, and the settings that select the older model, now give a warning of class
  `deprecatedWarning`, once in a session. This choice will be removed in the next version. pigauto still
  uses parts of the older model by itself for traits that the joint model cannot take, and when the joint
  model cannot be fitted. Nothing is removed now, and no filled value changes.
- These choices now warn too, once in a session, and will be removed in the next version: `interval_method = "conformal"` and its
  settings `conformal_method` and `conformal_split_val`, `draws_method = "conformal"`, `network = "legacy"`,
  and `plot_history_gg()` (use `plot(fit, type = "history")`).

## Compositions in the joint model

- `impute()` and `multi_impute()` now put compositions (`multi_proportion_groups`) in the joint model for all
  traits, so the parts and the other traits inform each other. A composition of K parts is K - 1 log-ratio
  columns. Before, `impute()` filled each part on its own, without the other traits, and `multi_impute()` stopped.
- This also holds for several rows per species and covariates. `species_slopes` and `row_group` do not take
  compositions.
- `multi_impute()` gives a 95% interval and a standard error for each missing part, on the share scale.
- `trait_model = "older"` and the settings of the older model give the same compositions as before.

## Classes and zero-heavy counts with several rows per species

- Yes/no, ordered, unordered and zero-heavy count traits are now filled in tables with several rows per species,
  with or without covariates, by one model for both `impute()` and `multi_impute()`. Before, `multi_impute()`
  stopped for these tables and `impute()` used a simpler route. `species_slopes` and `row_group` still take
  numeric traits only.
- `impute()` gives the same result in every call for the same data and seed, with class probabilities where it
  gave them before.
- Rows of one species can now get different predictions for these traits, when covariates or other traits of the
  row differ. A class that never differs within a species still gets one value per species (with at least 20
  species with two or more measured rows). With `gnn = TRUE` these traits work as before. The model takes at
  most 24 columns.
- In 200 simulated tables with 200 species, 0.761 of the gaps in a yes/no trait were filled correctly by
  `impute()`, against 0.751 before. For zero-heavy counts, zero or not was right more often (0.776 against
  0.766), and the error of the log count was a little larger (0.855 against 0.841).
- In our timings (three rows per species, two numbers and one class trait, 2 threads), 200 species took 3 s with a yes/no or
  ordered trait and 6 to 7 s with an unordered trait of three classes in `impute()`, and 1,000 species took 13 to 16 s and 27 s.
  `multi_impute()` was faster (40 completed data sets: about 1 s and 1.4 s, and 4 s and 8 s).

- With several rows per species, counts, proportions, ordered classes and the size of zero-heavy counts now also get an
  interval of their own for each gap. In 800 simulated tables the 95% intervals held for 94% to 95% of the proportions and for
  98% to 99% of the others, whose limits are whole numbers or classes and are rounded outwards.
- With many covariate columns for the rows (for example a factor with 24 levels and 60 rows), the prior on each effect is now narrower,
  so that all effects together stay as weak a guess as a few. Both functions warn when there are more covariate columns than half the measured values of a trait.
- With 8 or more traits and species slopes, the fit is several times faster than earlier in development, and long runs can be
  stopped with Ctrl-C or Esc.

- The fit of classes and zero-heavy counts with several rows per species now runs in compiled code. In our timings it was 5 to
  20 times faster than earlier in development. When it will take more than a minute, a message says roughly how long.
- `multi_impute()` checks that every draw of the covariances agrees with the data, and makes the others again. Without this check, a
  table with a trait that is an exact function of others (a proportion and a composition made from the same values) could
  get a few completed data sets with absurd counts.
- `check_pigauto()` and `impute()` now warn about a column of names among the traits.

## All trait types in the default of `multi_impute()`

- `multi_impute()` now takes all trait types by default, also yes/no, ordered and unordered classes and
  zero-heavy counts. It no longer stops for these (tables with several rows per species: see above).
- When such a trait has gaps, a note says what our simulations found: slopes on the filled trait could come
  out too close to zero (yes/no and ordered traits, when they followed the tree closely; unordered classes and
  zero-heavy counts). `verbose = FALSE` turns the note off.
- `draws_method = "joint"` remains and gives the same completed data sets as the default with the same seed.
- `multi_impute()` stops and names a column in which every measured value is a class of its own, such as a species name.

## Clearer notes

- `check_pigauto()` and `multi_impute()` (not with `draws_method = "conformal"`) now name a numeric trait with 3 to 9 measured values. Its draws can be
  far outside the measured range.
- `impute()` and `multi_impute()` say so when a trait with many zeros, but no negative measured value, gets
  filled values below zero.
- Whole-number columns with only 0 and 1 are still read as counts, but a note now shows how to declare them as
  yes/no traits.
- The type `"zi_count"` now stops when values are not whole numbers. Before, it rounded the filled values to
  whole numbers without saying so.
- The running time that `impute()` prints for a slow table was far off for large trees. It now follows
  runs of this version with up to 100,000 species.
- `check_pigauto()` names traits without measured values, or with only one distinct value. `multi_impute()` reports species
  that are not in the tree once instead of twice. The advice for a missing torch library names the command
  that installs it.
- `impute()` now gives the same filled values when the branches of a tree have been reordered by hand. Before,
  the values could differ, or R could crash.

## Processor cores

- pigauto now limits the threads of the matrix library, OpenMP and torch during its calls, and puts
  the earlier numbers back afterwards. By default it asks for at most 2, fewer if you have set fewer.
  Before, these libraries could use every core of the computer. On a Mac, torch's own number is left
  alone, because torch takes it only once in a session.
- New last argument `threads` for `impute()`, `multi_impute()`, `multi_impute_trees()`,
  `multi_impute_analysis()`, `fit_baseline()`, `fit_pigauto()`, `predict()` on a fit,
  `cross_validate()`, `compare_methods()` and `simulate_benchmark()`. `options(pigauto.threads = )`
  sets it for a session, and `options(pigauto.max_threads = )` corrects a wrongly detected limit.
- `check_pigauto()` has new arguments `threads` and `workers`, and reports in `$compute` how many
  threads each R process would use.
- A forked R process (as made by `mclapply()`) always uses 1 thread.
- `threads` is a request to the libraries, not a hard limit, and does not lower memory. Without the
  neural network the results do not depend on it, apart from tiny rounding differences. With the
  network they repeat only with the same seed and the same number of threads. Tested only with
  OpenBLAS with OpenMP on Linux.
- `impute()`, `multi_impute()` and `multi_impute_trees()` now stop at once when they are given an
  argument that does not exist. Before, `impute()` failed only after the first fit, and
  `multi_impute()` could ignore it.
- New dependency: parallelly. New article "Processor cores and memory".

## Change of defaults: one joint model, and an interval for each gap

- `impute()` now fits one joint model to all traits by default. It is a multivariate normal model
  with a part that follows the tree and a part that does not, and each trait has its own lambda (how
  closely it follows the tree). One fit gives the fills and their standard errors.
  `options(pigauto.mar_shift = TRUE)` is no longer needed.
- New argument `trait_model = c("auto", "joint", "older")`. `"older"` gives the model of 0.13.0.
  `"auto"` is the joint model, also under the neural network, except with `network = "legacy"`, the
  network of 0.13.0. `fit_baseline()` alone does not know about
  the network: before `fit_pigauto(gnn = TRUE, network = "legacy")`, give it `trait_model = "older"` to repeat 0.13.0
  (a message says so). Settings that only the older model has
  select it, with a message. Traits with one class only, and compositions with fewer than 3 complete rows, are filled by the older model.
- New default `interval_method = "auto"`. Each gap gets its own 95% interval (fill plus or minus
  1.96 standard errors) for numbers, counts, proportions, ordered classes and the size of zero-heavy
  counts, with one or several rows per species. One width for all gaps of a trait (conformal) remains with
  `network = "legacy"`, with the older model, for traits without a valid standard error, for traits with several
  rows per species that the network helps to fill, for ordered traits with several rows per species under
  `gnn = TRUE`, and on request. The limits are `interval_lower` and `interval_upper`; `conformal_lower` and
  `conformal_upper` hold the same numbers.
- To get the old numbers back, use `trait_model = "older"` and `interval_method = "conformal"`. If you make
  the splits yourself with `make_missing_splits()`, also set `options(pigauto.joint_model = "shared")` first.
- With the joint model, the same `seed` now holds out other cells, so do not compare scores with
  earlier runs cell by cell.
- `multi_impute()` now draws from the same joint model by default, fitted by restricted maximum likelihood
  (REML). The covariances of each completed data set are independent draws around the REML fit. If a check of these
  draws fails, short Markov chains run in their place and a message says so. The default takes all
  trait types and compositions, with one or several rows per species.
- `multi_impute()` finishes each completed data set before it draws the next one, and with one row per species it goes through the
  tree once per data set, not twice. Interval widths that the draws do not use are no longer worked out. Yes/no, ordered and unordered classes and
  zero-heavy counts take less time, because their inner loop is now compiled. With 3 to 12 traits and no covariates each pass along the tree also takes less time:
  20 tables of 5, 8 or 12 number traits took 10% to 14% less time in our checks, and this step changed no number. The model is the same. With the same seed the
  filled classes were the same in our checks, and numbers differed by less than one part in ten million of the standard error of the gap.
- `?with_imputations` and the article on multiple imputation show how to keep a small table of coefficients from
  each fit, not the whole fit, when there are many species, and how to pass on the degrees of freedom.
- The Bayesian model with the long Markov chain, the default before, runs only with `draws_method = "posterior"`
  (continuous traits). If the joint model cannot be fitted, `multi_impute()` stops and does not start the chain.
- Test of slopes pooled from the new default, with continuous traits: in 11,520 simulated tables (192 settings, 2 to 5
  traits, 60 to 300 species) the 95% intervals held the true slope in 96% of cases (90% to 100% by setting; this run came before the last change of the prior for two traits, and a smaller run after it gave the same 96%). The 95% intervals of the
  correlation behind the draws held the true one in 93% with two traits. When one trait hardly followed the tree and the other followed it fully this was 92.6%.
  It was 84% until the draws got a wider prior for the difference between the tree and the non-tree correlation of two traits (two numbers, yes/no or ordered traits, not a class in several columns).
- The article "How it works" now lists the weak priors of the REML fit and says why they are there.
- `mi$posterior$cell_probability` holds the share of each class for every gap (yes/no, ordered and unordered classes).
  Printing and `with_imputations()` name the filled traits whose pooled slopes came out too close to zero in our simulations.
- `impute()` warns about curved relations between traits (with the network, only for traits where it has no weight), and gives a message when a whole group of
  relatives has no measured value.
- In simulations (200 tables per setting, 60 with 1,000 species): with 100 species and gaps that
  depend on a measured related trait, fills were 0.01 SD too low (0.19 SD with the older default). 95%
  intervals held 95% of the values of whole missing clades (74% before). Errors were 13% to
  22% lower when tree signal differed between traits, and 0% to 1% higher when traits were
  unrelated. Curved relations stay a weak point: when the gaps depended on the other trait, errors were 4% to
  11% higher than before, and the intervals held only 77% to 79% (72% to 85% before). A run with many species is much faster: see the article "Large trees" for times.
- Limits: the shift stays when the related trait has gaps itself (0.17 to 0.20 SD too low in a check),
  when the relation is curved, and when gaps depend on the missing value. Interval width reflects how
  much is known near a gap, not that some clades vary more: with one clade twice as variable,
  intervals held 75% there and 98% elsewhere. A missing clade that evolved 4 times as fast was covered
  about 70% of the time (41% to 58% before). Intervals also hold less than 95% with fewer than about 40 species, for
  the deepest species of trees with tips at different depths, and for proportions of exactly 0 or 1 (numbers in `?impute`).
- A trait with fewer than 5 measured values is filled, but gets no standard error and no interval, and a note says so
  (for a zero-heavy count: fewer than 5 values above 0).

## The neural network learns curved relations

- The neural network (`gnn = TRUE`) could not learn a curved relation between two traits. In training
  it was given the baseline mean, which for a measured value is that value, so it learned to copy
  its input. The new network, `network = "columns"`, is trained on baselines fitted
  without the value it predicts, reads traits and covariates in the same way, and always has the
  predicted value hidden. Five networks are trained, each without one fifth of the measured values,
  and their mean fills the gaps. The gate compares networks and baseline on the values left out and
  opens only when the gain exceeds one standard error (#379).
- The new network works on top of the joint model: the baseline, the five baselines without a fifth of the
  values and the final fills all come from it. `trait_model = "older"` puts the older model under it.
- The networks may move a fill away from the baseline by at most 1.5 times the largest move seen at the
  values left out. Gaps whose other traits or covariates lie outside the measured range get wider intervals, and
  `impute()` warns about them. `prediction$beyond_range` shows which they are. A trait to which the network
  gives no weight, and whose intervals come from the standard error, keeps them unchanged there.
- With the new network and one row per species, each gap has its own interval. With the default settings, a trait
  without network weight has exactly the fills and intervals of `gnn = FALSE`. With several rows per species its fills are also the
  same if the table has no yes/no, ordered, unordered or zero-heavy count trait. With such a trait, the fills can
  differ also without network weight, and an ordered trait has one width for all its gaps.
  For a trait with weight, the half-width is the standard error of the joint model for that gap times one factor for the trait, taken from the errors at the values left out
  (`interval_method` in the prediction says `"conformal_se"`). With fewer than 20 such values, or several rows per
  species, such a trait has one width for all its gaps; rows of a species without any measured value of the trait get at
  least the width that the joint model gives them.
- In simulations with one row per species (28 settings, 200 tables each, up to 1,000 species) the network cut errors by 21% to 48% for a strongly
  curved relation, and changed them by at most 0.3% on average for straight or absent relations and for the birds.
  The intervals held 91.7% to 97.5% of the hidden values with a curved relation and 94.5% to 95.9% without one. For the birds
  they held 93.3% when whole groups of species were missing (93.4% without the network) and 91.2% when gaps depended on another trait (91.1%).
  The weakest case was a curved relation with 100 species and gaps that depend on the other trait (91.7%, against 78.9%
  without the network). A run with two traits took about 40 s with 100 or 300 species and 50 s with 1,000, against about 1 s or
  less. The bird table with seven traits took about 80 s, against 15 s.
- Limits of the new network:
    - Nothing was tested above 1,000 species.
    - Several rows per species, covariates and `gnn_fits` above 1 were not part of the simulations.
    - The intervals of traits with network weight are known mainly for one kind of curve, because weight was rare elsewhere.
    - The width of these intervals was a judgement between two close options, because the rule set before the run
      chose neither. With 100 species, a curve and scattered gaps they held 97.53% of the hidden values, against a limit of 97.5%, so they are
      slightly too wide there.
    - With 100 species, a curve and gaps that depend on the other trait they held 91.7%. In about a quarter of these
      tables the network got no weight, and nothing improved.
- `cross_validate(gnn = TRUE)` and `fit_pigauto(gnn = TRUE)` with your own `splits` hide the test cells from
  every network and every internal baseline, also when whole species or clades are held out.
- `network = "legacy"` (an argument of `fit_pigauto()` that `impute()` passes on) trains the network of 0.13.0 on
  the older model. Saved fits of that network predict as before. `epochs = NULL`, the new default,
  uses 500, or the old number with `network = "legacy"`.
- `fit_pigauto()` gains `multi_obs_aggregation`, `em_iterations`, `em_tol` and `em_offdiag`, and
  `impute()` passes them on. With `gnn = TRUE` the baselines refitted inside `fit_pigauto()` ignored
  these settings.

## Several rows per species: slopes, groups and completed data sets

- New argument `species_slopes` in `impute()` and `multi_impute()`: each species gets its own slope on one
  covariate, such as year. Slopes can follow the tree, and can go together with the levels of the species.
  `result$row_model` gives the common slope with a 95% interval, the variance of the slopes, and the slope of each
  species. With too little data pigauto keeps the common slope and says so. `slope_x` chooses between the distance from the
  species mean and the covariate itself.
- New argument `row_group`: a random effect for groups of rows, such as the study or observer.
- `multi_impute()` now makes completed data sets for a regression from data with several rows per species (#315). It stopped
  there before. The draws come from the joint model for rows, and `with_imputations()` and `pool_mi()` work with
  them. Traits must be measurements, counts or proportions when slopes or groups are used; classes and
  zero-heavy counts without them are covered above. For `covariates`, see the first section
  above.
- All three arguments are off by default, and results without them do not change. They need the joint model, without the network.
- In simulations with 200 species (2,000 tables per setting), pooled 95% intervals of a mixed model with the tree held the true
  common slope in 96% of tables when species had the same slope, and in 91% to 98% when slopes differed. The same model on
  data without gaps gave 91% to 97%. When slopes differed, the interval that pigauto itself gives held it in 93% to 99%.
- If slopes follow the tree, a regression without the tree, such as `lme4::lmer()`, gives intervals that are far too short,
  even without any filling (they held the true slope in 33% to 82% of tables). Use the interval from pigauto, or a model with tree slopes.

## Fixes of older problems found in an audit

- `impute()` and `multi_impute()` are much faster for large trees: one step of the standard errors took time
  in proportion to the square of the number of species. Its results are unchanged.
- `impute()` no longer builds tables of all pairs of species when the joint model runs without the network.
  Nothing read them, and for 100,000 species each would have needed about 80 GB. The filled values are
  unchanged. `fit$graph` is `NULL` in these fits.
- The same now holds for the network `"columns"` with one row per species, and for most fits of the older model:
  numbers, counts, proportions, compositions, and classes beside other traits. In one run each with 3,000 species, the
  older model with two traits added 0.2 GB of memory and took 3 s (1.1 GB and 13 s before), and the network
  added 0.2 GB (0.7 GB before). The fills of the network are unchanged; those of the older model agree with the earlier
  ones to about 10 digits. Exception: for species at exactly the same place in the tree and a lambda of 1 the new
  numbers are the more accurate ones, and standard errors can differ from about the fifth decimal. With only two measured values
  for a trait, every lambda fits equally well, so the estimated lambda, and with it the fills, can differ from before.
- Tables of all pairs of species are still made for: `network = "legacy"`, graph layers in the network (the default with several
  rows per species), `conformal_method = "mondrian"`, the older model with covariates when it fits one trait at a time,
  a trait with two classes beside a composition or alone in the older model, a trait with two classes of which only one was
  measured and that no other trait helps, and `suggest_next_observation()` and
  `far_from_relatives()`. Above 30,000 species these stop before the memory is taken; `options(pigauto.max_all_pairs = )` moves the limit.
- `fit_baseline()` and `fit_pigauto()` now take relatedness from `tree` when there are no covariates, and no longer from
  `graph$R_phy`. This only matters if you passed a graph made from another tree, or changed that table yourself.
- A fitted object keeps only the tables that its network reads, so saved files are smaller. Files saved by earlier versions still work.
- Printing pooled results now shows a very small p-value as, for example, `1.234e-160`. Before, it was a
  long row of zeros that broke the table.
- `read_traits()` now orders the levels of a text column in `ordered_cols` by number when every value
  is a number (1, 2, 10, not 1, 10, 2).
- `make_missing_splits()` now stops if `mechanism_args` has a name that the chosen mechanism does
  not use, and lists the allowed names.
- `suggest_next_observation()` now suggests and counts only species that have a row in your table.
  To include another tip of the tree, add a row with its name and missing traits.
- `preprocess_traits()` now warns if `log_cols` names a trait that is not continuous.
- `preprocess_traits()` now stops clearly if the tree has the same tip label twice.
- `read_tree()` now shows why a Newick file could not be read.
- `build_phylo_graph()` no longer reuses a cache file made with another tip order or another
  `sigma_mult`; it computes the graph again. It does the same for a file of an early version that does
  not store its tip order or bandwidth. And it always computes the correlations from the tree given, because
  two trees with the same distances can have another root.
- `fit_baseline(graph = )` with the graph stored in a fit now computes the tree distances again. Before,
  it took their squares for the distances, which changed fills by label propagation.
- `pull_gbif_centroids()` no longer stops for a species with no records, or when a later page of
  records is empty.
- A numeric trait with fewer than 5 measured values (not all equal) now never gets a standard error
  or a 95% interval in fits whose intervals come from the standard error, and a note says so.
  Before, a count, proportion, ordered or zero-inflated trait with exactly 2 values still got a
  standard error and no note. With `trait_model = "older"` and the default intervals, this now also
  holds for these trait types with 3 or 4 values. `multi_impute(draws_method = "conformal")` now
  stops for such count, proportion, ordered and zero-inflated traits when they have no conformal score, as it
  already did for continuous traits. The same rules now hold for `predict(baseline_override = )` with a
  baseline from `fit_baseline()`, and for `multi_impute_trees()` when the trees share one fit.
- The 95% limits of a count or zero-inflated count that come from the standard error are now whole
  numbers, moved outwards. Before, both limits could lie between two whole numbers and leave out the
  filled value of a count. Conformal limits do not change.
  So the coverage that `evaluate()` and `cross_validate()` report for these counts is higher than
  before, with the same model and fills.
- `fit_pigauto(baseline = , baseline_full = )` and `predict(baseline_override = )` match species and
  columns by name when the supplied matrices have names, and stop when the names do not match.
  Before, the order alone counted, so a baseline with its columns in another order gave wrong
  results without a warning. Each of `mu` and `se` is matched by its own names. With several rows per
  species, a baseline from `fit_baseline()` with the species in another order is an error.
- `phylo_signal_gate = TRUE` now looks at all classes of a categorical trait and all parts of a
  composition, and uses the highest signal. Before, only the first one counted, so the result
  depended on the order of the levels.
- `phylo_signal_gate = TRUE` without validation cells now gives a warning, and the fit no longer
  records traits as gated.
- `fit_pigauto(gnn = TRUE)` checks `gate_cap`: it must be above 0 and at most 1. With `network = "legacy"` it must also be above
  0.135, or above 0.10 when all traits are binary, categorical or ordered. Smaller values gave `NaN`.
- `val_rmse` of a fit with the neural network is `NA`, not `Inf`, when no validation loss was
  computed.
- `impute()` and `predict()` stop when `clamp_outliers` is not `TRUE` or `FALSE`, and
  `fit_pigauto()` does the same for `safety_floor`, `phylo_signal_gate` and `conformal_split_val`.
  Before, a value such as `1` for `clamp_outliers` was silently ignored.
- Older model: `em_iterations` of 2 or more no longer pushes ordered traits to their lowest and
  highest classes. The variance of the hidden scale behind a class trait was multiplied again at
  every pass; it is now kept at 1. Results with `em_iterations` 0 or 1 do not change. Without
  `em_offdiag = TRUE`, more passes now repeat the first one.
- Older model: `em_offdiag = TRUE` no longer ends in an error from `solve()`. If its covariance
  matrix becomes singular, a warning is given and the last good pass is used. The help now says that
  this option did not improve ordered classes in our simulations and made binary probabilities
  worse.
- `lambda_fixed` now stops when a name matches no column. If it names only some traits, binary and
  ordered traits that it leaves out keep their estimated lambda (`discrete_lambda = "estimate"`);
  before, they were silently set to 1.
- `lambda_per_trait` now reports 1 for an ordered trait that was filled by the per-column method,
  which is the value used for that fill. If `lambda_fixed` names the trait, that value is used and
  reported; before, the per-column method ignored it.
- A value changed by hand in a `lambda_per_trait` from `predict_method = "auto"`, and then given as
  `lambda_fixed`, is now used. Before, it was silently ignored.
- A failed one-vs-rest fit of a categorical trait in the older model now gives a warning with the
  trait, the class and the reason.
- An unknown value of `options(pigauto.joint_model)` is now reported by every function that reads
  it, including `make_missing_splits()`.
- A zero-inflated count with no zeros is no longer reported as filled only by the older model. The
  message and the printout now say which part is in the joint model.
- `impute()` no longer says that `n_imputations = 10` or more takes that many times longer on large
  tables. The model is fitted once, and only the prediction is repeated.
- `multi_impute_analysis()` now stops when the formula has `offset()`. Before, the imputations did
  not use the offset and the pooled slopes could be wrong. For `lm` and `lmer`, subtract the offset
  from the outcome and name the offset column in `auxiliary`.
- `with_imputations()` now warns when the Markov chain behind posterior draws did not converge,
  or when the object does not say whether it did.
- In `with_imputations()`, a fitting function that returns `NULL` now counts as a failed fit.
  Before, the list of fits could become shorter without a warning.
- Printing pooled results now suggests at least 100 times the largest fraction of missing
  information as the number of datasets, and only when you have fewer or the number is
  not known. Before, it always said 100.
- `?multi_impute` now says that `draws_method = "conformal"` can stop for a trait with fewer than 5
  measured values, and corrects the text on interval bounds.
- `evaluate()` and `pigauto_report()` now hide all columns of a categorical or zero-inflated trait
  when `splits` lists only one of them. Before, the network could see the other columns.
- `plot()` of predictions now stops when `data` has the wrong number of rows or no column names, and
  warns when a plotted trait has no column in `data`.
- `confusion_matrix()` reads a one-column table, such as `tibble[, "x"]`, as that column.
- The conformal score plot, the report panel and `summary()` show only the traits whose intervals
  use those scores, and say so when none do. They also name traits that have no interval because too
  few values were measured.
- `pigauto_report()` no longer lists validation-calibrated gates for a fit without a network.
- `plot_missingness()` draws and returns rows in the order of your table. With several rows per
  species they are named by row number. Tree tips without a row are left out.
- `evaluate_imputation()` checks a data.frame `pred_se` in the same way as a matrix.
- Help now says that `cross_validate(epochs = )` has no effect without the network, and that
  `simulate_benchmark()` reuses one seed for the tree, traits and held-out cells.
- Printing a fit now says that a trait closed by `phylo_signal_gate` uses the tree baseline, unless
  `safety_floor = TRUE`.
- `multi_impute_analysis()` now accepts a tibble with `model = "glm"` and `model = "lmer"`.
- With several rows per species, a supplied baseline that was fitted to the rows in another order now
  stops. Before, it gave wrong fills without a message when the table had covariates.
- `impute()` no longer stops with an unclear error for a class trait with one class and several rows
  per species.

## Other changes

- `preprocess_traits()` says when a few zero or negative values are the only reason that a trait is not
  log-transformed, and names the species. Only the `impute()` and `multi_impute()` functions
  and `check_pigauto()` did (#387).
- The error for a trait declared `"binary"` with a single class says how to name both classes (#379).
- `plot_uncertainty()` pairs a truth table with numbered species by those numbers, also when some of them are not
  in the predictions. It paired them by position. A table that cannot be paired is an error.
- A covariate called `deparse.level` is used. It was dropped, because of its name.
- `read_traits()` warns when it reads blank cells as a class of their own.
- `preprocess_traits()` and `impute()` warn when one value is so far from the others that these can no longer be
  told apart in the arithmetic.
- `far_from_relatives()` works with any unit of the branch lengths.
- `multi_impute()`: branches shorter than a millionth of the tree depth keep their length in the default sampler
  (down to a billionth). Close relatives on them were taken to be less alike than they are.
- `multi_impute()` and `impute()` stop when a fill is too large for the computer's numbers (above 1.8e308), and name
  the trait. It came back as `Inf`.
- `check_pigauto()` and `impute()` accept traits called `deparse.level` or `stringsAsFactors`.
- The posterior sampler reports no effective sample size for chains shorter than 12 sweeps. It gave a large number.
- With several rows per species, a covariate row with the same text name and species as a row of `traits` now always goes with it. An extra species in the tree turned this off, and rows were paired in order without a message.
- With `clamp_outliers = TRUE`, scores no longer use a cap that includes the hidden values.
- `pool_mi()` gives the right standard error for estimates of any size (it was 0 or infinite below about 1e-160 and above 1e150).
- Models refuse splits with a cell listed twice, one cell for both validation and test, or a number that is not whole.
- With `conformal_split_val = TRUE` and one validation cell of a trait, calibration could draw any cell of that trait, also a test cell. It now uses the validation cell.
- A covariate matrix with a repeated row name is refused, and a warning says when row names such as `"1"`, `"2"` are no species, so that rows are paired by position.
- A covariate or trait far from zero, such as values next to 1e15 that differ by 1, is no longer taken as constant.
- A warning says when a prediction of a log-transformed trait is too small for the computer's numbers and is given as 0.
- The warning that a baseline has seen the hidden values rests on a record of its splits. It also appeared when covariates explained a trait exactly.
- A warning says when different measured values are one value to the model: proportions below 0.001 or above 0.999, and values that differ by less than 16 digits can show next to the largest.
- `evaluate()` refuses data with the species in another order, also with several rows per species, and both scoring functions count a class, composition or zero-inflated count when any of its columns is given.
- With `scale = FALSE`, traits in a small unit (large numbers) no longer lose the joint baseline.
- With `gnn = TRUE` on the graphics processor of a Mac, `seed` now sets the random numbers of the network. It did not
  reach them before, so results differed between runs. Small differences from rounding are still possible there.
- Intervals of counts hold values on their bounds. An upper bound of 4 could be stored as 3.9999999999999996, so that measured counts of 4 were scored as missed.
- `make_missing_splits()`: clade weights keep their ratio when both are small, several rows per species are refused for clades also when species are numbers, and value-dependent gaps no longer change with the unit for values near 1e200 or 1e-200.
- In the joint model, a copy of a factor covariate changes nothing.
- Interval plots show all supplied values, also far outside the intervals. Numbers stored as a factor are drawn as numbers, not as codes.
- `integer64` columns are refused, with advice. Fills of such a trait lost their decimals.
- `suggest_next_observation()` no longer suggests a composition whose missing part follows from the measured ones.
- A numeric trait whose covariates explained too little to be used is now named in the warning on unused covariates.
- `evaluate_imputation()` refuses `pred_se = prediction$se`, which is in other units than the comparison.
- `plot_uncertainty()` refuses a truth table with two rows for one species, and takes a matrix of one unnamed column.
- Reports keep a trait called `ARM_LABEL`. Trees with branch lengths near 1e308 are refused, with advice.
- In the joint model, a trait whose species have equal means but whose rows follow a covariate is
  filled from that covariate. It was left out of the model.
- In the joint model, the SE of a row takes in how well the covariances between species are known for all
  the traits measured in that row, and the unit of the branch lengths never matters.
- A covariate with the same value for every species now really changes nothing. In the older model it made
  pigauto fill traits with fewer than ten measured species with their average, without the tree.
- In `cross_validate()` and with held-out cells, an extreme hidden value (thousands of SDs away) no longer
  changes its own prediction.
- `preprocess_traits()` and `impute()` name the column when it holds a table of several columns, or is a factor
  with a level `NA`. They stopped with an unclear error.
- In the joint model, two groups of traits that nothing links to each other stay unlinked.
- `multi_impute_analysis(model = "lmer")` gives the same imputations in every unit of the predictors. With an
  incomplete predictor in small units (SD far below 1), draws were far too wide and pooled slopes too small.
- With `gnn = TRUE`, results no longer depend on the unit of the branch lengths. They change for trees whose
  height is not about 1. Fits saved by an earlier version predict as before.
- The SE of several draws (`n_imputations` above 1) is now that of a single prediction plus the spread that the
  network adds. It was too small when validation pulled the fills towards an average. This holds for
  continuous, count, ordinal and proportion traits. Zero-inflated counts still get the spread of the draws, which is
  usually smaller, and classes get a score from their averaged probabilities (see `?predict.pigauto_fit`).
- `evaluate_imputation()` notices reordered rows of `truth` or `pred_se` when species have several rows.
- `read_traits()` has an argument `na.strings`, so that blank cells can be read as missing without changing
  labels such as `001`.
- In the joint model with several rows per species, the SE of a gap counts the uncertainty of the
  covariate slopes correctly. It was too small or too large for rows with covariate values far from the others.
- In the joint model, two traits that were never measured in the same species or in relatives are not
  linked, a covariate that others already determine is left out, and SEs do not depend on the species names.
- `ordinal_path_chosen` of `fit_baseline()` names the path that the values come from.
- Very long or short branch lengths, and values near the limits of double precision, no longer stop
  `build_phylo_graph()`, `trait_signal()`, `multi_impute_analysis()` or the error measures.
- `plot_comparison()` accepts factors for the trait types.
- In the joint model, a trait with few measured values is no longer linked strongly to the other
  traits by chance. With 5 of 60 species measured and no true link, its errors were 27% larger than those of the
  older model; now 4%.
- In the joint model with several rows per species, a covariate that varies only in rows without
  measured values no longer removes the effect of another covariate.
- `lambda_mode = "fixed_1"` now holds numeric traits at lambda = 1 also in tables with class traits or
  zero-inflated counts, where the lambda of the classes was used for them.
- `multi_impute(draws_method = "posterior")` gives the same result in every unit of the branch lengths, and
  for trees with one very long branch.
- `coverage_95` of `evaluate_imputation()` and `cross_validate()` is the share over the cells that have an SE.
  One cell without an SE made it `NA`.
- `evaluate_imputation()` and `cross_validate()` work for several rows per species when species are called 1, 2, ...
- With `match_observed = "pmm"`, separate draws of a zero-inflated count hold measured values only. Some were 1.
- `multi_impute_analysis()` no longer depends on the units of the variables.
- A trait can have the name of a class of another trait, such as `diet=1`.
- A trait whose values all have the same logarithm in double precision is not log-transformed, with a message.
- `pigauto_report()` does not score a trait with fewer than two values left for training, says which traits it
  does not score, and no longer lists network features for a fit without a network.
- `plot_uncertainty()` accepts a table with repeated rows and row names, and shows the SE when a trait has no
  conformal score. `plot(type = "probabilities")` leaves out traits it cannot draw.
- In the joint model with several rows per species, the spread of the limits between the classes of an
  ordered trait is now estimated. It followed the variance of the trait, which was far too large at times.
- `multi_impute(draws_method = "posterior")` no longer lengthens short branches of trees with tips at very
  different depths, which made close relatives look unrelated.
- `multi_impute(draws_method = "posterior")` works with a star tree (all branches from the root). It stopped with an error.
- `read_traits()` keeps the labels of declared factors as they are in the file: `01` and `1` are two classes.
- A log-transformed trait with little variation keeps its SE in any unit.
- `preprocess_traits(scale = FALSE)` stops when values are too small or too large to compute with. The SE was 0 or infinite.
- `multi_impute_trees()`: measured values stay exactly as they are in `pooled_point`, also very large ones.
- `plot_uncertainty()` pairs repeated rows of `truth` with their own predictions when it gets the result of
  `impute()`, and otherwise warns, also when species are numbers.
- `evaluate_imputation()` now notices standard errors of `predict()` whose columns were put in another order.
- In the joint model, the size of a zero-inflated count is now predicted for a count that is
  not zero. It was predicted for any count, so fills were off when size and presence go together.
- In the joint model, a covariate with the same value everywhere no longer changes the fit.
- In the joint model with several rows per species, a gap is filled from the other traits in its
  row with the correlations between traits within a row, once species differences are taken out. A correlation through a third trait was left out.
- `cross_validate()`, `evaluate()`, `evaluate_imputation()` (for a prediction of pigauto) and the errors in a
  fit no longer score a numeric trait with fewer than two values left for training. Its error could be
  zero, because the scaling had used the hidden value.
- The size of a zero-inflated count, given that it is not zero, is no longer predicted or drawn below 1. A count
  that is more likely present than absent is filled with 1 or more.
- `plot_uncertainty()` without conformal limits shows the uncertainty of the size of a zero-inflated count,
  not that of size times chance.
- Traits and covariates far from zero that vary little, such as times in seconds, are no longer taken as constant.
- `evaluate_imputation()` refuses negative standard errors.
- With `safety_floor = TRUE`, a tie no longer gives the class average all the weight through rounding.
- Diagnostic draws of `multi_impute(draws_method = "conformal")` no longer depend on the unit for
  log-transformed traits with values below about 1e-16.
- A constant trait no longer stops the diagnostic draws of a composition in the same table.
- With `preprocess_traits(scale = FALSE)`, a trait in very small units keeps its SE.
- Pearson correlations no longer fail for very large or very small values.
- The number of independent draws reported for the joint draws now also covers their spread.
- The SE of an ordered trait is now the SD of its class number. It was 0 in the model with
  thresholds, for gaps too, and in the joint model.
- A trait with one measured value, or with equal ones, has no SE for its gaps (`NA`, explained in
  `se_note`), and no `interval_method = "se"` interval. It was 0, or 1 in the units of the data. The
  same holds when only the held-out cells of a trait differ from the rest.
- Traits and covariates with values above about 1e154 no longer give `NaN` fills or infinite SEs. If a
  trait cannot be scaled, the error names it.
- The SD across imputed datasets is no longer 0 for values below about 1e-162.
- `evaluate_imputation()` stops when the columns of `truth`, or the rows or columns of `pred_se`,
  are in another order than the predictions. It compared different traits or species.
- RMSE values, and the SE of zero-inflated counts, are no longer infinite or zero for very large
  or very small values. Whole-number covariates that span more than 2 billion no longer stop with an error.
- `confusion_matrix()` gives a class that is never predicted rightly an F1 of 0. It was `NA`.
- `plot_uncertainty()` shows a zero-inflated count as the count if it is not zero, which is what its
  interval is about. It drew that interval around another value.
- The warning about few validation cells no longer names class traits when there is nothing to
  calibrate for them, and says what cannot be guaranteed: 95% coverage of conformal intervals.
- With `conformal_split_val = TRUE`, the warning about few validation cells now counts the cells
  that set the interval. It counted the other half.
- A probability of exactly 0.5 now counts as the second class when the weights of a fit are
  chosen, as it does in `predict()`.
- Fixed: whole numbers declared as `"continuous"`, `"proportion"` or as part of a composition were
  filled with rounded values. A composition stored as 0/1 could be filled with shares that sum to 0.
  Measured values stay as they are; the column becomes numeric when it has fills.
- Fixed: the SE of a zero-inflated count from several prediction draws was computed from rounded
  counts, not from the expected counts as documented.
- `evaluate()`, `evaluate_imputation()`, `cross_validate()` and `compare_methods()` now score
  the filled value of a zero-inflated count. They scored the expected count, which is not what
  `impute()` returns.
- The Aitchison distance of identical compositions is now zero. The log-ratios are centred
  first, and `evaluate_imputation()` uses the returned composition.
- The conformal score is now the absolute error of rank `ceiling(0.95 * (n + 1))` among the `n`
  validation cells. It was interpolated between two errors. Intervals of traits with 39 or more
  validation cells are slightly narrower (about 0.5% or less in simulations with normal errors);
  others do not change.
- `test_rmse` of a fit with a network, and `val_rmse` and `test_rmse` of a fit with
  `calibrate_probabilities = TRUE`, now describe the predictions that `predict()` returns.
- `calibrate_probabilities = TRUE` keeps a slope of 1 when the validation cells cannot identify
  one. It could return a slope near 20.
- `cross_validate()` refuses `baseline` and `baseline_full`, because a baseline fitted to all
  values has seen the values that each fold hides. `fit_pigauto()` warns when a supplied baseline
  reproduces the hidden values.
- `fit_pigauto()`, `cross_validate()`, `compare_methods()` and `simulate_benchmark()` give an
  error for a decimal in an argument that must be a whole number, such as `k = 3.9`.
- Plots of an ordinal trait now show classes, intervals and truth on one scale, with the class
  names on the axis.
- `plot_uncertainty()` gives an error when the row names of `truth` match no species. It paired
  them by position.
- `pigauto_report()` scores the baseline of each record as `evaluate()` does, and keeps the
  decimals of a count when it checks coverage.
- `summary()` and `pigauto_report()` no longer say that gates were calibrated when there were no
  validation cells.
- The summary of `simulate_benchmark()` shows the SD across replicates of the average over
  traits.
- `evaluate_imputation()` returns a table with all columns and no rows when a split is empty.
- A filled count above R's integer range (2,147,483,647) is now returned as a whole number of type
  double. It was `NA`.
- `match_observed = "pmm"` now works for column names with spaces or other special characters,
  returns measured proportions of 0 and 1 unchanged, and gives a measured value also when several
  draws are pooled.
- Both limits of an interval for a count are now zero or more, and both limits for an ordered
  trait lie within its classes. Far from the data, the upper limit could be below the lower one.
- Pooling several draws no longer fails when there is only one row.
- `read_traits()` keeps species identifiers such as `001` as they are written, and stops if a
  column name occurs twice or if `factor_cols` or `ordered_cols` names an unknown column.
- Repeated names in `covariates`, `trait_types` and `predict_route`, and repeated names with
  different values in `lambda_fixed`, are now errors. Before, one of the entries was used without
  a message.
- `log_cols` stops with a clear message for an unknown trait or for a trait with zero or negative
  values.
- `em_iterations` and `pmm_K` must be whole numbers; fractions were cut off without a message.
- `multi_impute(draws_method = "posterior")` stops and names a trait whose measured values are all
  the same. Before, such a trait could freeze the residual covariance of all traits, and its gaps
  were filled with other values.
- `multi_impute()` (posterior draws and the joint model) and `multi_impute_trees()` stop
  when a tree has missing, negative or only zero branch lengths, as `impute()` does.
- `multi_impute()` with posterior draws or the joint model gives a standard error of
  `NA`, not 0, for a gap that has no draws, such as that of a species that is not in the tree.
- `mi$posterior$pair_counts` gives the number of species in which each pair of traits was
  measured. Where it is 0, no species shows the residual covariance of the pair directly; the help
  now says so.
- `pool_mi()` reads a covariance matrix without names in the order of the coefficients of its own
  fit. Before, standard errors could go to the wrong coefficient when fits listed their
  coefficients in different orders.
- `multi_impute_analysis()` accepts column names that need quotes, such as `body mass`, and stops
  when column names are repeated or empty.
- `pull_worldclim_per_species()` keeps the values of each resolution apart and never uses the
  occurrence records of another species whose name differs only in punctuation. Extracts from
  earlier versions are made again.
- `pull_gbif_centroids()` keeps separate cache files for such names. Both functions stop at once
  when species names are repeated or missing.
- Settings in `posterior_control`, `epochs` and `seed` in `multi_impute_trees()`, and
  `occurrence_limit` and `sleep_ms` in `pull_gbif_centroids()` must be whole numbers; fractions
  were cut off without a message.
- `suggest_next_observation()` stops when `types` contains an unknown trait type.
- The help of `multi_impute()` and `with_imputations()` describes draws from the joint
  model separately from posterior draws.
- In the joint model, a covariate in the mean of the traits (a factor, one with two values, or
  any covariate when there are many for the number of species) has an effect with a weak prior (SD 2.5,
  with the trait in SDs; for the difference between two levels or two values, and for a change of one SD
  in any other numeric covariate). Other numeric covariates enter as further traits and
  have no such prior, and neither do slopes within species. It keeps an effect finite when a trait says nothing about it or
  when a covariate separates two classes perfectly.
- Species names given as numbers in `species_col` match the tree also when they are large and
  round: 100000 was read as `1e+05` and not filled.

- Clearer guidance for a first table (#318, #320, #257). `?impute` and `?multi_impute` now say which
  function to use, which species and traits to include, and how to fill a species that has no
  measurement. The article "Large trees" shows what to leave out when you need a few species of a
  large tree. The article on plots shows a tree with its gaps marked.

- `impute()` now prints its three steps as they start, so a long run no longer looks stuck. When no
  species name matches the tree but a column holds the names, the error names that column. The
  messages about one filled table and about data that `multi_impute()` cannot use are in plain words.

- `plot_missingness()` prints numbers of gaps. Before, a pair of traits that were both missing in 1
  of 300 rows showed 0.00. Long trait names are no longer cut off, and the numbers are left out when
  there are too many traits. `plot()` of a fit without the neural network says why it has no bars.

- The joint model for all traits (see "Change of defaults" above). Numeric, two-class, ordered,
  categorical and zero-inflated traits inform each other in one fit. `multi_impute(draws_method =
  "joint")` draws from the same model, in much less time than the "posterior" route.
  `trait_model = "older"` brings back the older model. See the section "One joint model for all
  traits" in `?impute` (#379).

  An ordered trait is filled with its median class, which is on average the fewest classes from the
  truth. In 69 simulated and bird settings the filled classes were 5% closer to the true ones than in
  0.13.0 (mean distance 0.54 against 0.57 classes).

  Settings that only the older model has, such as `joint_solver`, `joint_refine_iter`,
  `lambda_mode` or `predict_method = "per_column"`, select the older model, and a message says so.
  With `draws_method = "joint"`, `multi_impute()` names the arguments
  that its joint draws do not use. If the joint model did not converge, a warning says so,
  and printed draws are not recommended for pooling.

  The joint model takes longer than the older one. On one core, 20 numeric traits and 1,000 species
  took up to 1 minute, and 20 traits of all types about 2 minutes. A message gives an estimate
  before a fit of more than 5 minutes.
  Before the joint fit, the relations between traits are pulled towards what most pairs of traits
  show, so that chance relations do no harm. The fit looks for groups of related traits, and
  a strong relation among many weak ones keeps its strength. In simulations with two separate
  groups of traits, 100 species, a weak tree signal and gaps that depend on another trait, numeric
  values were filled 0.06 SD too low on average with 7 mixed traits (0.13.0: 0.17 SD) and
  0.01 SD too low with 14 numeric traits (0.13.0: 0.05 SD).
  Groups that are related to each other as well are a known limit: values were 0.085 SD too low
  there, against 0.064 SD with `predict_method = "exact"`.

- A covariate group in which a trait was never measured no longer gets a fill that depends on how
  the groups are named. The older model fills it with the average over the measured groups and
  says so in a warning. The joint model treats all groups alike and gives such a species a wide
  standard error. Covariates in very small or very large units give the same fills as in ordinary units.

- `multi_impute()` with the joint model: with few species and a weakly known tree signal, the
  draws of the covariances could stay near the fitted value, which biased the pooled result.
  They now follow the posterior given the data, within wide numerical limits. `mi$posterior$sampling` holds the
  check of these draws, and a warning says when they are not reliable; see the section on the joint
  model in `?multi_impute`.

- With `safety_floor = TRUE`, the average that a class trait can be pulled towards now has the
  class frequencies of the data (each taken as at least 1% and at most 99%). Before, common classes came out too likely.

- With several rows per species and `gnn = FALSE`, the joint model for all traits (see above) now
  gives numeric traits a standard error for each row, so `coverage_95` and
  `interval_method = "se"` work there too. In 3,480 simulated tables (60 to 100 species with 1 to 20 rows)
  and in 12,571 bird records, value plus or minus 1.96 standard errors held about 95% of
  the hidden values. A trait with too few repeated rows keeps `NA`, and a note
  names it. The older model still gives `NA`, and its note says how to get standard errors (#315).

- New argument `gnn_fits` in `impute()` and `fit_pigauto()`: with `gnn = TRUE`, `gnn_fits = 3L` trains
  three networks and averages their predictions. It takes about three times as long. The gain is
  small: in small simulated tables predictions differed about 5 to 20% less between seeds, and
  the error hardly changed. The seed also chooses the held-out cells, which the networks
  share, and that matters more. The default, one network, and its results do not change (#260).

- With the joint model, standard errors and `interval_method = "se"` intervals of
  numeric traits are now checked against the data. Some measured cells are hidden the way the gaps
  are and predicted, and where the errors are larger than the model says, the intervals are widened.
  (With several rows per species: only for species without a measured row of the trait.)
  For the bundled birds with gaps that depend on body mass, the 95% intervals held 88% of the hidden
  values before and about 93% now, and are about 25% wider. In simulated data that follow the model,
  with 100 or 300 species, they are 3 to 10% wider and hold 94 to 97%. They can still be too narrow:
  they held 91 to 92.5% in tables of 300 to 1,000 species whose gaps depend steeply on a trait
  or whose traits have curved relations, and single traits can be lower (91% for the birds' tarsus length).
  The same goes for tables of about 60 species with such gaps, and for gaps in whole groups of species.
  Filled values and the joint draws of `multi_impute()` do not change (#379).

- `safety_floor = TRUE` (off by default) now uses the trait average only where it has a smaller error than
  the model on the validation cells. For binary and categorical traits it compares predicted
  probabilities, and the difference must be larger than its standard error. Before, it
  counted right and wrong classes, and a tie in a small set of cells chose the average, so
  a good fill was sometimes replaced. With the joint model, this lowered the accuracy of the
  birds' lifestyle by 17 to 27 percentage points in 8 of 120 data sets (300 species, 30% gaps). With the new rule
  one of 40 such data sets lost more than 10 points (13), and three of 40 with 100 species did.
  In 2,000 other data sets with tree signal or related traits, the floor lowered the accuracy
  of binary and categorical traits by 0.2 percentage points on average (before 2.5). The new rule has a small
  cost where nothing predicts a trait, because the old rule used the average more often there: binary
  traits were filled 0.4 to 1.1 percentage points less accurately, and the error of numeric traits rose by up
  to 0.2%. Results with the default `safety_floor = FALSE` do not change.
  `options(pigauto.safety_floor_rule = "old")` brings the old rule back.

  With several rows per species, a two-class, ordered or categorical trait whose class never differs
  between the rows of a species is fitted as one value per species. This also holds for the zero / not
  zero part of a zero-heavy count. All other rows of a species then get its seen class with near
  certainty, so it is done only when at least 20 species have two or more measured rows.

- `multi_impute_trees(share_gnn = TRUE)` now says which tips differ when the trees or the
  reference tree do not share the same species. Before, it stopped with an unclear error such
  as "subscript out of bounds". With one trait it could also run when a tree had extra tips.
  Use `share_gnn = FALSE` for such trees.

- `evaluate_imputation()`, and so `impute(n_imputations = ...)$evaluation`, now scores binary and
  categorical traits and compositions (except `rmse_clr`) from the averages that `predict()` returns. Before, it
  averaged several draws on another scale, so it could score another class than the one you got.
  For binary and categorical traits we saw a difference only when the network had some weight. In
  four simulated examples accuracy stayed the same and the Brier score changed by at most 0.001.
  The error of composition shares changed by up to 0.003 in three simulated examples.
  Scores of a single prediction (`n_imputations = 1`, the default) do not change (#379).

- `read_tree()` now reads NEXUS files with the NEXUS reader. Before, some NEXUS files were read
  as Newick and returned the wrong number of trees without an error.

- `build_phylo_graph()` now stops with a clear message when `k_eigen` or `sigma_mult` is not a
  valid number. Before, values such as `k_eigen = 1.5` or a negative `sigma_mult` were
  accepted.

- Building the phylogenetic graph is faster for large trees. The results are the same.

- `m_per_tree` in `multi_impute_trees()`, `pmm_K` in `predict()` and `top_n` in
  `suggest_next_observation()` must now be whole numbers. Before, values such as 1.9 were cut
  to 1 without a message.

- `read_traits()` now stops with a clear message when a species name is missing or blank.
  Before, a row with a blank name was kept.

- `check_pigauto(gnn = TRUE)` no longer reports a missing torch runtime as an error when no
  cell needs imputation.

- With `gnn = FALSE`, `impute()` no longer prints a list of zero gates. With `gnn = TRUE` it says
  what a gate is. Printed results for tables with several rows per species now also show the
  number of rows (#318).

- A zero-inflated count is now filled with 0 where zero is the more likely outcome. Before, the
  filled value was the probability of a non-zero count times the size of the count, rounded. With
  large counts this gave 1 or more even where the probability was only a few percent, so clades in
  which every measured count was zero got small counts. In 720 simulated data sets with such a
  clade (120 or 300 species), 58% of its gaps were filled above zero. The change has a cost where
  zeros are scattered over the tree: in 480 simulated data sets of that kind (200 species), 31% of the
  true non-zero counts are now filled with 0 (before 1%), the squared error (RMSE) rose by about 7%, and
  the absolute error fell by about 15%. The filled values are therefore too low on average.
  A new entry, `prediction$expected_counts`, has the earlier product without rounding. It is closer to a
  mean, but it is also too low when the counts are very skewed (see `?predict.pigauto_fit`). The probabilities, `$se` and the intervals did not change (#379).
  A fit saved by 0.13.0 keeps the old rule, so `predict()` still gives the values it gave before.

- `cross_validate(holdout = "clade")` now makes folds of similar size. Before, five folds of the
  300 bundled birds held 3, 9, 12, 56 and 220 species. They now hold about 60 each. pigauto cuts the
  tree into many complete clades, each at most half as large as a fold, and hides several of them
  together. Other seeds now give other folds. Results of this function change, and because the
  hidden clades are smaller than the largest ones before, the scores can look better. The
  printout shows the species per fold and also the interval coverage when every value counts
  equally (`$coverage_summary`). `$fold_assignments` says which species were hidden as one clade
  (reported by Ayumi Mizuno, #387).

- `impute()`, `multi_impute()` and `check_pigauto()` now say when a continuous trait is not log-transformed only
  because of one or a few zero or negative values (up to 5% of the values), and name the species.
  In one test with the bundled birds (60 body masses hidden, `interval_method = "se"`), one zero
  body mass widened the median 95% interval from 31 g to
  3,463 g without a message. The transformation itself does not change (reported by Ayumi Mizuno,
  #387).

- `impute()` now says when filled values of a trait have lower limits below zero although all, or
  nearly all, of its measured values are positive. This can happen with `log_transform = FALSE`,
  or when a zero prevents the log transformation. The limits do not change (suggested by Ayumi
  Mizuno, #387).

- When filled values are far from measured relatives, the printed result now mentions
  `interval_method = "se"`, if that option can be used. Trees of more than 2,000 species, for which
  pigauto does not check the distances, now get a short note instead of nothing (reported by Ayumi
  Mizuno, #387).

- The website home page shows the numbers of this version in its example, gives those of 0.13.0 too, and says
  why the first tutorial gets another prediction for the same bird (#379).

- The help page of `fit_pigauto()` lost text after some percent signs. It is complete again.

- `cross_validate(interval_method = "se")` stopped with "numbers of columns of arguments do not
  match" when some folds used the SE interval and others the conformal one. The coverage tables
  now always have a column `interval_method`, and `coverage_summary` has one row per trait and
  method.

- A split made by hand could hide the zero/non-zero part of a zero-inflated count and leave its
  size in the training data, and the count was then scored as if it had been hidden.
  `fit_pigauto()` now refuses splits that hide only some of the columns of a class, a composition
  or a zero-inflated count, and `evaluate()` and `evaluate_imputation()` refuse to score such
  cells.

- `val_rmse` and `test_rmse` of a fit without the network subtracted 0/1 from a log-odds value for
  binary, categorical and zero-inflated traits, so they changed with the order of the factor
  levels. These traits are now compared as probabilities. Values for tables of numeric traits are
  unchanged. `?fit_pigauto` says what the two numbers mean.

- Very large seeds, up to `.Machine$integer.max`, stopped some fits with "supplied seed is not a
  valid integer".

- Counts with decimals were rounded to whole numbers for scoring when they were large (about half
  a million or more). Only rounding error is removed now.

- Covariates are matched to species by name when their row names are species called "1", "2", ...
  and were given as text. Before, such names were taken for row numbers and the rows were paired
  by position, so a trait table in another order gave species the wrong covariates without a
  warning. Such names can also be row numbers, which `model.matrix()` and `as.matrix()` keep. If the
  two readings give different pairs, a warning says so, and with `species_col` it is an error: add
  the species column to `covariates`. Tables with only automatic row numbers are still paired by
  position, and a warning now says when the row numbers show another order.

- With several rows per species, covariate rows are paired by row name if both tables have the
  same row names, given as text. A warning says when a species has more covariate rows than trait
  rows.

- `impute()` and `check_pigauto()` say so when `traits` has no row names of its own and its row
  numbers were taken as species names.

- Covariates and measurements are standardised whatever their units. Before, a covariate with an
  SD below 1e-12 was treated as constant. A covariate with the same value in every row is not
  used, and a warning names it.

- Species identifiers that are large numbers, such as 100000, now also match in the covariate
  table and in integer row names.

- `read_traits()` keeps the column names of a CSV file as they are (`"body mass"`, not
  `body.mass`) and stops if a name is used twice. If your script used the changed names, use the
  names in the file.

- With the joint model and several rows per species, the held-out cells no
  longer depend on the order of the tree tips or of the species. The order of the rows within a
  species still matters. Scores and intervals of such fits change; filled values do not.

- The README, articles and help now describe both models: the joint model predicts single
  rows of a species from covariates without the network (classes and zero-heavy counts too, see above), and its multiple
  imputations may be pooled for the same tables as posterior draws, with less testing behind them.

- `evaluate_imputation()` stops when the row names show that the truth is in another order than
  the predictions; before, it compared them by position without a word. `plot_uncertainty()`
  matches the truth by row name also when the species are called "1", "2", ... `fit_baseline()`
  refuses splits that hide only part of a class, a composition or a zero-inflated count.

# pigauto 0.13.0

- When the gaps in one numeric trait depend on another measured trait, filled values could be
  shifted to one side, most of all when related species are not alike. pigauto took the average
  of each trait from its own measured species, which are then not a fair sample. It now estimates
  the averages of all traits together. In simulations with 300 species and a weak tree signal the shift fell from
  0.22 to 0.03 SD with `predict_method = "exact"`, and from 0.25 to 0.09 SD with the default,
  which still uses the simpler method for some traits. With 100 species it was larger: from
  0.51 to 0.30 SD with the default. Filled numeric values and their standard
  errors change a little for most data sets. In 200 simulated settings, none became more than 1%
  less accurate. `options(pigauto.joint_mean = FALSE)` brings back the earlier averages (#379).

- Messages about species that are not in the tree now name up to five of them, not only count
  them, and `check_pigauto()` prints the names. A new article,
  [Match species names before imputation](https://itchyshin.github.io/pigauto/articles/species-names.html),
  shows how to pair table and tree names with prepR4pcm, which pigauto does not require.

- Probabilities of two-class and categorical traits, and the probability that a zero-inflated
  count is not zero, are no longer held between about 0.21 and 0.79. A trait that 4% of the
  species have, without a link to the tree, got an average probability of 24% when the table also
  had a numeric trait. It now gets 4%. A zero-inflated count in a group where every measured count
  is zero was filled with 8 in one example, and is now filled with 0. In 6,600 simulated data sets
  with one row per species the error of the probabilities (Brier score) fell from 0.214 to 0.184,
  and the filled class was as often right as before. Two kinds of trait without a link to the tree
  became slightly worse: two-class traits with equal classes, and counts with 30% zeros (about 3%
  more error on the log scale). `options(pigauto.binary_decode = "probit")` brings back the
  earlier rule (#379).

- With several rows per species, pigauto now uses the share of each class among the rows of a
  species, and no longer only the most frequent class. How sure it is about the missing rows of a
  measured species depends on how often rows of one species agree in your table. When rows were
  split evenly, the order of the factor levels used to decide the class. It no longer does. In 7,680
  simulated data sets the probabilities became more accurate for every type of trait we tried, and
  no setting became clearly worse. If no species has two measured rows, pigauto cannot learn how
  much rows agree. The probabilities were then a little worse when rows of one species almost always
  agreed, and better otherwise. The option above also brings back the earlier rule here (#379).

- A table whose only trait is a two-class, categorical or zero-inflated one did not use the
  measured rows of a species to fill its other rows. It does now: in 3,840 simulated data sets
  the filled class of a two-class trait was right in 78% of these rows, before in 59%. For counts with many
  zeros that do not follow the tree, fills for unmeasured species had 3% more error on the log
  scale and 2% less on the count scale. In tables with one discrete trait,
  species very far from every measured species got a probability of 1% or equal probabilities.
  They now get the overall share (#379).

- A trait that is constant among the measured species no longer changes the filled values of
  the other numeric traits. pigauto estimates one strength of the tree signal for all traits
  together, and a constant trait pushed it to its upper limit. In one simulated example the
  fills moved by up to 0.9 SD (#379).

- Branches of length zero no longer make the results depend on the unit of the branch lengths.
  Trees in small units, such as a total height of 1, changed very little. With a height of 100,
  fills could move by up to 0.8 SD or use the simpler method (#379).

- `evaluate()`, `summary()` and `pigauto_report()` now stop when `data` does not match the fit
  (other traits, rows or scaling), and the report also stops when the test cells trained the
  model. `evaluate_imputation()` no longer counts cells without a prediction, and warns when
  yes/no predictions look like probabilities, because it reads log-odds (#379).

- `make_missing_splits(mechanism = "MAR_phylo")` now stops when rows have no species names. With
  several rows per species it made random gaps, not whole clades. `build_phylo_graph()` no
  longer uses a cache file made from another tree. `plot_comparison()` now treats small values
  as better for the three composition scores (#379).

- `impute()` warns about levels of a categorical trait that no row has. Such a level still gets
  a share of the probability, which makes the other classes look less likely. The help page of `multi_impute()` says that runs with
  neighbouring seeds share draws (#379).

- Filled classes of an ordinal trait no longer depend on the order of its levels (with the default
  `gnn = FALSE`; with the network, another order can still change some of them). pigauto used
  fixed cut-points that gave the classes unequal starting probabilities, so writing the same
  levels from high to low changed 28% of the filled classes in one example with the bundled
  bird data. The cut-points now follow the class frequencies in the measured species, so
  filled ordinal classes can differ from those of earlier versions.

  In five simulated settings (200 data sets each) accuracy rose by 0.3 to 7.5 percentage
  points. For the bundled bird trait `Migration` it fell from 78.4% to 77.7%, and the average
  distance from the true class rose from 0.29 to 0.31 levels. With the levels reversed, the old
  version had an accuracy of 70.7% and a distance of 0.34. A class that no measured species has
  is never filled in (reported by Ayumi Mizuno, #379).

- `impute()` with `species_col` and one row per species no longer pairs covariates with the
  wrong species. A covariate table whose text row names match neither the species nor the row
  names of `traits` (for example, spaces where the species names have underscores) now stops
  with an error. Before, pigauto paired its rows with the traits
  by position and gave no warning. In one example this raised the error of the filled values
  from 0.23 to 4.70. A covariate table without names must now have exactly one row for each
  row of `traits`. Before, extra rows were dropped silently, which could shift the rest.
  `check_pigauto()` reports both problems as errors (reported by Ayumi Mizuno, #379).
  Rows paired by position now give a warning when the row names of `covariates` are numbers out
  of order (as after sorting) or, with several rows per species, names that `traits` does not
  have.

- `evaluate()` now stops if the test cells you supply include values that trained the model.
  Before, it scored them without a warning, so the model looked more accurate than it is. The
  default scores do not change. `cross_validate()` now needs at least three folds: with two
  folds and single values hidden, no values were left for training (#379).

- `preprocess_traits()` and `impute()` now stop, and name the trait, when a zero-inflated count
  is negative, when two traits have the same name, or when a value is infinite. A 0/1 trait
  declared as binary keeps its values when only one of the two classes was measured (#379).

- Interval coverage from `cross_validate()` counts a count or ordinal value on the edge of its
  interval as inside, and leaves out values without a usable interval (#379).

- `predict()` with `n_imputations` above 1 no longer counts the uncertainty of the baseline
  twice. The `se` values of continuous, count, ordinal and proportion traits are now smaller:
  they were up to about 40% too large. Results with one draw do not change (#379).

- `multi_impute_trees()` with a `seed` and `m_per_tree` above 1 no longer uses the same random
  numbers for different trees. The same seed now gives different data sets from the second
  tree on. The first tree, and `m_per_tree = 1`, give the same results as before (#379).

- For a proportion, an interval that reaches 0.001 or 0.999 now extends to 0 or 1. pigauto
  stores a measured 0 or 1 as these values, so the interval used to miss it by a tiny amount.
  Filled values do not change (#379).

- Estimates of lambda can now go up to 0.999. The limit was 0.99 for the lambda that traits
  share and for fits with covariates, and 0.995 for a trait's own lambda. When the true
  lambda was close to 1 and the tree had very short tip branches, the old limit made standard
  errors too small.

  In simulated data with a lambda of 1 and different groups missing for each trait (nine
  settings), the filled value plus or minus 1.96 standard errors now covers 94.6% of the
  missing values, against 90.7% before. With scattered gaps (five settings) coverage went from
  95.9% to 94.3%: the intervals were slightly too wide and are now slightly too narrow. These
  settings had 100 to 1,000 species. With 20 species and scattered gaps the intervals were
  already too narrow, and coverage fell a little further, from 93.2% to 92.1%. With a lambda
  of 0.7 or less, and in the bundled bird data, coverage hardly changed. Default conformal
  intervals hardly change on average.

  The limit also applies to binary, ordinal, categorical and zero-inflated count traits. In
  our simulations with 300 species their accuracy hardly changed. The `"cv"` and `"bayes"`
  ways of choosing lambda keep their own ranges.

  If two species have no distance between them on the tree but really differ, the standard
  error for a missing value in one of them is now smaller than before, so it can be much too
  small.

- Traits predicted one at a time now use their own lambda in full. pigauto rounded it to three
  decimals when it looked up a stored matrix, so two traits with very similar lambdas shared
  one matrix. With the old limit this moved the standard errors of such traits by 3% at most
  in our simulations.

- New option `interval_method = "se"` in `impute()` and `fit_pigauto()`. It makes the 95%
  intervals from the filled value plus or minus 1.96 standard errors, so they are wider for
  species with few measured relatives. The default is still the conformal interval, and
  results without the option do not change. The option applies to continuous traits with one
  row per species, no covariates and `gnn = FALSE`. Other traits and fits keep the conformal
  interval, and `prediction$interval_method` says which rule each trait got.

  In the bundled bird data with 30% of the values hidden, these intervals covered 92% of the
  hidden values when all traits were missing for whole groups of species, against 69% for the
  default. With scattered gaps they covered 96% (default 98%) and were about 40% narrower.
  They can still be too narrow: 82% for species far from measured relatives in the
  whole-group gaps (default 46%). In simulated data with a lambda of 1 and different groups
  missing for each trait, coverage was 85% to 95%, and it was 81% when the missing groups had
  evolved twice as fast as the rest.

- Standard errors from the exact joint route were usually too small when values were
  missing. This is now fixed. The route estimates how much the traits vary and how they vary
  together, and that estimate left out the covariance between species with missing values.
  With 30% missing and a lambda of 1 it was about 0.7 of the right value in simulated data,
  and correlations between traits were too weak. It is now a maximum-likelihood estimate with
  a small pull towards uncorrelated traits, which protects traits with few measured values.

  In simulated data (300 species, three continuous traits, about 30% missing, 60 datasets in
  each of eight settings), the filled value plus or minus 1.96 standard errors covered 89% to
  96% of the missing values, against 83% to 94% before. The lowest figures, 89% in two
  settings, are for whole groups of missing relatives, so these standard errors can still be too
  small. For a trait with only three measured values coverage was 74% to 83%, against 60% to
  79% before, but in three settings with a lambda of 0.5 it was 0.5 to 2.5
  points lower. Filled values are closer to the
  truth when traits are correlated. When they are not, squared error rose by 1% or less in
  these eight settings, and by up to 10% for a trait with ten or fewer measured values.

  The default conformal intervals also change. In 5,940 simulated fits they became up to 6%
  narrower, and coverage changed by -1.9 to +0.3 percentage points across 39 settings. The
  losses were 0.6 to 1.9 points with 100 species and at most 1.2 points with 300 or more. The
  largest loss (84.3% to 82.5%, 100 species with every trait missing for whole groups) was more
  than our preset limit of 1 point. Pooled slopes from
  posterior draws do not use this route and are unchanged.

  Filled values and `pred$se` change for tables where this route is used and values are
  missing. The per-column route does not change. The baseline fit takes longer: about 6
  seconds instead of 1 for the 300-species bird data with seven traits.

- `predict()` with `n_imputations > 1` now returns compositions (`multi_proportion`
  traits). Before, `pred$probabilities` had no entry for the composition and
  `pred$imputed` had no component columns, so `impute(n_imputations > 1)` left the
  missing components as `NA` in `$completed`. No filled value was wrong: the cells were
  empty. The pooled composition is the mean of the decoded draws, as for categorical
  probabilities, so it is non-negative and each row sums to 1. Fits with
  `n_imputations = 1`, other trait types and the datasets from `multi_impute()` are unchanged.

- A larger test of pooled slopes (4,000 new datasets in each of six settings, with lambda
  estimated in the regression) met our criteria in four settings, all with a lambda of 0.5. With a
  lambda of 0.9 the slope was 1.2% too small with 300 species (failed, on bias only) and 0.3% too
  small with 1,000 (too close to call). The settings had 300 to 1,000 species, two continuous
  traits, 30% missing and simulated Brownian-type evolution; other data are untested, and at a
  lambda of 1 pooled slopes remain slightly too small. Fixing lambda at 1 in the regression failed
  even with no values missing, so estimate it. Pooling stays experimental and every safeguard is
  unchanged. See the [results](https://itchyshin.github.io/pigauto/articles/validation-results.html#pooled-slope-december).

- The website now explains why the regression failed with no values missing in
  four of our eight tests of pooled slopes. The test assumed the strongest
  phylogenetic signal (Pagel's lambda of 1) when it was 0.5. With lambda
  estimated, coverage on the complete data was 93% to 96% in the three settings
  we fitted again. The regression tutorial now recommends estimating
  lambda.

- With `gnn = TRUE`, the probabilities in `pred$probabilities` for binary and
  zero-inflated count traits had no species names, and `pred$imputed_latent` had no
  column names when the table had a group of proportions that sum to one. Both now carry
  the same names as with `gnn = FALSE`. For tables with repeated rows per species the
  probabilities of these two trait types are now named too (with the species names, as
  for categorical traits). The values are unchanged.

- If the network gives non-finite output on an Apple Metal device, the error message now
  also suggests `options(pigauto.device = "cpu")`. Messages on other devices are unchanged.
  We saw such output with torch 0.17.0 on an M1 Ultra, also for plain torch tensors, so
  the cause is probably outside pigauto.

- New `far_from_relatives()` lists the filled values of continuous traits with their
  distance to the nearest measured relatives, and marks those that are unusually far. The
  printed result says how many are marked. In simulations with strong phylogenetic signal
  and whole groups of species missing, about two thirds of the values were marked, and
  their 95% intervals held the true value 57% of the time (87% for the others). With
  weaker signal (Pagel's lambda 0.5) the marks were false alarms. A value without a mark
  is not shown to be safe. Predictions and intervals are unchanged.

- Several messages are clearer. For a tree tip with no row, the message says how to get
  values for it. When a covariate has gaps, the error names the column and says what to do.
  A very small share of filled cells prints as "<0.1%", not "0.0%". Reports and help pages
  say "input check" in place of "preflight".

- The website has ten new pages: an overview, a roadmap, how to check your own
  predictions, covariates, repeated measurements, a full route from a table with
  gaps to a Methods paragraph, more models for completed data sets, what to measure
  next, how pigauto works, and test results for large trees. Several long pages
  are now shorter, and the menu groups them by task.

- Three plots are easier to read. `plot_missingness()` writes trait names
  horizontally when they fit, and its key no longer covers cells. In
  `plot(pred, type = "intervals")` the supplied values are black crosses, not
  small red dots, and there is a key. Long axis numbers no longer run into the
  axis title.

- Blank text cells now give a warning. R reads a blank in a text column of a CSV
  file as a class of its own, so such gaps were counted as measured and never
  filled. The warning names the columns and says how to read the file.
  Predictions are unchanged.

- `read_traits()` now always returns a plain data frame. Given a tibble, it
  returned one, and the species names were lost as soon as columns were selected.

- `plot(pred, type = "scatter")` now draws the conformal interval of each point.
  Before, one shaded band used the interval width of a single middle point for
  all of them, so a value outside its own interval could look covered.

- When there are too few measured values for the number of covariate columns, the
  warning now says that every species without a measured value got the same
  average of the measured values, without using the tree. Before, it only said that the covariates were not used.

- `impute()` now gives one plain warning when `covariates` are not used with
  `gnn = FALSE`. It names the traits and says what to do. Predictions are
  unchanged.

- `species_col` with one row per species now works exactly like row names.
  Before, it switched on repeated-measurement mode, so
  `suggest_next_observation()` and `multi_impute(draws_method = "posterior")`
  stopped with an error. Tables with repeated
  species are treated as before.

- `suggest_next_observation(method = "one_at_a_time")` picks the best species to
  measure, treats it as measured, and scores the rest again, so the list does
  not fill up with close relatives. The default, `"ranked"`, is unchanged.

- New opt-in `calibrate_probabilities = TRUE` (in `impute()` or
  `fit_pigauto()`) rescales binary and categorical probabilities using the
  validation cells. Without it they can stay far from 0 and 1. Default off.
  `multi_impute()` forwards it, but draws for discrete traits remain
  diagnostic only and are not valid for downstream inference.

- New `trait_signal()` estimates phylogenetic signal for continuous and binary
  traits before you impute.

- `plot(pred, data = )` now matches observed values to predictions by species
  (row names, or the column named by the new `species_col` argument), not by row
  position. Before, a table in any other order than the tree's tips was drawn
  with mismatched pairs.

- `multi_impute_analysis(seed = )` no longer changes the caller's random-number
  state. Before, a supplied seed replaced it, so later random draws in the same
  session repeated across runs. Results for a given seed are unchanged.

## Corrected results

- The standard error of the per-column baseline (`pred$se`) now allows for the
  relatedness of the species, as the reference calculation already did. This
  affects tables with two or more jointly modelled traits when the automatic
  rule picks the per-column route. Before, these standard errors were usually
  too small: in 30 simulated datasets of 36 to 40 species, the mean plus or minus
  1.96 standard errors covered 82% of the hidden values, against 92% now.
  Imputed means of numeric traits on this route do not change. Probabilities for
  binary, zero-inflated and categorical traits can move a little (by up to 0.044
  in our tests, with no change of class), and predictions on the exact route by
  up to about 0.01 standard deviations. Conformal intervals do not use this
  standard error directly.

- A numeric or integer 0/1 column declared with
  `trait_types = c(b = "binary")` is now completed as 0/1 and keeps its class.
  Before, `impute()` and `multi_impute()` returned 1/2 for a numeric column and
  stopped with an error for an integer one. Factor and logical columns were
  not affected. If you used a numeric 0/1 column this way, rerun the
  imputation.
- A partly observed `multi_proportion` row now sums to 1 after completion. The
  observed components are kept, and the missing ones share what is left in the
  proportions the model predicts. If the observed ones already sum to 1 or
  slightly more (up to 1.01), the missing ones are 0. Before, row sums could miss 1 by more than 10 per cent.
  A partly observed row with a negative component, or whose observed components
  sum to more than 1.01, now stops with an error, as complete rows already did.
- `impute()` no longer stops with "infinite or missing values in 'x'" when an
  ordered factor has 10 or more levels and the data hold another trait.
- `fit_baseline()` and `fit_pigauto()` now match species by name when the tree
  lists its tips in a different order from the tree given to
  `preprocess_traits()`. Before, two or more joint traits silently got wrong
  values, and a GNN fit used the wrong neighbours. `impute()` was not affected.
  `multi_impute_trees()` with the default `share_gnn = TRUE` was affected when
  the trees list their tips in different orders, as the bundled `trees300` does.
  Rerun those analyses.
- `multi_obs_aggregation = "soft"` now keeps the class proportions of the other
  binary traits when it fits a categorical trait.
- For `zi_count` traits, the magnitude is no longer scored at observed zero
  counts, and gate calibration now includes those zeros. This affects fits with
  `gnn = TRUE` or `safety_floor = TRUE`. With `conformal_split_val = TRUE`, the
  calibration and conformal rows are now separate, as documented.
- Diagnostic draws (`draws_method = "conformal"`) for count and ordinal traits
  are centred on the unrounded prediction, as the help page says. Before, they
  were centred on the rounded value.
- `plot_uncertainty()` matches a row-named `truth` table by species, not by row
  position.
- `pull_gbif_centroids()` returns `NA` for a name that GBIF matches only to a
  higher rank. Before, it averaged the records of the whole genus or family.
  Delete cached results for such names before you rerun.
- `pull_worldclim_per_species()` no longer stores `NA` permanently for a
  species whose GBIF file does not exist yet.
  Run it once with `refresh_cache = TRUE` to replace
  such entries from older versions.

## Random-number streams

- `multi_impute_trees()`, `multi_impute(draws_method = "posterior")` with
  `posterior_control$seed`, and `fit_baseline()` no longer change the caller's
  random-number state when given a seed.
- Repeated `predict(fit, n_imputations = )` calls on an unseeded
  `gnn = FALSE` fit now give different draws.

## Smaller fixes

- The effective sample size of long posterior chains is no longer `NA`. An
  integer overflow caused it.
- `pull_gbif_centroids()` accepts GBIF result pages that lack some optional
  columns, and the WorldClim download uses the current address.
- `plot_comparison()` has clearer titles and legend, and separates better from
  worse with line type as well as colour.
- `make_missing_splits()` returns an empty test index, not `NA`, when the
  holdout is too small to hold out a cell.
- `fit_baseline()` stops on a `model` other than `"BM"` or `"OU"`, and its help
  says that `"OU"` is still fitted as Brownian motion.

- The documentation now gives the covariance estimate that the exact joint route uses, and the
  conditions for `interval_method = "se"`. It corrects the statement that `evaluate()` reports
  coverage for those intervals, updates the printed README example, and corrects advice on
  finding results by name and on intervals for zero-inflated counts. The tutorial on repeated
  measurements says when the intervals are too narrow for species without any measured row
  (reported by Ayumi Mizuno, #379).

# pigauto 0.12.0

- Set `options(pigauto.device = "cpu")` to run optional GNN fitting and
  prediction on the CPU on systems with Torch accelerator errors.

## Observation-level uncertainty and explicit MI routing

- Repeated-observation predictions (`species_col`) now return `NA` for
  numeric SEs and all latent SEs, rather than copying species-summary
  uncertainty onto individual records. Baseline `coverage_95` is therefore
  `NA`. Probability-based binary/categorical scores and conformal prediction
  bounds remain available. Printed results explain the limitation (#315).
- `multi_impute(draws_method = "auto")` now stops when posterior MI is
  unsupported instead of returning non-poolable conformal diagnostics.
  Diagnostic draws remain available by explicit request. For repeated
  observations they stop when a required numeric draw scale is unavailable.
- The MI guide separates posterior predictive intervals for missing values
  from Rubin-pooled confidence intervals for downstream coefficients and
  explains the current repeated-observation limitation. This release does
  not add a repeated-observation posterior sampler.

# pigauto 0.11.2

## Cross-validation by species and clade

- `cross_validate()` supports whole-species and rooted-clade holdouts, in addition to the existing cell-level folds. Grouped folds recompute trait scaling from training observations and report their species assignments.

## Check portability and visualisation

- The posterior-imputation tests tolerate small numerical differences across BLAS implementations, including Intel MKL.
- The visualisation article uses a mixed-trait example and explains the uses and limitations of conformal prediction intervals.

# pigauto 0.11.1

## GBIF lookup failures

- `pull_gbif_centroids()` stops on a failed GBIF name or occurrence request
  instead of caching a false no-match or an incomplete centroid. A failed
  refresh leaves any existing cache entry unchanged. An absent `basisOfRecord`
  column no longer discards the stored occurrence points.

## Ordinal level declarations on every entry point

- `impute()`, `multi_impute()`, `multi_impute_trees()`, `check_pigauto()` and
  `preprocess_traits()` gain an `ordinal_levels` argument with the same
  semantics as `read_traits()`: named columns are coerced to ordered factors
  with exactly the declared levels before type detection, so character
  columns impute as ordered traits without constructing the factor by hand
  (ordinal for three or more declared levels; binary, order preserved, for
  exactly two).
  Observed values absent from a declaration remain an error, and
  `check_pigauto()` reports an invalid declaration instead of throwing.
- Declaring `trait_types = c(x = "ordinal")` on a column that is not an
  ordered factor now explains that a type label cannot supply the level
  order and points at `ordinal_levels`.

## Issue review: input, evaluation and missingness

- Factor and redundant covariates use a full-rank observed-row design for
  lambda estimation and baseline prediction; the GNN encoding is unchanged.
- `predict()` rejects unused arguments instead of silently ignoring them.
- CRAN 0.11.0 users are directed to `evaluate(fit)` for held-out scoring.
  The evaluation argument is available in 0.11.1.
- `read_traits(ordinal_levels = list(...))` accepts explicit ecological level
  orders and rejects observed values omitted from those declarations.
- Data-only species warnings distinguish exclusion from modeling from the
  unchanged rows retained by `impute()`.
- `plot_missingness()` shows trait summaries, observation matrices, tree-order
  maps and co-missingness. A worked visualisation article explains each view.
- Baseline-only HTML reports include offline held-out metric and conformal
  score charts. GNN report charts still require an internet connection.
- Multiple-imputation help distinguishes point prediction, draw scoring,
  posterior summaries, and the limits of downstream inference.


## New accessor: get_imputed_datasets()

`get_imputed_datasets(mi)` extracts the list of completed datasets from a
`pigauto_mi` object (`multi_impute()`, `multi_impute_analysis()`,
`multi_impute_trees()`), mirroring `completed_data()` for the single
completion returned by `impute()`. Its help page directs users to check
`mi$draws_method` before analysing the datasets.

# pigauto 0.11.0

## Example portability

The `plot.pigauto_fit()` example now follows the package default and fits without
the optional GNN runtime, while still demonstrating the gate and conformal plots.

The `compare_methods()` example now checks that torch and its Lantern runtime
can create a tensor before fitting the GNN. It reports a skip when the runtime
is unavailable, while `compare_methods()` keeps its documented
`gnn = TRUE` default.

## BirdTree example and retrieval guidance

The README and tutorials now identify `tree300` as a posterior sample tree and
describe how to obtain and cite BirdTree trees. The README clarifies that
BirdTree distributes Newick files and `read_tree()` also accepts NEXUS files.
The installed NOTICE
distinguishes the optional `megatrees` package licence from rights to the
underlying data, and the bundled `trees300` help documents its Ericson/Hackett
mixture. The simulation study was retired because it tested an earlier version with
other defaults. It remains in the repository's history but
is excluded from the public site, sitemap, and search index.

The package description no longer makes an unqualified claim that the current
release has been tested at 10,000 species. The historical scaling note below
now distinguishes the completed 9,993-species missingness study from the
v0.9.0 timing run, which stopped at 5,000 tips.

## New defaults: discrete traits get their own λ; safety gate and floor off

Two defaults change, and results change for anyone using the defaults.

First, binary, ordinal and categorical traits now get their own Pagel's
lambda in the baseline (on the liability scale; categorical traits through
their one-vs-rest fits). Before, categorical traits were held at lambda = 1 and
binary and ordinal traits at 1, or at the joint lambda shared with the
continuous traits on the "exact" route. The new argument
`discrete_lambda = c("estimate", "fixed_1")` (on `impute()`, `fit_pigauto()`
and `fit_baseline()`, and through `...` on `multi_impute()` and
`multi_impute_trees()`) defaults to `"estimate"` and is recorded in the fit's
`model_config`. Binary and ordinal lambdas appear in `$lambda_per_trait`; the
categorical one-vs-rest lambdas do not. The zero-inflated-count gate column
also gets its own lambda.

Second, `safety_floor` and `phylo_signal_gate` now default to `FALSE` in
`impute()` and `fit_pigauto()`. With lambda estimated, the gate and the floor
did not improve accuracy in any setting tested: at Pagel's lambda of 0 to 0.1
the old defaults were worse than predicting the mean (continuous zRMSE 1.01
against 0.89 to 0.91 with them off), and on the BIEN plant data (4,745
species) that the floor was built for, turning them off changed error by
-0.002 (SE 0.001). Fits
are also 3 to 6 times faster at n = 1,000.

To restore the previous behaviour, pass
`discrete_lambda = "fixed_1", safety_floor = TRUE, phylo_signal_gate = TRUE`.

Evidence (`docs/dev-log/discrete-lambda/README.md`; simulated Brownian-motion
and OU data, n = 100 to 1,000, plus AVONET300 and BIEN): estimating discrete
lambda alone added about 0.01 to 0.04 discrete accuracy at Pagel's lambda of 0.3 or
below; together with the gate and floor off the gain was 0.04 to 0.12, and on
the four-arm study's datasets binary and categorical accuracy matched or beat
BACE's. Costs: with lambda near 1 and n of 1,000 or more, accuracy -0.002 to
-0.005 and Brier score +0.010 to +0.016; on AVONET300's two categorical
traits, Brier +0.014 to +0.020 with accuracy unchanged or better. Ordinal
accuracy still trails BACE's at Pagel's lambda of 0.3 (0.38 against 0.44 at
n = 300).

## Documentation: `log_transform` and traits that are already logged

`?impute`, `?multi_impute`, `?multi_impute_trees`, `?preprocess_traits` and the
getting-started vignette now say that the default `log_transform = TRUE` logs
every all-positive continuous trait, so traits that are already on a log scale
are logged twice. Set `log_transform = FALSE` for such data. In a real-data
check on PanTHERIA (4,027 species, four already-logged traits, posterior
draws), the default shifted Rubin-pooled regression slopes by up to 3.9
standard errors of the complete-data slope, in a direction that depended on
which values were missing; with `FALSE` the largest shift was 1.8
(`docs/dev-log/mi-posterior/pantheria_logtf/`). No behaviour changes.

## `plot_comparison()` defaults match `evaluate()` / `compare_methods()`

`plot_comparison()` now defaults to `methods = c("baseline", "pigauto")`,
the labels that `evaluate()` and `compare_methods()` return. The previous
default (`BM_baseline`, `pigauto_GNN`) made
`plot_comparison(compare_methods(...))` error with no matching rows.

## New default residual prior for posterior draws (`residual_prior = "sep"`)

`multi_impute(draws_method = "posterior")` now puts a separation-strategy
prior on the residual covariance: half-Cauchy residual standard deviations
(scaled by each trait's observed SD) and a uniform (LKJ(1)) residual
correlation. Posterior draws change. To reproduce earlier results, pass
`posterior_control = list(residual_prior = "iw")`.

Why. The inverse-Wishart prior kept the residual covariance away from 0
and its correlation near 0 when traits are close to Brownian motion, which
attenuated a downstream relationship between correlated traits. In the
Rubin study simulation (continuous traits, 30% MCAR, 200 datasets per cell;
`docs/dev-log/arc/2026-10-02-rubin-pigauto-campaign.md` on branch
`arc/rubin-freq-bace`) at lambda = 1 and trait correlation 0.5, PGLS slope
coverage was:

| n | 100 | 300 | 1000 |
|---|---|---|---|
| `"iw"` (old default) | 0.955 | 0.875 | 0.750 |
| `"sep"` (new default) | 0.955 | 0.940 | 0.965 |
| frequentist MI | 0.955 | 0.920 | 0.935 |

Over all 18 cells (n 100 to 1000, lambda 0.3 to 1, correlation 0 or 0.5)
`"sep"` had 0 sampler errors and 0 unconverged fits in 3,600 (`"iw"`: 12
and 107), downstream coverage 0.925 to 0.975 and per-cell coverage 0.942 to
0.959. The #189 acceptance simulation (8,000 cells) passes both gates under
`"sep"` (`docs/dev-log/mi-posterior/sep_validation/`). Costs: at n = 100
with correlated traits the pooled slope is biased by about -0.02 at lambda 0.3
and 0.7 (coverage 0.96) and by -0.037 at lambda 1 (coverage 0.955), and fits
take about 5% more compute. These results come from this
campaign's design. A later registered assessment used eight different
Brownian-GLS slope regimes (n = 300 or 1,000; lambda = 0.5 or 1; trait
correlation 0.7; 30% MCAR or phylogenetic MAR; 500 replicates per regime).
Five regimes failed and three were indeterminate; empirical coverage ranged
from 86.2% to 95.2%, and no inferential scenario met the support criteria.
See the [registered results and limits](https://itchyshin.github.io/pigauto/articles/validation-results.html#inferential-results).
This does not negate posterior properness under the imputation model, nor show
that every use fails; it reports measured calibration only for the tested
regimes.

## New default: `multi_impute(draws_method = "auto")`

`multi_impute()` now defaults to `draws_method = "auto"`. It uses
`"posterior"` when every trait is continuous, there is one row per species,
and no `covariates` or `multi_proportion_groups` are given; these are proper
multiple imputations that `with_imputations()` and `pool_mi()` accept.
Otherwise it uses `"conformal"` and prints one line saying why and that
those draws cannot be pooled. `result$draws_method` records the choice. To
get the previous default, set `draws_method = "conformal"`.

Why. With the old default, a user who called `multi_impute()` and followed
the documented `with_imputations()` / `pool_mi()` route was stopped at the
last step, because conformal draws are refused for inference: in a
16-regime simulation of a phylogenetic regression slope they biased the
pooled slope towards zero by 0.20 to 0.46 with 0 to 17% interval coverage
(see the `draws_method` documentation). Note that the posterior sampler is
slower than conformal draws: about ten minutes per fit for 300 species and
four traits on one core.


## Breaking change: the GNN is off by default (`gnn = FALSE`)

`impute()`, `fit_pigauto()`, `multi_impute()` and `multi_impute_trees()` now
default to `gnn = FALSE`: they fit the calibrated phylogenetic baseline,
with its conformal intervals, and train no graph neural network. Results
from code that relied on the old default will change. To restore the
previous behaviour, pass `gnn = TRUE`.

Why. A rerun of the with/without-GNN campaign at the current baseline
defaults (`docs/dev-log/arc/2026-10-02-campaign-gnn-rerun.md`; Totoro,
200 cells, 20 seeds, single-observation data, 30% missing at random) found:

- GNN on was worse than GNN off in all ten data-set and size cells: 12 to
  23% higher continuous z-RMSE on the Brownian-motion, OU and AVONET300
  data and 1 to 2% on a low-signal simulation.
- Predicting from the baseline fit on all observed cells removed that loss
  but did not go below GNN off (AVONET300 -0.018, MCSE 0.011).
- GNN on took 122 to 496 s per fit against 1.4 to 24 s for GNN off
  (n = 100 to 1000, 4 threads).

What to know.

- Covariate use depends on the selected route. The GNN and its direct linear
  component use them when enabled; a selected covariate-aware per-column
  numeric BM route can also use them when `gnn = FALSE`. Joint MVN and
  threshold-joint routes omit covariates and emit a separate baseline warning.
  One-versus-rest categorical routes also omit them but do not trigger that
  warning themselves. In a mixed fit, another selected joint route can still
  trigger it. `predict_method = "per_column"` within a joint fit
  does not turn on covariate regression.
- `conformal_method = "mondrian"` needs the GNN; its error now says so.
- `multi_impute(draws_method = "mc_dropout")` and the
  `multi_impute_trees()` default draw from the baseline posterior when
  `gnn = FALSE`, with a message.
- `compare_methods()` and `simulate_benchmark()` gain a `gnn` argument
  that defaults to `TRUE`, so they keep comparing the baseline with the
  GNN-corrected model.
- No torch call is made with `gnn = FALSE`; torch is still in Imports.


## Multiple imputation with downstream models: docs and brms guard

- New article, "Multiple imputation and downstream models"
  (`vignettes/multiple-imputation.Rmd`): which `draws_method` can be pooled,
  and worked `multi_impute(draws_method = "posterior")` ->
  `with_imputations()` -> `pool_mi()` examples for nlme, lme4, glmmTMB,
  drmTMB and gllvmTMB, plus brms and MCMCglmm by posterior concatenation.
- `pool_mi()` now refuses `brmsfit` objects, as it already did for
  MCMCglmm, and points to `brms::brm_multiple()`. Previously a `brmsfit`
  fell through to `coef()` and `vcov()`, and `coef()` on a brmsfit does not
  return its fixed effects.
- brms was added to Suggests. The automatic drmTMB and gllvmTMB adapters
  remain available when those packages are installed, without requiring
  them as dependencies. Their real-package integration checks run from
  `script/cran-0.11-integration/`, outside the built package.
- `pool_mi()` now requires recognized drmTMB and gllvmTMB fits to report
  convergence code zero and a positive-definite Hessian, including when
  custom extractors are supplied. Workflow markers are caller-controlled
  metadata and do not authenticate a fit list.
- README: a "Defaults, and when to change them" section.
- Documentation fixes: `fit_pigauto()`'s `gate_method` default is
  `"cv_folds"` and `min_val_cells` defaults to 20; the help pages said
  `"single_split"` and 10.
- This documentation work preceded the default changes described above.
  The defaults audit behind it is in
  `docs/dev-log/defaults-audit/2026-10-02-defaults-audit.md`.

## New: `multi_impute(draws_method = "posterior")` for continuous traits

`multi_impute()` gains `draws_method = "posterior"`, which returns proper
Bayesian multiple imputations for continuous traits. It fits the
multivariate phylogenetic mixed model
`vec(Y) ~ N(1 mu', Sigma_P %x% R + Sigma_E %x% I_n)` on pigauto's latent
scale, with full phylogenetic and residual covariance matrices (so a separate
Pagel's lambda per trait) and MCMCglmm-style parameter-expanded priors. Each
of the `m` completed datasets is a draw from the posterior predictive
distribution of the missing cells, so imputation uncertainty is correlated
across tips and traits and includes parameter uncertainty. The sampler draws
the phylogenetic effects, trait means and missing cells as one block with a
sparse Cholesky factor of the Hadfield and Nakagawa (2010) node precision, so
cost grows roughly linearly in the number of species. Metropolis moves with
the effects integrated out keep it mixing near lambda = 0 and lambda = 1.

- New argument `posterior_control` (chains, burn-in, iterations, thinning,
  `keep_draws`, `param_uncertainty`, `seed`, `auto_extend`, `max_extend`).
- `mi$posterior` holds per-cell 95% posterior predictive intervals
  (`cell_interval`, computed from all kept draws, not from the `m`
  datasets), convergence diagnostics (`diagnostics`: rank-normalised split
  R-hat and bulk ESS; attribute `"converged"`), and the parameter draws
  (`params`). A warning is raised if the chains have not converged after
  any automatic extensions (next item).
- Automatic chain extension. When the chains fail the convergence rule (any
  split R-hat at least 1.05 or any bulk ESS at most 400), every chain
  continues from its saved sampler state and random-number state for another
  `n_iter` sweeps, up to `posterior_control$max_extend` times (default 3, so
  at most 4 times the default length), and the diagnostics are recomputed on
  all sweeps after burn-in. Burn-in is not repeated and the Metropolis step
  sizes stay as tuned in burn-in, so an extended chain is the same chain as
  one run longer from the start. The number of kept draws does not change:
  after `k` extensions they are every `thin * (k + 1)`-th sweep.
  `posterior_control$auto_extend = FALSE` turns this off. A fit that meets
  the rule first time is not extended; its draws and diagnostics are the
  same as with `auto_extend = FALSE`.
  `mi$posterior$diagnostics` records the extensions made (attribute
  `"n_extensions"`) and the sweeps after burn-in per chain
  (`"sweeps_per_chain"`); `print()` and the non-convergence warning report
  the extensions.
- The result can be passed to `with_imputations()`, and the fits it returns
  to `pool_mi()`; both now accept the provenance marker
  `"pigauto_posterior_mi_v1"` alongside `"pigauto_analysis_mi_v1"`. The
  draws come from a linear-Gaussian model of the imputed traits on the
  scale where they were imputed (the log scale
  for traits log-transformed by `log_transform`). They are proper for
  analyses that are linear in the imputed traits on that scale and whose
  variables are all among the imputed traits. Not covered: external
  covariates, because the imputation model does not contain them; nonlinear
  terms or interactions among imputed traits; and analysing a
  log-transformed trait on its raw scale.
- `posterior_control$param_uncertainty = "none"` (plug-in draws with the
  covariance matrices fixed at their posterior means, for validation only)
  returns the marker `"pigauto_posterior_plugin_diagnostic"`, which
  `with_imputations()` and `pool_mi()` refuse.
- Not supported (clear errors, raised before any MCMC is run):
  non-continuous traits, multiple observations per species (or any
  `species_col`), `covariates`, and input with no missing cells in the rows
  of `traits` (tree tips absent from `traits` do not count). The GNN is
  not used, and fitting arguments such as `gnn` and `epochs` are ignored
  with a message.

When this posterior method was introduced, the default draws method remained
`"conformal"`. The 0.11.0 default is now `"auto"`, which selects posterior
draws for eligible all-continuous data and otherwise falls back to conformal
prediction-diagnostic draws.

**Caveat for downstream inference with the other draws methods.** The
`"conformal"` and `"mc_dropout"` draws perturb missing cells around a point
prediction rather than drawing them jointly from their conditional
distribution given the observed data. In a 16-regime simulation of a
downstream phylogenetic regression (PGLS slope; branch
`arc/mi-gls-attenuation`, `docs/dev-log/mi-gls/results.md`), conformal
draws biased the pooled slope by -0.20 to -0.46, and the pooled 95%
intervals covered the truth in 0 to 17% of replicates, in all 16 regimes;
MC-dropout draws biased it by -0.03 to -0.38. For downstream inference, use
`draws_method = "posterior"` only when its documented eligibility conditions
are met (continuous traits, one row per species, and no covariates; see
[posterior-draw eligibility and limits](https://itchyshin.github.io/pigauto/articles/validation-results.html#inferential-results)).
This is a proper posterior-imputation procedure under its model, not evidence
that downstream frequentist coverage is calibrated in every setting. In the
later registered assessment, five of eight tested regimes failed and three
were indeterminate; no inferential scenario met support criteria.

## New default: `predict_method = "auto"` (cross-trait prediction, chosen per trait)

`impute()`, `fit_pigauto()` and `fit_baseline()` now default `predict_method` to `"auto"` (previously
`"per_column"`). `"auto"` fits the phylogenetic baseline two ways and keeps, for each trait, the one with the
lower error on that trait's validation cells:

- `"exact"`: the full cross-trait conditional of `vec(L) ~ MVN(0, Sigma x R(lambda_block))`, solved in sparse
  precision form (Hadfield & Nakagawa, 2010), with each trait centred at its phylogenetic GLS mean. It uses
  the other traits' observed values to predict a missing one.
- `"per_column"`: each trait predicted from its own observed values only (the previous default).

Validation error is squared error on the latent scale for continuous, count, proportion, ordinal and
zero-inflated magnitude traits, and log-loss for binary, zero-inflated gate and categorical traits. The unit of
validation is the held-out trait row (the species, in data with several observations per species). A trait
with at least 38 held-out rows, whose two candidate fits differ, splits its rows in two: one half chooses the
route and the other calibrates the gate and the conformal intervals, so no row does both. With fewer rows the
same rows do both, because a 95% conformal interval needs at least 19 calibration rows; when the two fits
agree (for example a single trait) no choice is made and every row calibrates. A trait with fewer than 5
validation cells, or a fit with no validation split, uses `"exact"`. The choice is recorded in
`fit$model_config$predict_method_by_trait`, and the final refit on all data reuses it (new `predict_route`
argument of `fit_baseline()`). `"exact"` and `"per_column"` remain available as explicit choices. In two
timings the `"auto"` baseline took about 1.4 to 1.5 times as long as a single baseline fit.

Measured against the previous default with the GNN off (18 core simulation cells, 200 seeds each, results
averaged over two cross-trait correlations): mean z-RMSE of the continuous-family traits falls by 3.1 to 6.6%
at true lambda 0.3 and by 6.1 to 9.4% at lambda 0.7. At lambda 1 it falls by 1.2% (100 species) and 0.3%
(300) and rises by 0.4% at 1,000 species. Mean discrete accuracy rises by 0.009 to 0.032 at lambda 0.3 and
0.7 and is unchanged (within 0.001) at lambda 1; no single scenario falls by more than 0.004. Interval
coverage of the continuous traits rises by 0.003 to 0.010 at lambda 0.3 and 0.7. At lambda 1 with 100
species, where the previous default already covered only 0.86 to 0.92 of cells, coverage falls by a further
0.006 to 0.018 (largest for the count and proportion traits); with 300 species it falls by at most 0.008.
The opt-in GNN-on arm of `impute()` was not re-benchmarked for this change.
Full benchmark detail is in the [commit-pinned round-four record](https://github.com/itchyshin/pigauto/blob/13bd3e61f5960ef18dcdb3824f7cc68076dae72f/docs/dev-log/exact-default/S5-benchmark-round4.md).

On 13 real-data cases (continuous traits, 5 seeds each, GNN off, no Monte Carlo error computed), z-RMSE falls
by 17 to 51% on AVONET and PanTHERIA and by 2.5% on AmphiBIO (2,000 species); the other seven cases change by
-0.9 to +0.8%, the largest rise on the full GlobTherm set (1,969 species). Evidence:
`docs/dev-log/exact-default/`.

Details:

- Under `"exact"`, discrete traits (binary, zero-inflated gate, ordinal) share the block lambda used for the
  whole joint fit instead of staying at lambda = 1; under `"per_column"` they still stay at 1.
- `"exact"` falls back to `"per_column"` above about 20,000 unknown cells (roughly 4,000 species with 5
  traits), for a numerically unusable Sigma, or with fewer than two joint traits. Under the default this is
  reported once per session with `message()`; an explicit `predict_method = "exact"` still warns.
  `model_config$predict_method_used` records the route that ran.
- Fixed: `em_iterations >= 1` silently ignored `predict_method` inside the threshold-joint and categorical EM
  loops; both now pass it through.
- A baseline rebuilt from stored lambdas (`fit_baseline(..., lambda_fixed = )`) now reproduces the original
  fit under `"exact"`, because the block lambda is stored with the per-trait values.

The route choice scores ordinal traits by squared error on the latent scale. Two alternatives, class error
rate and the log-probability of the true class, were tested on the 18 core simulation cells and both lowered
ordinal accuracy (on average by 0.002 and 0.019), so neither was adopted (`docs/dev-log/ordinal-route/`).

## Fix: ordinal path selection no longer offers label propagation

For each ordinal trait, the threshold-joint baseline picks between the threshold-joint fit and a per-column BM
fit on validation error. A third candidate, label propagation (added in May 2026), decoded the 0 to K-1 class
coding as 1 to K, so it ignored every observation in the lowest class. It has been removed. On the 18 core
simulation cells (GNN off, 200 seeds) ordinal accuracy changes by -0.002 to +0.007 (mean +0.001) and macro F1
by -0.009 to +0.002 (mean -0.004); no other trait changes. A version with the decoding fixed lowered ordinal
accuracy (mean -0.003) and was not kept. Evidence: `docs/dev-log/ordinal-route/`.

## Fix: full REML likelihood for Pagel's lambda (PR #191)

The profile likelihood used the REML variance divisor but dropped the REML
determinant term `0.5 * log(1' R(lambda)^-1 1)` (`0.5 * log|X' R^-1 X|`
with covariates), which biased the lambda estimate low at weak signal.
Measured at n = 300, 30% missing, 200 seeds: bias -0.061 -> -0.022 at true
lambda 0.3, and -0.038 -> -0.027 at 0.7; unchanged at lambda = 1. Prediction
error changes little (knowing the true lambda improves it by about 0.3%),
so this mainly makes the reported `lambda_per_trait` trustworthy.
`lambda_mode = "fixed_1"` is unaffected.

## Default flip: `lambda_mode = "estimate"`

`impute()`, `fit_pigauto()`, and `multi_impute()` now default `lambda_mode`
to `"estimate"` (previously `"fixed_1"`); `"fixed_1"`, `"cv"`, and `"bayes"`
remain available. `multi_impute()` gains an explicit `lambda_mode` argument
(previously only reachable via `...`). `multi_impute_trees()`'s per-tree
baseline refit now falls back to `"estimate"` (not `"fixed_1"`) when the
reference fit's `model_config$lambda_mode` is unset, so tree-specific
baselines estimate their own per-tree Pagel's lambda by default.

Under `lambda_mode = "estimate"`, each continuous-family (BM-eligible)
latent column gets its own per-trait Pagel's lambda via the existing
per-column ML estimator (`bm_impute_col(lambda = "estimate")`); discrete
traits (binary, categorical, zi gate, OVR synthetic columns) AND ordinal
stay at lambda = 1, unaffected by `lambda_mode` (see `fit_baseline()`'s
"Per-type lambda dispatch" details).

**This is a real change to default baseline numbers, not just a relabelling.**
Measured max abs difference in baseline `mu` of ~0.38 (z-scored latent
scale) between `lambda_mode = "fixed_1"` and `"estimate"` on a 2-trait,
40-tip smoke fixture, with the joint MVN baseline active on both sides
(`bl$path` reports `"joint_mvn"` for both) -- the joint solver itself now
estimates lambda, rather than falling back to the per-column path. See
the joint-solver lane reports under `docs/dev-log/lambda-default/` for
the estimation mechanism. Binary/ordinal/categorical/zi-gate columns are
unaffected: still threshold-joint / OVR, still lambda = 1 in every path.
The opt-in `predict_method = "exact"` / `joint_refine_iter > 0` paths use
the shared `lambda_block` only for cross-trait computations that need one
common phylogenetic correlation matrix; they never override an individual
discrete or ordinal column's own lambda = 1.

`fit$model_config` gains `lambda_per_trait` (named numeric per latent
column) and `lambda_block` (a single shared lambda used by the joint/exact
prediction paths, i.e. `predict_method = "exact"` or `joint_refine_iter >
0`, which need one common phylogenetic correlation matrix across traits
rather than per-trait values), sourced from `fit_baseline()`'s own
`$lambda_per_trait` / `$lambda_block`. `fit_baseline()` also gains
`lambda_fixed` (a named numeric vector), letting a caller rebuild a
baseline at previously-estimated per-trait lambda values instead of
re-running ML estimation -- the mechanism a future predict-time rebuild
would use. Columns not named in `lambda_fixed` default to lambda = 1, on
both the per-column and the joint MVN / threshold-joint paths.

**Covariate-aware baselines now estimate lambda too.** When
`data$covariates` is supplied, the per-column covariate path
(`bm_impute_col_with_cov()`) accepts a numeric lambda or `"estimate"`, so
`lambda_mode %in% c("estimate", "fixed_1")` reaches it and each
covariate-aware BM-eligible column gets its own estimated lambda.
`"cv"` / `"bayes"` are not supported there and fall back to lambda = 1
for BM-eligible columns, with a warning.

**`joint_solver = "rphylopars"` now runs `model = "lambda"` under
`lambda_mode = "estimate"`** (previously always `model = "BM"`), letting
Rphylopars estimate its own shared lambda instead of pigauto's in-house
per-trait estimator. Measured about 26x slower than `model = "BM"` on the
lane's benchmark datasets, with occasional explosive tip predictions on
small or weak-signal data; a plausibility guard (tip predictions more
than 10x the observed range) falls back to the in-house solver with a
warning when that happens. The same guard also now fires under
`lambda_mode = "fixed_1"` (`model = "BM"`), not just under `"estimate"`.

**`cross_validate()`, `compare_methods()`, `simulate_benchmark()`, and
`multi_impute_trees()` all inherit the new `"estimate"` default**, because
none of them pass an explicit `lambda_mode` to `fit_pigauto()` /
`fit_baseline()`. Known gap: `simulate_benchmark()` fits its own baseline
directly (`fit_baseline(pd, tree, splits = spl)`, always `"estimate"`)
and then passes it to `fit_pigauto(..., baseline = bl, ...)`; a
`lambda_mode` supplied through `simulate_benchmark(...)`'s `...` reaches
`fit_pigauto()` and is recorded in `fit$model_config$lambda_mode`, but
never reaches the already-fitted `bl`, so the recorded `lambda_mode` can
disagree with the baseline that was actually used.

**Known limitation.** `suggest_next_observation()` still scores candidate
observations' expected variance/entropy reduction using the tree's raw
phylogenetic correlation matrix (`fit$graph$R_phy`, lambda = 1); it does
not read the fit's own `model_config$lambda_per_trait`. Under the new
default the imputation baseline itself estimates lambda, so this
sampling-design helper and the baseline it is meant to complement can now
disagree on the phylogenetic correlation structure. Not changed in this
release.

## Earlier development changes included in 0.11.0

Local candidate after CRAN pigauto 0.10.0 (Date/Publication 2026-07-30).
No CRAN submission or public release is implied. The installed BACE bridge has
been removed for 0.11: BACE remains an in-tree comparator only, with no
`Suggests` dependency, export, or installed help page.

## Mondrian conformal on real data: the default stays `"split"`

The pre-registered real-data confirmation of `conformal_method = "mondrian"`
(`docs/dev-log/mondrian-realdata/`) ran on PanTHERIA (n = 4,027; random and
phylogenetically structured masks, 3 each), AVONET (n = 1,500; random mask, 3)
and FishBase (n = 10,484; structured mask, 1).
Rule verdict for the mondrian default: KEEP_SPLIT. The default remains `"split"`.

What the data showed, in every dataset and arm: Mondrian raises coverage in the
far (undersampled) stratum from about 0.92-0.93 to 0.94-0.96 by widening those
intervals, and narrows near-stratum intervals by about 20%, lowering near
coverage from 0.97-0.98 to 0.95-0.97 (pooled over traits). The pre-registered
rule failed on its near-stratum non-inferiority condition (Mondrian near
coverage no more than 2 points below split's), which failed for AVONET (pooled
near coverage 2.3 points below split's) and could not be demonstrated for
FishBase from its single mask (1.6 points below, p = 0.22); PanTHERIA passed.
`"mondrian"` remains available and opt-in. In the far stratum it raised
coverage in all 18 trait-by-arm rows at the cost of wider intervals there, and
it lowered near-stratum coverage by 1 to 2 points, in six trait rows to below
0.95. Users whose missing cells sit in undersampled clades may prefer that
trade; the study measured it on masked observed cells, not on real missing
cells. The [commit-pinned registered report](https://github.com/itchyshin/pigauto/blob/5a38dcb6594b692e4251ee3a4746e7372142fe91/docs/dev-log/mondrian-realdata/results.md)
contains the detailed results.

`compute_conformal_scores()` now records `n_val`, `n_near` and `n_far` for each
Mondrian trait, and a verbose fit names the trait and its stratum sizes when
Mondrian falls back to the split score.

## Change: Mondrian-scaled conformal MI draws, with a caveat for phylogenetic GLS

`multi_impute(draws_method = "conformal")` now draws each missing cell with its
own Mondrian stratum score when the fit used `conformal_method = "mondrian"`
(the per-cell scores come from the new internal `mondrian_cell_scores()`, also
used by `predict()`, whose output is unchanged). Split fits are unchanged.

Caveat, measured on simulated bivariate Brownian traits (500 replicates,
n = 1000): conformal draws, split or Mondrian, halved a phylogenetic GLS slope
(0.35 and 0.32 against a true 0.70) while OLS on the same draws was nearly
unbiased. A one-tree diagnostic points to two causes: the draw spread is
calibrated on point-prediction error, which was 1.3 times the proper
conditional spread there, and the default prediction route does not use the
other observed traits. Treat conformal MI followed by a phylogenetic
GLS with caution until this is resolved; an investigation is under way on
`arc/mi-gls-attenuation`. See `useful/mondrian-mi-se-justification.md`.

## Feature: `gnn = FALSE` -- the phylogenetic baseline through the whole pipeline, no GNN

`impute()`, `fit_pigauto()`, `multi_impute()` and `multi_impute_trees()` gain
`gnn = TRUE`. With `gnn = FALSE` the GNN is never constructed or trained and
the fit, prediction and every downstream call make **no `torch::` call at all**
(no device probe, no tensors, no GPU): the latent multivariate phylogenetic
baseline (joint MVN / threshold-joint / OVR, or per-column BM and label
propagation) is what runs through preprocessing, calibration, conformal
scores, prediction, completed data, multiple imputation, `cross_validate()`,
`simulate_benchmark()` and `evaluate()`. On the 40-tip test fixture
`impute(gnn = FALSE)` completes in about one second.

Semantics, chosen so that the GNN-on and GNN-off arms differ only in the GNN
term:

- The blend calibration runs exactly as for the GNN arm, with the GNN corner
  degenerating to the baseline; `r_cal_gnn` is then folded into `r_cal_bm`.
  `safety_floor` and `phylo_signal_gate` therefore behave identically in both
  arms. The pure traditional-statistics arm is
  `gnn = FALSE, safety_floor = FALSE, phylo_signal_gate = FALSE`.
- Two baselines are stored. `fit$baseline` is the val/test-masked fit and is
  what `evaluate()`, `cross_validate()` and every other scorer read, so
  held-out metrics stay leakage-free. `fit$baseline_full` is a refit with no
  held-out cells (`splits = NULL`); `predict()` uses it only in production
  mode (no `baseline_override`, no `.mask_observed_idx`), so completed data
  no longer pay the held-out-cell cost that gate calibration imposes. Under
  `gnn = TRUE` predictions are unchanged; the fit object gains three
  inert slots (`baseline_full = NULL`, `model_config$gnn = TRUE`,
  `baseline$path`).
- Conformal scores come from the held-out fit's validation residuals; the
  production interval is centred on `baseline_full`, so it is conservative
  when the BM model is right (inference, not a guarantee) and should be
  measured on user-masked cells rather than through `evaluate()`.
- `draws_method = "mc_dropout"` under `gnn = FALSE` draws from the BM
  posterior (no dropout exists); one message says so, no error.
- `multi_impute_trees(gnn = FALSE)` fits each per-tree baseline without
  held-out cells, and the per-tree baseline replay now also carries
  `joint_solver`, `predict_method` and `joint_refine_iter` (pre-existing
  omission).
- `fit_baseline()` now returns `path`, a named character vector recording
  which dispatch produced each trait's baseline (`joint_mvn`,
  `threshold_joint`, `ovr_categorical`, `per_column_bm`,
  `multi_proportion_bm`, `label_propagation`, `zi_gate_lp`,
  `zi_mag_constant`).
- `summary()`/`print()` show `GNN: off (baseline only)` (and no architecture
  line); `plot(fit, "history")` explains that no history exists for a
  `gnn = FALSE` fit; `pigauto_report()` labels the non-BM column
  `Blend (GNN off)` and shows no BM-vs-GNN verdict.
- Without a validation split (`missing_frac = 0`, or `fit_pigauto(splits =
  NULL)`) the GNN-off fit is pure baseline (`r_cal_bm = 1`) with no
  conformal scores, and still predicts.
- Covariate use depends on the selected route; see “What to know” above.
  A covariate-aware per-column numeric BM path may use them with
  `gnn = FALSE`. Joint MVN and threshold-joint routes omit covariates and
  emit a separate baseline warning. One-versus-rest categorical routes also omit
  them but do not trigger that warning themselves. In a mixed fit, another
  selected joint route can still trigger it.

Scope note: for continuous-only data at `lambda_mode = "fixed_1"` the
GNN-off arm is a phylopars-style joint BM fit by construction, so a
comparison against raw Rphylopars there measures the pipeline around the
solver, not a different method. The arm differs from Rphylopars for mixed
types, other `lambda_mode` values, multi-proportion and multi-observation
data, and in its intervals. This entry makes no performance claim; the
with/without-GNN comparison against Rphylopars and BACE is a separate,
pre-registered campaign.

## Trust and usability surface

- `check_pigauto()` is now the documented fit-free preflight before
  `impute()`, and `completed_data()` is the documented completed-data
  extractor. The beginner journey reads traits and a tree, checks inputs,
  imputes, extracts completed data, and writes a report.
- The preflight now defaults to `gnn = FALSE`, matching `impute()` and
  skipping the torch runtime probe; pass `gnn = TRUE` to check runtime
  availability when planning a GNN fit.
- Public output guidance now distinguishes completed data, all-cell diagnostic
  predictions, type-dependent uncertainty, nominal held-out conformal
  diagnostics, and the narrow analysis-aware inference route.
- Active-imputation output is documented as a model-based BM/label-propagation
  proxy ranking under assumptions, not an optimal sampling guarantee or a
  demonstrated field gain.
- The installed package includes a tiny novice trait/tree fixture and matching
  six-expression workflow script. It is a teaching and smoke input, not a
  performance benchmark.

## Compatibility and supersession

All chronological entries below are historical unless this 0.11 section says
otherwise. In particular, older instructions to pass `multi_impute()` or
`multi_impute_trees()` completions to `with_imputations()` or `pool_mi()`, and
older claims of Rubin-valid downstream standard errors for those diagnostic or
tree-sensitivity completions, are superseded. Two current downstream routes
have narrower support: `multi_impute_analysis()` for its documented
non-phylogenetic model classes and conditions; and
`multi_impute(draws_method = "posterior")` followed by
`with_imputations()` and `pool_mi()` for continuous traits with one row per
species and no covariates, after reviewing convergence diagnostics. Neither
route makes an arbitrary imputation model congenial to a downstream analysis;
see the multiple-imputation article for the assumptions and limits.
Older chronological statements about broad interval coverage, active-selection
optimality or novelty, and solver performance comparisons are historical
context, not current package-wide claims; use the current README and vignettes
for user guidance.

## Bug fix: `lambda_mode != "fixed_1"` no longer disables the discrete-trait joint baseline

`fit_baseline()` previously set `force_per_column <- TRUE` for
`lambda_mode %in% c("estimate", "cv", "bayes")`, which disabled the joint
MVN, threshold-joint, AND OVR-categorical baselines for ALL traits --
including binary, ordinal, categorical, and zero-inflated gate columns
 that have no lambda concept and were always fit at lambda = 1 regardless.
This was a dispatch-condition defect: affected discrete columns could take an
unintended per-column fallback when a continuous-family lambda mode was
selected. The correction restores the intended type-specific baseline routing;
it does not make a comparative performance claim.

`lambda_mode` now governs ONLY the baseline for continuous-family columns
(continuous, count, ordinal, proportion, zi_count magnitude); the
threshold-joint and OVR-categorical baselines for binary/ordinal/
categorical/zi_gate columns fire regardless of `lambda_mode`, at
lambda = 1 as they always have. When the threshold-joint baseline runs
for `lambda_mode != "fixed_1"`, its joint liability fit still uses the
continuous-family columns internally (they inform the joint Sigma the
binary/ordinal posteriors condition on) -- only the fit's continuous-column
baseline *output* is discarded in favour of the lambda-aware per-column
`bm_impute_col(..., lambda = bm_lambda)` fit. `lambda_mode = "fixed_1"`
output is unchanged (see `tests/testthat/test-lambda-per-type.R`).

## Feature: `joint_solver = "rphylopars"` (opt-in routing with fallback)

`fit_baseline()`, `fit_pigauto()`, and `impute()` gain a new `joint_solver`
argument, `c("inhouse", "rphylopars")`. The default, `"inhouse"`, is
byte-identical to prior releases. `"rphylopars"` routes the joint MVN,
threshold-joint, and one-versus-rest categorical baselines through `Rphylopars::phylopars()`
instead, whose output contract (`$anc_recon` / `$anc_var` / `$pars$phylocov`)
the in-house solver was built to match. If the phylopars call errors or
produces a non-finite tip prediction, pigauto warns and falls back to the
in-house solver automatically -- phylopars' own `solve(): system is singular`
warnings are not themselves treated as failure, only a hard error or
non-finite output is.

Also fixed: the `fit_joint_threshold_baseline()` / `fit_joint_mvn_baseline()`
roxygen previously said the joint baseline ran "via `Rphylopars::phylopars()`"
while the code actually called the in-house solver; that stale claim (and
the matching one in `impute()`'s `em_iterations` docs) is corrected.

## Internal (opt-in, not yet user-facing): `sigma_method = "fisher_ml"` on the in-house solver

`fit_mvn_bm_inhouse()` and `fit_joint_solver()` (`R/joint_mvn_solver.R`)
gain a `sigma_method = c("single_pass", "fisher_ml")` argument. The
default, `"single_pass"`, is byte-identical to prior releases.
`"fisher_ml"` ports (adapted, not cherry-picked) the never-merged
commit e7ca41c: it estimates Sigma by maximising the observed-data
marginal MVN log-likelihood over a Cholesky-parameterised Sigma
(species treated as iid; phylogeny re-enters through the unchanged
per-column-BM init and cross-trait EM refinement), as an alternative
to the default's R-credited Kronecker M-step. Falls back to the
`single_pass` Sigma estimate, with a warning, if `optim()` errors or
fails to converge. Not yet threaded through `fit_baseline()` /
`impute()` -- exposure is gated on a recovery-simulation check
(`dev/sigma_recovery_sim.R`).

## Feature: `conformal_method = "mondrian"` (B2) -- locality-stratified conformal intervals

`fit_pigauto()` / `impute()` gain a new `conformal_method` option,
`"mondrian"`, alongside the existing `"split"` (default) and `"bootstrap"`.
It targets the exchangeability failure diagnosed in the mechanism-coverage
campaign (`docs/dev-log/2026-08-16-mechanism-coverage-results.md`): a single
global conformal quantile per trait is calibrated on the observed
complement, which sits systematically closer (in cophenetic distance) to
other observed cells than genuinely-missing cells do -- worst under
clade-structured missingness (MAR_phylo, -3.4pp coverage vs MCAR at
n=300/1000).

`"mondrian"` conditions calibration on phylogenetic sampling locality: each
validation cell's locality is the mean cophenetic distance to its 5 nearest
species with an observed value for that trait, cells are split into 2
strata at the median locality, and a split-conformal quantile is computed
per stratum. Cells in the far (undersampled) stratum get the wider
quantile at prediction time -- intervals widen in poorly-sampled clades,
which is the point. Traits with fewer than 19 validation residuals in
either stratum fall back to the global `"split"` score (19 is the
smallest stratum whose achievable coverage ceiling n/(n+1) reaches 0.95;
smaller strata are arithmetically guaranteed to undercover). Single-obs only:
`fit_pigauto()` errors immediately for multi-observation data, since
locality is defined at species level and multi-obs validation cells are
per-observation.

## Silent-fallback honesty pass (2026-08-16)

Four places where the pipeline silently did less than the user asked are
now loud, plus one documentation debt:

- `lambda_mode = "estimate"/"cv"/"bayes"` + covariates: the covariate-aware
  GLS path (`bm_impute_col_with_cov()`) has no lambda argument, so those
  modes silently ran at lambda = 1. `fit_baseline()` now warns once.
- Covariates + joint baselines (P1-8, detect-and-message): the joint MVN
  and threshold-joint (Rphylopars) baselines have no covariate design, so
  user covariates never reached the BASELINE (they do reach the GNN).
  `fit_baseline()` now warns once when a joint path fires with covariates
  supplied. Threading covariates through the joint solver is future work.
- Small validation sets: at n_val < 19 the 95% split-conformal target is
  arithmetically unreachable (achievable ceiling n_val/(n_val+1)), not
  merely "noisy" as the old warning said. The warning now states the
  ceiling and fires for the previously-silent 10-18 cell band too
  (binary/categorical excluded — no conformal scores there).
- `impute()` now exposes `conformal_split_val` explicitly (previously
  reachable only via `...`, i.e. undocumented at the primary entry point).

Documentation debt: `lambda_mode` values `"cv"` (per-column CV-selected
lambda) and `"bayes"` (Bayesian model-averaged prediction over a lambda
grid, with posterior-mean lambda as a diagnostic; the SE combines
within- and between-lambda variance) shipped in PR #109 but were never
recorded in NEWS. The 2026-08-16 lambda-attribution campaign
(`docs/dev-log/2026-08-16-lambda-attribution-results.md`) measured
`"bayes"` as the mode that eliminates the ML boundary collapse the
v0.10.0 "Known limitation" section describes, superseding that section's
"v0.11 CV-lambda" remedy plan.

## Fix: phylo-signal gate was a silent no-op in multi-obs mode (P1-12)

`compute_phylo_signal_per_trait()` indexed `species_names` (one entry per
species) with an observation-length logical drawn from `X_scaled` (one row
per observation). In multi-obs mode this produced NA tip names,
`ape::keep.tip()` errored, the caller's `tryCatch` swallowed it to `NA`, and
`phylo_signal_gate` therefore never fired for any multi-obs trait —
silently, with no warning. Signal is now computed on species means, matching
how `fit_baseline()` aggregates multi-obs input. Verified against the
pre-fix code: a BM-simulated trait returned `NA` before and a finite
lambda > 0.5 after. Single-obs behaviour is unchanged, and with one
observation per species the two paths agree exactly.

Multi-obs users with `phylo_signal_gate = TRUE` may see gate decisions that
previously could not occur. That is the documented behaviour finally taking
effect, not a change of policy.

## Fix: zi_count observed zeros were excluded from val/test splits (P1-9)

`make_missing_splits()` treated a (species, trait) cell as observed only when
**all** its latent columns were non-NA. `zi_count` encodes an observed zero as
gate = 0 with the log1p-z magnitude column `NA` — the NA is data ("this count
is zero"), not missingness — so every observed zero failed that test and could
never be drawn into validation or test. Because zero-inflation is the defining
feature of the type, this silently restricted all `zi_count` gate calibration,
conformal scoring and evaluation to the non-zero subset. Observation status for
`zi_count` is now decided by the gate column alone.

Measured on a 60-species fixture with 23 observed zeros: **0** of them could be
held out before the fix; they are eligible after. Any previously reported
`zi_count` validation or test metric was computed on non-zeros only and should
be re-measured.

## Fix: full-validation BM floor in gate calibration (#157)

Gate calibration accepted blends from half-set comparisons (or half-B
fallback corners) that could be materially worse than the pure BM
baseline on the full validation set — for continuous-family traits no
full-val BM comparison existed at all. `calibrate_gates()` now checks
both pure corners on the full validation set for every family; the
continuous-family BM comparison is margin-based (`cal_min_rel_gain / 2`,
default 1%) so near-ties survive (the 2026-04-29 AVONET Mass case)
while material losses close the gate. A second, identical floor runs in
`fit_pigauto()` on the post-refine calibrated surface — the one
`predict()` delivers — because a gate that wins on the pre-refine
surface can lose to pure BM after the calibrated refine pass (+2.0%
measured on the #157 fixture); a gate closed there costs nothing since
the delta contribution is zeroed. The strict val-floor test now
evaluates on the calibration-matched surface
(`.mask_observed_idx = c(val_idx, test_idx)`), matching `evaluate()` /
`cross_validate()` / `impute()` / `report()` — a plain `predict()` pins
each held-out cell's own truth as input context, a surface no genuinely
missing cell has in production.

## Historical BACE bridge note — removed and not inference-validated

This development note recorded an intended `fit_baseline_bace()` bridge,
including an experimental `bace_final_imp()` path. The installed bridge is
removed in 0.11; BACE is retained only as an in-tree comparator. Neither the
historical bridge nor its final-draw path has current pigauto inference
validation, so it must not be treated as a supported MI or pooling route.
The current supported downstream route begins with `multi_impute_analysis()`
in its documented narrow regime.

## Documentation: pigauto's OVR categorical path vs BACE's default

`fit_ovr_categorical_fits()` no longer describes its one-vs-rest
decomposition as "the OVR strategy BACE uses". BACE's
`ovr_categorical` default became `FALSE` (true multinomial) in
2026-08. pigauto's OVR is a different estimator — K threshold-joint
Rphylopars fits, used so that Rphylopars stays well-conditioned — and
that motivation is unchanged. Comment/roxygen only; no estimator
change.

## Fix: covariate rows follow species / observation identity

`preprocess_traits()` / `impute()` reordered trait rows to tree tip
order but only checked that `covariates` had the same `nrow`. Shuffled
trait tables with matching-nrow environmental data silently mispaired
species and climate in the GNN covariate tensor. Covariates are now
aligned to the same species (single-obs rownames) or observation
(multi-obs `species_col`) order as `X_scaled`. Unmatched names error.
Unnamed covariates still follow the input-row permutation of `traits`.
GNN math is unchanged.

## Fix: zi_count conformal multiple imputation

`multi_impute(draws_method = "conformal")` now scores `zi_count` traits on the log1p-z magnitude latent (held-out non-zeros) and draws count|nonzero from that score, or from the magnitude latent SE when scores are unavailable. The zero-inflation gate stays Bernoulli from P(nonzero). Previously scores were skipped and draws used `pred$se` of E[X], mixing gate uncertainty into the count SD. `draws_method = "mc_dropout"` is unchanged. Reported `$se` of expected count is not rewritten (P1).

## Fix: per-tip BM SE on default K≥2 / threshold-joint path

Under `max_iter = 0` (shipped default; cross-trait EM is not restored),
the Henderson init used for K≥2 joint MVN and mixed threshold-joint
baselines recycled one empirical SD for every missing tip. Missing-cell
SE is now BM-style σ√(1−h_i) from the same sparse Q already used for μ.
Binary threshold decode (`pnorm(μ / sqrt(1+se²))`) therefore sees
per-tip uncertainty. Conformal intervals are unchanged (they do not
consume baseline `se`).

## Fix: train / calibrate / predict symmetry for the GNN path

Three related wiring bugs in the ResidualPhyloDAE fit path (review
2026-08-07). Defaults and the public API are unchanged; behaviour is
more honest about what the model sees at train and cal time.

- **Held-out masking (train):** validation and test cells no longer
  appear as truth in the DAE input during training. They are replaced
  with the baseline prediction (`mask_heldout_with_baseline()`;
  `model_config$train_mask_heldout = TRUE`).
- **Phylo-signal gate without safety floor:** when
  `phylo_signal_gate` triggers and `safety_floor = FALSE` (so no mean
  baseline is available), the override falls back to pure BM
  (`r_cal_bm = 1`) with a warning, instead of the mean corner that
  would become latent 0 at predict time.
- **Refine steps at calibration / conformal:** gate calibration and
  conformal residual scoring now run the same iterative
  `refine_steps` refine loop that `predict()` uses
  (`pigauto_refine_forward()`; `model_config$cal_refine_steps`).

# pigauto 0.10.0

## Experimental analysis-aware multiple-imputation backend

The new `multi_impute_analysis()` backend requires the substantive model
before imputation and is deliberately narrow: one incomplete continuous
covariate under MAR, with proper Bayesian normal-regression MI for Gaussian
`lm`, `smcfcs` for binomial-logit `glm`, and `jomo.smc` for a Gaussian `lmer`
with one random intercept. It pools fixed effects only.

A warning-free 6,000-task package-level campaign at clean source SHA
`2e3809d` passed all 24 predeclared fixed-effect cells. Added bias was
0.00086-0.05042 oracle SD, pooled-SE/empirical-SD ratios were 0.942-1.030,
coverage was 93.9%-96.3%, and all results were finite. Engine warnings are
fatal, so no inference-ready object is returned after a rejection or
convergence warning. This validates the backend only within its documented
narrow scope.

The earlier conformal-width and Brownian/MC-dropout methods each passed 0/12
downstream fixed-effect cells in the 3,000-fit package campaign. PMM also failed
its redesign pilot. Those methods remain experimental prediction diagnostics
and are unsupported for downstream inference. Tree uncertainty was outside the
analysis-aware campaign and remains unsupported by the new backend.

## New (opt-in): Pagel's lambda Brownian-motion baseline

Adds first-pass support for Pagel's lambda < 1 in the BM baseline.
Spec: `specs/2026-05-18-pagel-lambda-baseline-design.md` (APPROVED).

New parameters:

- `fit_pigauto(..., lambda_mode = c("fixed_1", "estimate"))`
- `fit_baseline(..., lambda_mode = c("fixed_1", "estimate"))`
- kernel-layer `bm_impute_col(..., lambda)` accepts numeric in `[0, 1]`
  OR the string `"estimate"` (in-house ML via REML profile + 11-point
  grid scan + local optim)

Default `lambda_mode = "fixed_1"` is **bit-identical to v0.9.x** — no
silent behaviour change for existing callers.

What lambda < 1 does mathematically:

```
R(lambda) = lambda * R + (1 - lambda) * I
```

shrinks the off-diagonal of the phylogenetic correlation matrix
toward zero. lambda = 1 is full BM kriging; lambda = 0 reduces the
GLS predictor to the grand mean. Intermediate lambda allows partial
phylogenetic shrinkage for traits with weak phylo signal.

**No phylopars dependency on the lambda path.** Both `transform_tree_pagel`
(internal scaler with Pagel terminal-edge compensation) and
`ml_lambda_for_col` (per-column ML) are in-house. When
`lambda_mode = "estimate"`, the dispatcher forces per-column BM
(joint MVN / threshold-joint / OVR are gated off because phylopars
`model = "BM"` is silently lambda = 1).

## Known limitation (honest framing)

On the v0.9.4 BIEN h2h CI bench (n=2000, 30% MCAR, m=20):

- height_m: ML lambda_hat ≈ 0.95, z-RMSE 0.73 (close to RMSE-optimal)
- leaf_area: ML lambda_hat ≈ 0.83, z-RMSE 0.92 (slight regression vs lambda=1's 0.89)
- seed_mass: ML lambda_hat ≈ 0.99, z-RMSE 0.60 (essentially unchanged)
- wood_density: ML lambda_hat ≈ 0.79, z-RMSE 0.79 (slight regression vs lambda=1's 0.77)
- **sla**: ML lambda_hat ≈ 0.005 (boundary!), z-RMSE 0.98 (regresses from lambda=1's 0.91)

The sla case is the well-known **weak-phylo-signal pathology** of ML
for Pagel's lambda: the profile likelihood becomes flat for small
lambda when phylogenetic signal is weak, finite-sample noise
dominates, and the point estimator can collapse to the boundary. The
math is correct; the predictor is just suboptimal.

BACE's MCMCglmm achieves z-RMSE ≈ 0.69 on sla because Bayesian model
averaging integrates over the variance-component posterior rather
than relying on a point ML estimate.

**Practical guidance:** keep `lambda_mode = "fixed_1"` (the default)
unless you've verified on your data that ML lambda doesn't pick
degenerate boundary values. The spec's hard target ("sla z-RMSE
≤ 0.75") is **not achieved by this release**; it's a v0.11 target
via cross-validation lambda selection (spec to follow).

## Tests

- 16 new tests in `tests/testthat/test-pagel-lambda.R` (31 expectations)
- All 54 existing `bm-internal` tests pass — back-compat verified

## Simulation evidence: mechanism-axis robustness sweep

A two-part Monte Carlo study (no code change) testing whether pigauto's
gated GNN holds up against the plain BM-kriging baseline under realistic
non-random missingness. Drivers:
`script/sim_bench/overnight_2026_05_19_mechanisms.R` (240 reps) and
`script/sim_bench/pigauto_full_sweep.R` (600 reps, Dan-comparable n=500,
50 sims/cell). Methodology writeup:
`script/sim_bench/mechanism_sweep_methodology.md`.

Design: 4 process scenarios (`bm_strong`, `ou_strong`, `nonlinear_cov`,
`weak_signal`) × 3 missingness conditions (`phylo_MAR`, `trait_MAR`,
`trait_MNAR`, DEP_STRENGTH = 1.5 per Penone et al. 2014) × 30% missing.
Caveat: in this single-trait DGP, `trait_MAR` depends on the `env`
covariate, which exists only for `nonlinear_cov`; for the other three
scenarios `trait_MAR` has no variable to depend on and degenerates to
MCAR. The conditions genuinely exercised are therefore phylo-MAR, MCAR,
and value-dependent MNAR for all four scenarios, plus a genuine
covariate-MAR for `nonlinear_cov` only.

Result on the 600-rep n=500 sweep — across all 12 cells: **6 material
wins for pigauto, 6 ties, 0 material losses** vs BM kriging (z-RMSE,
material = |Δ| > 0.05). The win mechanism is scenario-specific and only
partly attributable to the GNN:

- `weak_signal`: the calibrated gate closes to ≈0; pigauto falls back to
  column-mean while BM kriging mis-extrapolates 90%-noise as phylo signal
  (Δ up to −0.22). This is the safety floor, not GNN learning.
- `ou_strong`: gate stays low (≈0.07–0.09) but pigauto beats both
  baselines by avoiding BM's process-misspecification (Δ ≈ −0.13).
- `nonlinear_cov`: gate most open (≈0.18–0.25); the GNN + environmental
  covariate genuinely beat column-mean *and* BM (Δ ≈ −0.09).
- `bm_strong`: gate harmless; pigauto ties BM (the correct answer).

The missingness condition scales difficulty (`trait_MNAR` is uniformly
hardest) but never flips a verdict: pigauto's per-scenario standing
relative to BM kriging is stable across phylo-MAR, MCAR, and MNAR. The
2 apparent losses seen in the smaller 10-sim pilot were both
n=200/`trait_MNAR` and did not replicate at n=500.

## Independent verification: `use_trait_attention` redundant at scale

External 60-replicate ablation (b1805, [#106](https://github.com/itchyshin/pigauto/issues/106), code in [#116](https://github.com/itchyshin/pigauto/pull/116))
using a corrected multi-trait DGP that fires the joint-MVN baseline.
N=2000, 5 seeds per cell, three arms — including the "lazy-optimiser
disarmed" `pigauto_ON_L0` configuration (`baseline_mu` masked, `lambda_shrink = 0`).

Result (z-RMSE, averaged across all scenarios):

| arm             | z_rmse | coverage | width |
|-----------------|--------|----------|-------|
| `column_mean`   | 1.291  | —        | —     |
| `bm_kriging`    | 1.163  | —        | —     |
| `pigauto_OFF`   | 1.038  | 0.887    | 2.65  |
| `pigauto_ON`    | 1.056  | 0.884    | 2.67  |
| `pigauto_ON_L0` | 1.057  | 0.887    | 2.68  |

(Measured before the 2026-08 GNN train/cal-symmetry fix, which removed
held-out truth from the training-time input context; not yet
re-verified on the corrected pipeline.)

At BIEN scale (N=2000) the joint-MVN baseline already encodes the
cross-trait Σ structure; the within-row attention mechanism injects
noise and slightly widens conformal intervals. Even with the lazy-
optimiser trap disarmed (`pigauto_ON_L0`), the network regresses
against the baseline rather than finding new structure.

`use_trait_attention` stays default-`FALSE`. Kept as opt-in for
small-N regimes where the baseline hasn't converged (b1805's local
smoke test at N=300 showed it dropping validation loss before the
joint-MVN catches up at larger N).

# pigauto 0.9.4 (2026-05-18)

Wires the existing WorldClim bioclim covariate pipeline (shipped in
v0.9.1.9005) into the BACE-compatible head-to-head CI bench for the
BIEN plant dataset. Closes the gap surfaced by the v0.9.3 autoresearch
sweep — at that scale, GNN architecture knobs were exhausted; the
remaining improvement had to come from environmental covariates,
not capacity.

## Result

BIEN pooled per-trait log-RMSE on the h2h CI bench (n=2000 species,
30% MCAR, m=20 imputations):

```
baseline  (full 19,109-pool, no cov, gate ON):  8.286
control   (filtered 3,450-pool, no cov, gate OFF): 7.455
treatment (filtered pool, WC covariates, gate OFF): 7.236
```

Pool-filter effect = −0.83. Net covariate effect = −0.22.
Combined gain vs v0.9.3 baseline: **−1.05 (−12.7%)**.

Per-trait gates with covariates active:

```
height_m     = 0.68   (raw |r| vs bioclim = 0.64)
leaf_area    = 1.00   (raw |r| vs bioclim = 0.41)
wood_density = 0.40   (raw |r| vs bioclim = 0.16)
sla          = 0      (raw |r| vs bioclim = 0.27; gate-closed)
seed_mass    = 0      (raw |r| vs bioclim = 0.43; gate-closed)
```

Two of five traits (`sla`, `seed_mass`) remain gate-closed even with
covariates active. `sla` is the expected case (low raw correlation).
`seed_mass` is anomalous — its raw bioclim correlation is comparable
to `height_m`'s, but the val-set gate calibration finds no benefit.
Diagnosis to follow.

## Changes

- `script/gha/_bace_compat.R`: BIEN config now sets
  `covariate_cols` to the 38 bioclim columns (19 vars × median + IQR),
  `phylo_signal_gate = FALSE`, and `external_cov_rds` pointing to the
  new bioclim cache. `.run_bench_bace_compat()` learned an
  `external_cov_rds` join that cbinds covariates onto `traits_df`
  before subsetting and filters out species without complete bioclim
  coverage. `cov_cols` AND external-cov column names are removed
  from the default trait-subset so they don't get masked + imputed
  as traits.
- New cache: `useful/bace_data_snapshot/data/bien_worldclim_covariates.rds`
  (19,109 species × 38 cols; 3,450 with complete coverage).

## Negative results documented for the trail

The W-series sweep tested six tweaks on top of the W0 (treatment)
baseline; all regressed by 0.09–0.12, except W6 which was tied
within noise:

- W3 lambda_shrink 0.03 → 0.01 (+0.12)
- W4 lambda_gate 0.01 → 0.001 (+0.09; leaf_area gate collapsed)
- W5 median-only cov (drop 19 IQR cols) (+0.12)
- W6 phylo_signal_gate FALSE → TRUE (+0.01, tied)
- Run A: WorldClim + use_trait_attention=TRUE (+0.11)

W6's tie shows the `phylo_signal_gate = FALSE` recommendation
from `specs/2026-04-24-worldclim-covariates-design.md` §5.4 is
unnecessary when WC covariates are active — the calibrator handles
the gating either way. The config keeps `FALSE` for stability but
the constraint is softer than the spec implied.

# pigauto 0.9.3 (2026-05-18)

Small opt-in feature release from an autoresearch sweep on the BIEN
plant bench. New: within-row cross-trait self-attention in the GNN
(`use_trait_attention`, default `FALSE`). Eighteen knob-tweak
experiments + three structural variants on BIEN n=2000 were run
between v0.9.2 and v0.9.3; none improved BIEN pooled RMSE
meaningfully over the default architecture. The cross-trait attention
path is shipped as opt-in because it is structurally distinct and may
help on datasets with strong within-row functional coupling that the
joint MVN / threshold-joint baseline cannot capture; it did NOT help
on BIEN (the baseline already encodes Σ for the dominant trait types).

## New (opt-in)

- `fit_pigauto()` and `multi_impute()` accept `use_trait_attention =
  FALSE` (default), `n_trait_heads = 2L`, `trait_embed_dim = 32L`.
  When `TRUE`, the GNN's encoder receives an additional pooled
  trait-context feature built by per-trait token embedding +
  one multi-head self-attention block over the trait sequence.
  Backward-compatible: saved fits without the field default to
  `FALSE` and reconstruct identically.

## Documentation

- New article on the pkgdown site: **"GNN architecture and the math
  behind pigauto"** (`vignettes/gnn-architecture.Rmd`). Documents the
  end-to-end data flow, the baseline dispatcher (BM / LP / joint MVN /
  threshold-joint / OVR), the transformer-block GNN with B2 rate-aware
  attention and the new B3 within-row cross-trait attention, the gate-
  and-calibrate safety mechanism, conformal prediction intervals, the
  three uncertainty quantification mechanisms, and the two-step
  Nakagawa & de Villemereuil (2019) tree-uncertainty workflow.

## Autoresearch findings (BIEN n=2000)

Negative results, documented for the trail:

- More capacity hurts: `n_gnn_layers` 2→4, `hidden_dim` 64→128,
  `ffn_mult` 4→8, `n_heads` 4→16, and all combos regress (+0.02 to
  +0.05 on pooled RMSE).
- Less capacity hurts equally: `n_heads` 4→2, `hidden_dim` 64→32,
  legacy attention path also regress.
- Regularization tweaks regress: `dropout` 0.10→0.20,
  `lambda_gate` 0.01→0.001, `gate_cap` 0.8→1.0.
- Refinement / corruption tweaks regress: `refine_steps` 8→16,
  `corruption_rate` 0.55→0.30.
- Within-row cross-trait attention (this release's new feature)
  also regresses on BIEN at 32/64 embed and 2/4 heads — the joint
  MVN baseline already captures Σ for continuous traits.

Marginal positive: `n_heads` 4→8 in the CI bench config (-0.002,
at-noise; bench-only).

Strategic implication: at BIEN's scale and signal regime, further
RMSE lift needs environmental covariates (WorldClim) or larger
posterior tree ensembles, not GNN-architecture changes.

# pigauto 0.9.2 (2026-05-17)

Historical comparator snapshot — withdrawn as current evidence. This release
recorded an in-house-versus-BACE comparison snapshot while the in-house Σ
solver and reporting alignment were changing. It is not a current ranking or
release claim; the external comparator gate remains open. The underlying
imputation algorithm was unchanged from v0.9.1.

## Bug fixes: in-house Σ solver

`fit_mvn_bm_inhouse()` had three independent bugs that surfaced
together on real phylogenetic data:

1. **Henderson R⁻¹ scale mismatch.** `henderson_R_inv_apply()` was
   documented to return R⁻¹b but actually returned A⁻¹b (where
   A = `vcv(tree)`, R = `cov2cor(vcv(tree))`). For variable-depth
   trees the mismatch is a per-tip rescale; for ultrametric trees
   it is a global scalar. Fixed by adding `cor_scale = TRUE`
   option that pre-/post-multiplies by `sqrt(diag(A))`.
   `henderson_R_inv_apply(..., cor_scale = TRUE)` now matches
   dense `solve(R)` to ~1e-6 relative on non-ultrametric trees;
   the existing `cor_scale = FALSE` (A-scale) tests continue to
   pass unchanged.

2. **Σ init via species-iid sample covariance.** The previous init
   used `cov(L, use = "pairwise.complete.obs")` which treats
   species as iid and double-counts sister tips as independent
   observations. On strongly-phylo-conserved liability matrices
   this produced near-singular Σ̂ initialisations whose off-diagonals
   were biased toward zero. Replaced with the closed-form
   matrix-normal MLE Σ̂ = (1/n) L̂ᵀR⁻¹L̂ on per-column-BM-completed
   L̂ — properly credits R for the species correlation and recovers
   Σ̂ to the right order of magnitude.

3. **EM E-step diverged at near-sister tips.** `build_conditional_prior()`
   computes a within-row cross-trait conditional posterior but ignores
   R-mediated cross-row correlation. For near-sister tips, the proper
   joint posterior would strongly pull a missing tip's value toward its
   observed sister; the within-row approximation cannot see that, and
   combined with `henderson_bm_predict()`'s constant conservative
   variance for missing cells, the inverse-variance pool over-weights
   the wrong cross-trait prior. R⁻¹ at near-sister pairs (values of
   4000–7500 observed at sister pairs on real AVONET) then amplifies
   the discrepancy and Σ̂ inflated 10–50× per EM iteration. Fixed by
   changing the default `max_iter` to `0L` so the solver returns the
   per-column BM L̂ + closed-form Σ̂ MLE without the broken cross-trait
   EM. Callers can still opt in to the EM via `max_iter > 0`.

Historical comparator observation — withdrawn as current evidence. This
section recorded a changing in-house/BACE snapshot while the solver was being
repaired. It is not a current cross-package ranking; the external comparator
gate remains open.

## Improvements: CI head-to-head evaluator

Major changes to `script/gha/_bace_compat.R` and
`script/gha/make_headtohead_report.R` so pigauto's CI numbers
are directly comparable to BACE's snapshot.

- **Pool every trait via `mi$pooled_point`** to match BACE's
  reporting policy. BACE uses majority-vote-across-M-imputations
  for categorical / ordinal accuracy and `rowMeans(imp_mat)` for
  continuous RMSE. pigauto's `mi$pooled_point` carries the
  analogous central tendency (argmax-of-average-probability for
  categorical / binary, mode-or-mean for ordinal, median-or-mean
  for continuous depending on log-transform). Before this fix,
  `.bace_eval_per_imputation` scored every stochastic categorical
  sample individually — bounded by `E[p_max]` across cells —
  badly underestimating the model's accuracy. The previous
  per-draw default also inflated continuous RMSE by Jensen's
  inequality. A new `pool_method = "auto"` argument is the default;
  legacy `"per_draw"` behaviour stays available for diagnostics.
- **Added `coverage_95`, `interval_width`, and `brier`** to the
  canonical CI schema. Coverage and interval width are
  pigauto-only (BACE has no posterior-interval snapshot column).
  Brier is now computed on both sides for discrete traits so the
  two methods can be compared on calibration.
- **h2h ordinal merge bug fixed.** The previous report treated
  `ordinal` as a continuous-family type and tried to pull RMSE
  from both sides, returning NA for every ordinal trait. Removed
  ordinal from `CONTINUOUS_TYPES` so the report uses accuracy
  for ordinal too. AVONET migration, PanTHERIA diet_breadth /
  habitat_breadth now show up properly.
- **Robust h2h aggregator.** `load_pigauto_results()` and
  `load_bace_snapshot()` now route every loaded part through
  `.normalize_eval()` so rbind across schema-version mismatches
  no longer crashes the aggregator. The BACE snapshot, pinned to
  a pre-Tier-1.5 schema, is automatically padded with NA in the
  new pigauto-only columns.

## Improvements: CI defaults

- Default `n_imputations` in `PIGAUTO_CI_CONFIG` raised from 10
  to 20. Mild improvement on BIEN total RMSE (8.312 → 8.288 in
  an autoresearch sweep of 17 settings; m=30/50/100 all
  regressed, so 20 is the empirical sweet spot at the current
  CI scale).

## Reverts in dev cycle

- Tier 2 (AVONET covariates via the `cov_encoder` /
  `obs_refine` paths) was tried and reverted: CI runs showed
  AVONET categorical accuracy dropped sharply when covariates
  were passed (trophic_level 0.825 → 0.731, primary_lifestyle
  0.828 → 0.657) without lifting continuous traits. The
  underlying covariate infrastructure stays in place — when
  `covariate_cols` is empty the path is a no-op. Re-enabling
  for AVONET (or BIEN) needs a categorical-safe covariate
  routing first; planned for a future minor release.

## Tests

- New `tests/testthat/test-bace-compat-eval.R` covers the new
  pool semantics + coverage / brier computation paths.
- Henderson tests extended with explicit `cor_scale = TRUE`
  assertions on non-ultrametric trees and per-cell variance
  checks for `henderson_bm_predict()`.
- Full suite: 1511 pass / 0 fail (299 pre-existing small-n
  warnings unchanged).

# pigauto 0.9.1.9014 (dev)

## Bug fixes: prediction-time observed-cell context (2026-05-11)

- `predict.pigauto_fit()` now seeds DAE refinement with stored observed latent cells and uses the phylogenetic baseline only for originally missing cells. Previously prediction initialized every cell from the baseline, so the GNN did not receive the observed trait context it was trained to use. Evaluation, cross-validation, and report metrics explicitly mask validation/test cells from that context so held-out scores remain leakage-free.
- The direct `cov_linear` fixed-effect path is now included in training, validation, gate calibration, conformal scoring, and prediction whenever user covariates are present. Previously that path was constructed and returned by the model, but production callers ignored it unless using the optional low-level `baseline_mu` forward path.
- Conformal residuals are now computed from the same calibrated three-way safety-floor blend used at prediction time, rather than reconstructing a legacy two-way BM/GNN blend from `r_cal_gnn` alone.

## Historical tree workflow — now unsupported (2026-05-11)

- This historical metadata feature no longer authorizes fitting or pooling
  `multi_impute_trees()` completions. Tree completions are descriptive only;
  the supported inference route begins with `multi_impute_analysis()` in its
  documented narrow regime.

## Bug fixes: per-tree tree MI pooling (2026-05-11)

- `multi_impute_trees(share_gnn = FALSE)` now computes `pooled_point` by averaging all completed `T * m_per_tree` datasets, matching the documented return contract. Previously this path averaged one per-tree pooled result, which could ignore within-tree draw-level variation when `m_per_tree > 1`.

## Bug fixes: shared-GNN tree MI pooling (2026-05-11)

- `multi_impute_trees(share_gnn = TRUE)` now computes `pooled_point` from the completed imputation datasets, preserving `species_col`, user input row order, observed cells, and all `m_per_tree` draws. Previously this path pooled directly from raw prediction output, which could drop non-trait columns and return the point estimate in internal prediction order.

## Bug fixes: shared-GNN tree baselines (2026-05-11)

- `multi_impute_trees(share_gnn = TRUE)` now recomputes each posterior
  tree's baseline from that tree's own cophenetic distances and
  phylogenetic covariance. Previously the shared-GNN path accidentally
  reused the reference tree's cached graph when fitting per-tree baselines,
  which could collapse the intended tree-uncertainty signal.

## Bug fixes: proportion conformal intervals (2026-05-11)

- `predict.pigauto_fit()` now returns `conformal_lower` and `conformal_upper`
  columns for explicit `proportion` traits when conformal scores are
  available.  Cross-validation/report coverage and prediction interval plots
  now treat proportions as numeric back-transformable traits on the original
  0-1 scale.

## Bug fixes: multi-proportion conformal MI (2026-05-11)

- `multi_impute(draws_method = "conformal")` now generates stochastic
  draws for `multi_proportion` groups by sampling their CLR latent columns
  with BM latent uncertainty and decoding back to the simplex. Previously
  the default conformal MI path skipped these groups because their decoded
  output columns are the component names rather than the group name.

## Documentation: pkgdown reorganisation Phase 1 (2026-05-09)

User-facing docs reorganisation following the issues by @b1805 (#67, #68)
that surfaced confusion the README and `?impute` should have prevented.
PR #69 fixed the function-level docstring; this release reorganises the
pkgdown site itself:

- The Articles dropdown is slimmed from 39 entries to 4 source-backed
  vignettes. Older static walk-through HTML pages are hidden and marked
  archived until they are refreshed against the current README, vignettes,
  and benchmark evidence; the page-by-page disposition is recorded in
  `useful/pkgdown_page_rethink.md`.
- A new top-level Methodology dropdown owns benchmark HTMLs in two
  sub-sections: per-trait benches (7 working items) and cross-dataset
  benches + simulations (6 working items).  Ten older bench HTMLs that
  are not present in `docs/dev/` on the current build are documented as
  pending regeneration in the YAML and will re-enter the navbar once
  their `script/make_*_html.R` driver has been re-run; the Phase-2
  math vignette will land in a separate PR alongside this list refresh.
- New `vignettes/common-pitfalls.Rmd`: five sections covering
  `prediction$imputed` semantics, K=3 ordinal majority-class collapse,
  the safety-floor closed-gate behaviour, phylogenetic signal diagnosis,
  and `clamp_outliers` tail safety.  Each follows a fixed
  Symptom / Why / Diagnose / Fix / See-also template.
- `DOCS.md` retired; README + live pkgdown site are the single source of
  truth for documentation navigation.  README gains a one-line
  "Live documentation" link near the top.

No benchmark reruns or test changes.

## Hardening: `preprocess_traits()` errors on edge-case inputs (2026-05-03)

Two silent-degradation paths surfaced by the pre-shipping coverage
audit are now loud errors instead of "warn + degraded result":

- **Zero overlap** between `rownames(traits)` and `tree$tip.label`
  used to drop every trait row, emit a "tree tips have no trait
  data" message, and return a `pigauto_data` with all-NA `X_scaled`.
  Downstream `fit_pigauto()` would then fail in a less-obvious place.
  Now `preprocess_traits()` errors immediately with `"No overlap
  between trait row names and tree tip labels: 0 species in
  common."`.
- **Single-tip tree** used to be accepted and produce a 1-row
  `pigauto_data` with no phylogenetic signal.  Now errors with
  `"`tree` has fewer than 2 tips. Phylogenetic imputation requires
  at least 2 species."`.

No effect on any non-pathological input.

# pigauto 0.9.1.9013 (dev)

## Bug fixes (pre-shipping coverage audit, 2026-05-03)

Two production bugs surfaced by the pre-shipping coverage audit and
fixed in PR #65:

- `suggest_next_observation(by = "species")` no longer dies with
  `"no rows to aggregate"` on continuous-only traits.  The species
  aggregator now uses `stats::aggregate()`'s data.frame interface
  (which tolerates all-NA columns) instead of the formula interface
  (which routes through `model.frame()` and `na.omit`s every row
  when the lhs is all NA).  See `R/active_impute.R::692`.
- `pool_imputations()` for `count` and `zi_count` traits now
  honours `pool_method = "mean"` instead of silently falling back
  to median.  A leftover-from-refactor `vals <- row_median_decoded(nm)`
  line had been overriding the pool_method-aware assignment.  The
  `zi_count` branch additionally had a duplicate (and therefore
  unreachable) `else if (tm$type == "zi_count")` that has now been
  collapsed into a single branch which (a) honours pool_method on
  the magnitude column and (b) always probability-pools the gate
  column for `P(non-zero)`.  See `R/predict_pigauto.R::809+865`.

## Pre-shipping coverage tests (2026-05-03)

`tests/testthat/test-shipping-coverage.R` (+17 test_that blocks,
+68 expectations) covers:

- 9 exported functions that previously had zero direct test usage:
  `confusion_matrix`, `calibration_df`, `simulate_non_bm`,
  `read_tree`, `plot_history_gg`, `plot_uncertainty`.
- 3 non-default option paths previously untested:
  `multi_impute(draws_method = "mc_dropout")`,
  `fit_pigauto(use_attention = FALSE)`,
  `fit_pigauto(conformal_method = "bootstrap")`.
- 5 edge cases: zero-overlap, no branch lengths, single-species
  tree, all-observed identity round-trip, all-NA column.

## Documentation: clarify PMM is for multi-imputation, NOT tail safety (2026-05-01)

The bench evidence collected after PR #61 (Phase G' PMM) and the
unsuccessful Phase G'' attempts (per-draw and post-pool conditional
PMM) showed that **PMM is not a tail-safety tool for pigauto**.
PMM in mice works because linear-regression predictions are unbiased
estimators of truth across the prediction range.  pigauto's GNN can
be systematically biased on rare-clade species (the AVONET
Casuarius case) AND simultaneously accurate on legitimate-but-out-
of-observed-range species (the AVONET seed-2032 case).  PMM cannot
distinguish these two cases by donor-distance alone, so it can hurt
RMSE just as easily as it can help.

### Historical PMM rationale — superseded

This historical inference framing is withdrawn. PMM is an experimental
stochastic prediction mechanism, not a supported pooling or downstream
inference route. The current supported downstream route begins with
`multi_impute_analysis()` in its documented narrow regime.

This release updates the `?impute` and `?predict.pigauto_fit`
documentation + this NEWS entry to reflect the corrected framing.
**No code changes**.

For tail safety on single-imputation point estimates, the
recommended tool remains `clamp_outliers = TRUE` (Phase G PR #60).

# pigauto 0.9.1.9012 (dev)

## Phase G': `match_observed = "pmm"` -- Predictive Mean Matching (2026-05-01)

Adds Predictive Mean Matching (PMM; Little 1988; Buuren &
Groothuis-Oudshoorn 2011 mice) as an opt-in stochastic prediction
mechanism. PMM replaces each missing cell's
back-transformed prediction with an actual observed value drawn
from a donor pool ranked by predicted-value proximity.

\strong{Originally framed as "tail safety", but the bench result
showed mixed prediction behavior.} This historical implementation does not
establish a downstream inference route; see the superseding note above.

### What changed

Two new arguments on `impute()` and `predict.pigauto_fit()`:

* **`match_observed`** (character, default `"none"`).  Set to
  `"pmm"` to enable PMM.
* **`pmm_K`** (integer, default `5L` -- mice convention).  Donor
  pool size.

When `match_observed = "pmm"`, for each missing cell of an at-risk
trait type the function:

1. Computes the predicted value via the existing BM + GNN +
   blend pipeline (with optional MC dropout).
2. Finds the `pmm_K` observed cells whose own predictions are
   closest to the missing cell's prediction (the "donor pool").
3. Samples one donor uniformly at random.
4. Returns that donor's actual observed value as the imputation.

By construction, **PMM-imputed values are always in the observed
data range**.  No extrapolation is possible.

### When PMM applies

PMM is type-restricted to **at-risk** trait types where the
back-transform amplifies tail overshoots:

* log-transformed continuous (e.g. body mass)
* count (`expm1` decode)
* zi_count magnitude column (same)
* proportion (mild benefit)

Discrete-class types (binary / categorical / ordinal /
multi_proportion) are no-op: their decoders already return values
from the observed level set by construction.  Untransformed
continuous: no-op (no expm1 risk).

### Default policy

**`match_observed = "none"` remains the default** for backward
compatibility (PR #60 added `clamp_outliers` opt-in; this PR adds
PMM opt-in alongside it).  Cross-dataset evidence in v0.9.2 may
justify flipping the default to `"pmm"` for at-risk types.

Recommended use:
  * Treat PMM output as stochastic prediction variation only, not as a
    downstream inference input. For supported inference, begin with
    `multi_impute_analysis()` in its documented narrow regime.
  * `clamp_outliers = TRUE, clamp_factor = 5` for users who want
    a deterministic point estimate without PMM stochasticity.

### Implementation

* `R/pmm.R` (NEW) -- `pmm_impute_one_trait()`, `apply_pmm_to_decoded()`,
  `recover_X_orig()`, `pmm_is_eligible()`.  RNG state is saved and
  restored around per-call `set.seed()` so PMM does not leak the
  user's RNG state.
* `R/predict_pigauto.R` -- `predict.pigauto_fit()` and
  `decode_from_latent()` extended with `match_observed` and `pmm_K`
  arguments.  PMM is applied between decode and pool, per draw.
* `R/impute.R` -- user-facing wrapper extended with same args + roxygen.
* `R/fit_pigauto.R` -- the fit object now retains `X_scaled` so
  `predict()` can recover original-units observed values for the
  donor pool.  Adds ~8 * n_obs * p_latent bytes (~600 KB at AVONET
  full).
* `tests/testthat/test-pmm.R` -- 5 layers of tests, **65
  assertions**, all pass:
    - L1: helper unit tests (K=1, K=5, empty cases, ties, NA preds, RNG hygiene)
    - L2: type-dispatch (eligible types yes; discrete + un-log no)
    - L3: statistical properties (no extrapolation, observed
      cells unchanged, donor membership)
    - L4: integration (default = none, PMM + clamp coexist,
      non-eligible no-op)
    - L5: edge cases (invalid K, deterministic K=1)
* `script/bench_phase_g_prime_pmm.R` -- AVONET 4 log-cont traits +
  synthetic heavy-tail bench across 3 configs (none / clamp / pmm).

### Bench

`script/bench_phase_g_prime_pmm.R` reports RMSE, max prediction, and
the fraction of imputations falling in the observed range, for
each (dataset, seed, trait, config) cell.  See
`useful/MEMO_2026-05-01_phase_g_prime_results.md` for the verdict.

# pigauto 0.9.1.9011 (dev)

## Phase G: opt-in `clamp_outliers` for back-transform tail extrapolation (2026-05-01)

Closes the AVONET Mass tail-extrapolation mode documented in
`useful/MEMO_2026-05-01_avonet_mass_diag.md`: at N_IMP=20 on seed
2030, Casuarius bennetti was predicted at 538 kg vs truth 35 kg
because all 20 MC-dropout draws produced a +3-4 SD latent overshoot
that `expm1()` amplified to 250-1700 kg.

### What changed

Two new arguments on `impute()` and `predict.pigauto_fit()`:

* **`clamp_outliers`** (logical, default `FALSE`).  When `TRUE`,
  post-back-transform predictions for log-transformed continuous,
  count, and zi_count magnitude traits are capped at
  `tm$obs_max * clamp_factor` (where `tm$obs_max` is the observed
  maximum on the original scale, recorded at preprocess time).
* **`clamp_factor`** (numeric, default `5`).  Multiplicative factor
  on the observed maximum.  Anything > `obs_max * clamp_factor` is
  considered implausible and capped.

For non-at-risk types (untransformed continuous, ordinal, binary,
categorical, proportion, multi_proportion) the clamp is a no-op.

### Default policy

**`clamp_outliers = FALSE`** remains the default for backward
compatibility.  Users imputing log-transformed traits with
`n_imputations > 1` and concerned about tail blow-ups should pass
`clamp_outliers = TRUE` explicitly.  See
`useful/MEMO_2026-05-01_phase_g_results.md` for the AVONET
acceptance bench:

| seed | clamp OFF | clamp ON | reduction |
|------|-----------|----------|-----------|
| 2030 | 24,330 | 6,273  | -74 % |
| 2031 |    312 |   318  | +1.7 % (MC noise) |
| 2032 |    591 |   433  | -27 % |

Seed-2030 Casuarius prediction: 551,050 g (OFF) -> 167,847 g (ON,
capped at 35,000 * 5 = 175,000).

### Implementation

* `R/preprocess_traits.R`: records `entry$obs_max` and
  `entry$obs_min` (original-scale) for log-transformed continuous,
  count, and zi_count types.  Untransformed continuous: NA (not at
  risk of expm1 amplification).
* `R/predict_pigauto.R`: extends `predict.pigauto_fit()` and
  `decode_from_latent()` with `clamp_outliers` / `clamp_factor`
  arguments.  New `.clamp_high()` helper applies the cap at the
  three back-transform sites (continuous-log, count, zi_count
  magnitude).
* `R/impute.R`: extends the user-facing wrapper with the same
  arguments + roxygen.

### Tests

`tests/testthat/test-clamp-outliers.R`: 5 test_that blocks
(24 assertions), all pass.  Covers obs_max / obs_min recording,
default-OFF no-op, ON behaviour on synthetic tail, clamp_factor
scaling, and input validation.

### Bench

`script/bench_phase_g_clamp.R` runs the AVONET seed-2030/2031/2032
N_IMP=20 sweep with clamp ON and OFF.  Output:
`script/bench_phase_g_clamp.{rds,md}`.

# pigauto 0.9.1.9010 (dev)

## Phase H: `pool_method = "mode"` for ordinal traits (2026-05-01)

Closes the AVONET Migration N_IMP-dependent regression flagged in
`useful/MEMO_2026-05-01_phase_f_smoke_results.md`.

### What changed

`predict.pigauto_fit()` and `impute()` now accept a third value for
`pool_method`:

* `"median"` (default, unchanged) — per-cell median for count /
  proportion / zi_count magnitude; per-cell `mean(integer-class) ->
  round` for ordinal.
* `"mean"` (unchanged) — pre-v0.9.2 arithmetic-mean pooling.
* **`"mode"` (new)** — per-cell **majority vote** across the M
  draws for ordinal traits.  For continuous-family traits ("mode"
  falls back to "median" since mode does not apply to continuous
  decoders).  Binary, categorical, and multi_proportion are
  unaffected (already probability-averaged + argmax).

### Why this matters

The previous ordinal pooling (`mean of integer class indices, then
round`) biases predictions toward middle classes when MC-dropout
spreads the M draws across adjacent classes.  Concrete K=3 failure:

  True class 1 (sedentary), 5 dropout draws produce {1,1,1,2,3}.
    Mean = 1.6, round = 2 -> "partial migrant" (wrong).
    Mode = 1 -> "sedentary" (correct).

Empirical impact on AVONET Migration (3 seeds, n=1500, miss=0.30):

| pool_method | N_IMP=1     | N_IMP=20    |
|-------------|-------------|-------------|
| median (default) | 0.767 +/- 0.011 | **0.713 +/- 0.032** |
| **mode (new)**   | 0.767 +/- 0.011 | **0.779 +/- 0.011** |

Mean baseline (per-class mode): 0.800 +/- 0.013.

Switching to `"mode"` improves Migration accuracy at N_IMP=20 by
**+6.6 pp** and reduces the regression vs baseline from -10.9 pp
to -2.1 pp.  Pre-registered acceptance criterion (Migration acc at
N_IMP=20 >= N_IMP=1) passes 3 / 3 seeds.

### Default policy

**`"median"` remains the default** for backward compatibility.
Users running ordinal traits with `n_imputations > 1` should pass
`pool_method = "mode"` explicitly until cross-dataset evidence
justifies a default flip.  See
`useful/MEMO_2026-05-01_phase_h_results.md`.

### Implementation

* `R/predict_pigauto.R`: extended pool_method enum; new ordinal
  branch using `tabulate(class_indices, nbins = K) -> which.max()`.
  Existing median-vs-mean guards on count / proportion / zi_count
  branches extended to treat "mode" as "median" (fall back).
* `R/impute.R`: extended user-facing `pool_method` enum + roxygen.
* `tests/testthat/test-mi-pool-robust.R`: 5 new assertions covering
  the mode-pool ordinal path and the median-fallback for continuous.

### Bench

`script/bench_phase_h_pool.R` runs the 3-seed AVONET-1500 Migration
sweep at `N_IMP in {1, 20}` with `pool_method = "mode"`. Output:
`script/bench_phase_h_pool.{rds,md}` and the verdict memo at
`useful/MEMO_2026-05-01_phase_h_results.md`.

# pigauto 0.9.1.9009 (dev)

## `suggest_next_observation()` v2: zi_count + multi_proportion (2026-05-01)

Closes the v1.5 scope gap: `suggest_next_observation()` now supports
all 8 pigauto trait types.

### zi_count

Hybrid metric: observing a missing zi_count cell reveals the gate
value (entropy reduction at the gate column, computed via the LP
binary formula) AND, with probability \eqn{p_{\mathrm{gate}}}
(current LP estimate at \eqn{s_{\mathrm{new}}}), reveals a
magnitude (variance reduction at the magnitude column, computed
via the BM Sherman-Morrison formula on the gate=1 subset).  Output
rows for zi_count populate BOTH `delta_var_total` (= probability-
weighted magnitude variance reduction) AND `delta_entropy_total`
(= gate entropy reduction).  `metric` is set to `"variance"` so
the row sorts on the magnitude scale; `delta_entropy_total` is
available for users who care about gate-uncertainty separately.

### multi_proportion

Per-component variance reduction summed across K CLR-z-scored
latent columns.  Per CLAUDE.md, multi_proportion rows are
fully observed OR fully missing (no partial K-component
observations), so `delta_var_total` is the K-component sum at each
fully-missing row.

### Implementation

`R/active_impute.R`:
- New dispatch branches for `zi_count` and `multi_proportion`
  in `suggest_next_observation()`.
- Reuses existing `bm_variance_reduction()` and
  `lp_entropy_reduction_binary()` helpers.
- New `needs_R_phy` / `needs_sim_phylo` derived flags clarify
  which kernels each trait type needs (zi_count needs both;
  multi_proportion needs R_phy only).

### Tests

4 new test_that blocks (`tests/testthat/test-active-impute.R`):

* `[active v2] zi_count: hybrid variance + entropy populated`
* `[active v2] zi_count: types argument can exclude zi_count`
* `[active v2] multi_proportion: per-component BM variance summed`
* `[active v2] multi_proportion: delta equals K-component sum`
  (verifies via independent recomputation against
  `bm_variance_reduction()` per component)

Total active-impute tests: 17 / 60 expects, all pass.

# pigauto 0.9.1.9008 (dev)

## NEW: `suggest_next_observation()` -- active-imputation guidance (2026-04-30)

For a fitted `pigauto_result` (from `impute()`), compute the
closed-form expected reduction in TOTAL predictive variance across
all currently-missing cells if each candidate cell were observed
next.  Useful for sampling-design guidance when measurement budget
is limited: which species, if observed next, would most reduce
imputation uncertainty across the rest of your tree?

### API

```r
suggest_next_observation(result, top_n = 10L,
                          by = c("cell", "species"))
```

Returns a `pigauto_active` data.frame (descending by
`delta_var_total`).  Columns:

* `by = "cell"`: `species`, `trait`, `type`, `delta_var_total`.
* `by = "species"`: `species`, `delta_var_total`,
  `n_traits_missing`.

### Math

Built on a Sherman-Morrison rank-1 inverse update of the BM
conditional MVN: adding species `s_new` to the observed set updates
`R_oo^{-1}` by a known closed form, and the variance reduction at
every other missing cell is a single scalar per candidate.

Closed form per candidate cell:

```
delta_V_total(s_new) = sigma2 * sum_{i in miss} D[i, k]^2 / alpha_k
```

where `D = R_mm - R_mo R_oo^{-1} R_om` is the residual matrix and
`alpha_k = D[k, k]` is the current relative leverage of cell `k`.

The formula assumes `sigma2` (REML variance) is held fixed -- the
standard active-learning convention.  Variance reduction depends
only on the geometry of which cells are observed, not on the
unknown value at `s_new`.

### Scope (v1.5, 2026-04-30 evening)

* Continuous-family traits (`continuous`, `count`, `ordinal`,
  `proportion`) -- variance reduction via the BM Sherman-Morrison
  closed form above.
* Binary + categorical traits (added 2026-04-30 evening) --
  expected entropy reduction via the label-propagation closed form:
  current LP probability \eqn{p_i} has entropy \eqn{H(p_i)};
  observing \eqn{s_{\mathrm{new}}} updates LP linearly via the
  similarity kernel; expected entropy after observation is averaged
  over \eqn{P(y_{\mathrm{new}})} = current LP estimate at
  \eqn{s_{\mathrm{new}}}.
* `zi_count` and `multi_proportion` not yet supported (silently
  skipped).
* Single-obs only.  Multi-obs deferred to v2.

**Variance and entropy are not directly comparable.**  The
default output mixes them by `delta` value, which is approximate
across metrics.  When precise ranking matters, filter by
`metric` ("variance" or "entropy") first.

### Historical rationale — novelty not established

This historical note described why the active-imputation helper was explored.
The helper is now documented only as a model-based BM/label-propagation proxy
ranking under its stated assumptions. It makes no uniqueness, novelty,
optimal-design, or field-gain claim.

### Files

* `R/active_impute.R` (new) -- 304 LOC, hosts
  `bm_variance_reduction()` (internal) and
  `suggest_next_observation()` (exported), plus
  `print.pigauto_active` S3 method.
* `R/impute.R` -- adds `tree` to the `pigauto_result` so
  `suggest_next_observation()` can recompute `R_phy` if it was
  freed in the post-fit cleanup block.
* `tests/testthat/test-active-impute.R` (new) -- 10 tests, 29
  expects.  Verifies closed-form against an independent fixed-
  sigma2 brute-force refit on a 20-tip fixture; descending order;
  by-species aggregation; multi-obs error path; discrete-skip.

### Smoke

On AVONET 300 with 90 cells masked across 4 continuous traits:
top-1 cell is `Chloephaga_rubidiceps Beak.Length_Culmen`,
delta_var_total = 2.99; top-1 species is `Chloephaga_rubidiceps`
with 2 currently-missing traits combining to delta = 3.23.

## NEW: `gate_method = "cv_folds"` -- cross-validated gate calibration (2026-04-30)

Closes the longest-standing open NEWS item: *"A future improvement
(cross-validated gate selection, ...) could close this further; not
in scope for this release."*

### What changed

`calibrate_gates()` and `fit_pigauto()` gain `gate_method =
"cv_folds"` (opt-in alongside the existing `"single_split"` default
and `"median_splits"` option).  When selected, val cells are
partitioned into `gate_cv_folds = 5L` (default) deterministic
non-overlapping folds; the existing grid + half-B-verify procedure
runs once per fold (`half_a` = K-1 training folds, `half_b` =
held-out fold), and the componentwise median of K winning weight
vectors becomes `w_final`.  Post-cal full-val invariant fires
unchanged.

### Compared to `"median_splits"`

| Property | median_splits | cv_folds |
|---|---|---|
| half_a per split | 1/2 of n_val | (K-1)/K of n_val |
| Number of splits | B=31 random | K=5 deterministic |
| Overlap | Random (each cell in many splits) | None |
| Statistical interpretation | Median of B noisy gate selections | Standard k-fold CV |

Larger training sets per split → less noisy w_k.  Standard CV gives
a cleaner story for users and reviewers.

### Motivation

The strict val-floor enforces `pigauto_val <= baseline_val`, but
val→test drift survives in 4/32 binary cells (per
`useful/MEMO_2026-04-29_discrete_bench_reruns.md`).  Per-trait gate
calibration overfits to the specific val cells because the same
cells score every candidate weight.  Larger training sets per
split reduce overfitting; non-overlapping folds give a true held-
out evaluation.

### Edge cases

* `gate_cv_folds < 2` errors with a clear message.
* `n_val < gate_cv_folds` caps `K_eff = n_val` so each fold has at
  least 1 cell.
* `n_val < 2` (CV ill-defined) falls back to a single split.
* Existing back-compat preserved: default `gate_method =
  "single_split"`, and the `"median_splits"` path is bit-identical
  to pre-fix.

### Tests

5 new tests in `tests/testthat/test-safety-floor.R` (under
"# CV-fold gate calibration"):

* Valid simplex output
* Deterministic for fixed seed
* Pure-MEAN snap when MEAN dominates (post-cal invariant fires)
* `n_val < K` graceful fallback
* `gate_cv_folds < 2` error

All pass.  Existing 24 safety-floor tests + B4 edge cases unchanged.

### Smoke (AVONET 300, 60 epochs, 1 imputation, 60 Mass + 60 Migration cells masked)

| gate_method | wall (s) | r_cal_gnn[col_3] |
|---|---|---|
| single_split | 82.6 | 0.000 |
| median_splits | 77.2 | 0.050 |
| cv_folds | 75.9 | 0.150 |

`cv_folds` is slightly faster (smaller per-split work) and selects
a non-zero GNN gate on the col where the others snap to BM.

### Bench (focused 3-way comparison on synthetic mixed-type)

`script/bench_cv_vs_median.R` runs a focused 3-way comparison on
a synthetic continuous + binary + categorical fixture (BM, lambda=1,
n=300, 30 % mask, 5 reps).  Test-set means across reps:

| Method | bin (acc) | cat3 (acc) | cont (RMSE) |
|---|---|---|---|
| single_split  | 0.8222 | 0.7356 | 1.0778 |
| median_splits | 0.8222 | 0.7356 | 1.0720 |
| **cv_folds**  | 0.8222 | 0.7356 | **1.0611** |

* **Continuous**: cv_folds reduces RMSE by 1.6 % vs single_split
  and by 1.0 % vs median_splits.  Modest but consistent across
  the 5 reps (per-rep cv_folds < median_splits in 4/5 reps).
* **Discrete**: identical across all three methods on this
  fixture.  At lambda=1 the strict val-floor snaps the gate to
  the pure-BM corner regardless of how the gate was selected,
  so the three methods produce identical class assignments.
  This is consistent with what the discrete-bench memo
  (`useful/MEMO_2026-04-29_discrete_bench_reruns.md`) showed:
  the val→test drift on 4/32 binary cells is val→test
  extrapolation noise, not gate-selection noise; cv_folds does
  not close it on this regime.  The hypothesis that larger
  training sets per split would close MORE of the val→test
  drift than median_splits is **not supported** by this
  fixture.  cv_folds is preferable for continuous traits but
  not transformative for discrete.

Full per-type bench reruns (`bench_binary.R`, `bench_categorical.R`,
`bench_zi_count.R` at multiple signal levels) deferred to a
later session.

## Strict val-floor v3 — type-conditional safety floor (2026-04-29)

A type-restriction bug in `R/fit_helpers.R::calibrate_gates` was
silently exempting binary, categorical, and zi_count traits from the
post-calibration "strict val-floor" invariant.  The buggy behaviour
let pigauto underperform its own baseline on the package's own
simulator benches (`bench_binary.md`, `bench_categorical.md`,
`bench_zi_count.md`):

* binary `signal_0.6` mean accuracy: −4.8 pp below baseline
* categorical `K_3` cat2: −12 pp below baseline
* zi_count `zf_0.2` zi1: +23 % RMSE above baseline

These violate the safety-floor's "pigauto cannot underperform its
own baseline" promise.  The bug was introduced 2026-04-23 with the
initial safety-floor commit (`28d8e45`); the type filter mirrored an
earlier continuous-only MSE evaluator and was not extended when the
simplex grid landed.

The fix splits the post-calibration invariant into two
type-specific blocks:

* **Discrete family** (binary, categorical, zi_count) gets a strict
  full-val-set check against both pure-BM and pure-MEAN corners; if
  the calibrated blend's val-loss exceeds either corner by 1e-12,
  the gate is overridden to whichever pure corner is better.
  Discrete losses are 0-1 / argmax step functions, so this strict
  check is well-conditioned at typical val sizes.
* **Continuous family** (continuous, count, ordinal, proportion)
  keeps the pre-2026-04-29 mean-only check verbatim (override only
  if the blend loses to pure-MEAN, never to pure-BM).  An
  intermediate fix that also added a strict pure-BM check for
  continuous types over-corrected on high-phylo-signal traits where
  the blend's val MSE is numerically equal to pure-BM's val MSE
  within sampling noise (AVONET Mass test RMSE went 386 → 659 in
  the over-strict variant); v3 reverts continuous to the original
  conservative check.
* **multi_proportion** is skipped (gate naturally closes via the
  legacy path; bench shows pigauto = baseline at every signal
  level).

Empirical evidence (CORRECTED 2026-04-30 per the Opus adversarial
review; the original tabulation here mistakenly averaged val + test
splits in the bench RDS, overstating the closure).  The user-facing
held-out **test-set** mean acc gap pigauto − baseline (lower-magnitude
= closer to baseline-parity floor):

| bench | Apr 17 (pre-bug) | Apr 28 (buggy) | Apr 29 (post-fix v3) |
|---|---|---|---|
| binary | −0.029 | −0.027 | **−0.014** |
| categorical | −0.031 | −0.026 | **−0.016** |
| zi_count (RMSE ratio) | 1.058 | 1.043 | **1.012** |

The strict val-floor closes ~50 % of the test-side regression on
binary and categorical (from −2.7 / −2.6 pp to −1.4 / −1.6 pp); the
remaining ~1.4 pp is val→test sampling drift.  zi_count test ratio
drops from 1.06 to 1.01 -- most of the regression closes, with a
small residual.  3 of 32 binary cells still drift ≥ 5 pp on test
(val→test extrapolation that no val-only floor can prevent).

The strict val-floor's invariant is enforced at **calibration time**
on the calibration-time loss surface
(`compute_corner_loss(g, val_row_idx, ...)`).  At predict time the
model runs additional refine_steps and mask_token substitution that
introduce a small (~5 %) drift; the
`tests/testthat/test-safety-floor.R` strict-floor invariant test
documents this with a `* 1.05` slack.  So the user-facing guarantee
is "pigauto val-loss ≤ baseline val-loss + 1e-12 at calibration time,
modulo ~5 % refine_step drift at predict time" -- not the bit-exact
"≤ 1e-12 everywhere" reading.

Continuous benchmarks (AVONET n=1500 single seed × N_IMP=5):
the originally-reported "v3 within MC-dropout noise of pre-fix"
landed on a particularly close pair of draws.  Re-running the same
seed × n × N_IMP three times produced Mass test RMSE = 377, 430, 504
-- the comparison is non-deterministic at this evidence level
(pooling order over the 5 MC dropout draws varies between R sessions).
A multi-seed × N_IMP=20 verification is queued; the single-seed
single-run evidence does NOT support strong claims about whether
v3 changed continuous performance, only that the change (if any)
is within run-to-run pooling noise on this dataset.

Per-cell variance survives in multiple binary cells (val→test
sampling drift).  The strict val-floor only guarantees
`pigauto_val_loss ≤ baseline_val_loss + 1e-12` (calibration time);
it does not guarantee `pigauto_test_loss ≤ baseline_test_loss`.  A
future improvement (cross-validated gate selection, epsilon-margin
tightening, or LP added as a corner option for ordinal) could
close this further; not in scope for this release.

R CMD check after the fix: 0 errors / 0 warnings / 0 notes.
Full `devtools::test()`: FAIL 0 / SKIP 2 / PASS 1081.

New regression test in `tests/testthat/test-safety-floor.R`:
`"strict val-floor: pigauto val-loss <= baseline val-loss per
trait, all types"` — fits on a mixed continuous + binary +
categorical + count fixture, recomputes val-loss for the
calibrated blend and the pure baseline, asserts blend ≤ baseline ×
1.05 for every trait.

Calibration evidence preserved at
`script/_strict_floor_v3_calibration/` (4-way comparison: pre-fix /
v1 over-strict / v2 intermediate / v3 current).  Memos:
`useful/MEMO_2026-04-29_*.md`.

## Per-trait ordinal baseline path selection (Opus #6, 2026-04-30)

`fit_baseline()` now computes BOTH the threshold-joint baseline (B3,
commit `a541dbd`) AND a per-column BM-via-MVN alternative for each
ordinal trait, then picks the lower-val-MSE path per trait against
`splits$val_idx`.  The chosen path is exposed as
`fit_baseline()$ordinal_path_chosen` (named character: latent col →
`"threshold_joint"` or `"bm_mvn"`).

Motivation: the AVONET-300 Phase 6 bench's Migration RMSE regressed
from 0.879 (Apr 16) to 0.975 (Apr 29) when B3 swapped the ordinal
baseline path from a label-propagation-equivalent BM-via-MVN to the
truncated-Gaussian threshold-joint approach.  At K=3 ordinals the
K−1 thresholds are pinned to a narrow band by phylopars EM,
producing systematically worse predictions than BM-via-MVN on
z-scored integer class.  See
`useful/MEMO_2026-04-29_phase6_migration_bisect.md`.

Per Opus's adversarial review #6, we did **not** ship a `K ≤ 3 → LP`
heuristic.  Instead the per-trait selection runs at every K and
the gate's safety-floor simplex no longer has to route around
threshold-joint output for low-K ordinals -- the lower-val-MSE
baseline is selected before the gate calibration sees it.

Scope: single-obs only (multi-obs ordinal selection is out of scope
for this fix; it would require species-level aggregation of the BM
alternative).  The code path is gated by `!multi_obs && !is.null(splits)`
and only activates when threshold-joint actually populated the
ordinal column.

Two regression tests in
`tests/testthat/test-joint-threshold-baseline.R`:

* `"fit_baseline picks per-trait ordinal path and reports it"` --
  smoke test on K=3 ordinal + continuous mixed data; verifies finite
  output and that `$ordinal_path_chosen` is one of the two valid
  values.
* `"fit_baseline ordinal selection picks BM when threshold-joint
  loses on val"` -- recomputes both paths' val MSE independently
  and asserts the selection picked the lower one.

## Adversarial-review fixes (Opus 2026-04-28)

Four correctness fixes surfaced by the Opus adversarial pass on
top of PR #49 (the safety-floor / mean-gate work). All four are
silent-failure modes that produced plausible-looking but invalid
output; none of them threw a useful error before this release.

- **HIGH — `multi_impute(draws_method = "conformal")` no longer
  collapses to zero between-draw variance on shuffled input.**
  `R/multi_impute.R::.sample_conformal_draw` now threads
  `input_row_order` so it correctly maps user-input mask indices
  to internal (tree-tip) row indices when perturbing
  `pred$imputed`. Previously, on any data frame whose rows are
  not already in tree-tip order, the sampler perturbed the
  wrong cells and `build_completed` re-aligned the unperturbed
  values back into the user's missing cells, producing M
  identical datasets and `var = 0` after pooling. Any prior
  Rubin's-rules pooling on shuffled-input multi-imputation was
  unreliable. Caught by a new shuffled-input variance regression
  test; pre-fix `per_cell_sd ≡ 0`, post-fix `> 1e-8` at every
  masked cell.

- **MEDIUM (opt-in) — `conformal_split_val` argument on
  `fit_pigauto()` lets users avoid the validation-set
  double-dipping that breaks split-conformal exchangeability.**
  When `TRUE`, the validation cells are split per-column into a
  calibration half (used by `calibrate_gates()` to pick the
  blend weights) and a conformal half (used to estimate the
  residual quantile). Reusing the same val cells for both
  selects the gate to minimise residual MSE on the very cells
  whose residuals drive the conformal quantile, producing
  systematic undercoverage that's most visible at small `n_val`
  (matches the `coverage_investigation` memo).
  Default is `FALSE` (pre-fix single-set behaviour) because
  forcing the split regresses the AVONET300 / OVR-categorical /
  BIEN safety-floor smoke benches by 2-26% on small-val
  datasets. Use `conformal_split_val = TRUE` when accurate 95%
  coverage matters more than bench-grade RMSE.

- **MEDIUM — `calibrate_gates` half-A loop is now NA-safe.**
  Mirrors the half-B fix from commit 573decd: when
  `loss_a_pure_bm` is non-finite (e.g. multi_proportion CLR
  latents whose half-A subset is too small for some component),
  `best_la` is now seeded with `Inf` and the legacy
  pure-BM-relative-gain filter is skipped rather than throwing
  `missing value where TRUE/FALSE needed`.

- **LOW — `predict.pigauto_fit` no longer produces a cryptic
  torch shape error when calibrated_gates is overridden with a
  vector of the wrong length.** Length 0 is now treated as "no
  calibration" (degrades gracefully to the learned-gate path);
  any other non-matching length errors with an explicit
  `"calibrated_gates has length k but the model has p latent
  column(s)"` message. Unblocks the AE-attribution ablation
  workflow used by `script/phase1_gnn_ablation.R`.

Each fix has a dedicated regression test:
`tests/testthat/test-multi-impute.R::"multi_impute(draws_method=\"conformal\") produces non-zero between-draw variance on shuffled input"`,
`tests/testthat/test-fit-predict.R::"conformal_split_val toggle changes conformal scores (no double-dipping)"`,
and
`tests/testthat/test-fit-predict.R::"predict.pigauto_fit catches wrong-length calibrated_gates override"`.

# pigauto 0.9.1.9006 (dev)

## Per-occurrence WorldClim covariates (v1.1 follow-up to B.2)

Fixes the core limitation of PR #47 (centroid-only bioclim extraction):
bioclim is now extracted at every GBIF occurrence point per species
(not just the centroid), so the IQR columns carry real range-breadth
signal instead of being constant zero. This is what actually lets the
safety-floor calibrator see a meaningful covariate input and open the
GNN gate on plants.

Validated by the honest-sim diagnostic
(`experiment/covariate-honest-sim`) which showed pigauto's architecture
can produce 32 % RMSE lift on strong-environment traits when
covariates carry real signal — something centroid-only bioclim
failed to deliver on plants.

### API

- `pull_gbif_centroids(..., store_points = FALSE)` — new arg,
  default `FALSE` preserves pre-v0.9.1.9006 cache format. When
  `TRUE`, persists the raw filtered lat/lon points in each species'
  cache RDS, enabling per-occurrence bioclim extraction.
- `pull_worldclim_per_species()` — no signature change.  Internally,
  `.wc_extract_one()` now prefers cached per-occurrence points,
  falling back to centroid only when `points` field is absent
  (legacy caches).

### Back-compat

Pre-v1.1 cache RDS files remain fully readable. Users who want
per-occurrence extraction upgrade their cache with one call:

```r
pull_gbif_centroids(sp_list,
  cache_dir = "script/data-cache/gbif",
  store_points = TRUE,
  refresh_cache = TRUE)   # one-time refresh
```

After that, subsequent calls are instantaneous (cache hit).

### Fixture regeneration

`tests/testthat/fixtures/worldclim_plants_300.rds` re-generated with
per-occurrence aggregation. IQR columns are now informative.

### Follow-ups

- Covariate-aware phylo-signal gate — nice-to-have for
  interpretability (gate de-triggers when covariates resolve weak-
  phylo-signal traits). NOT a blocker given the safety-floor
  calibrator opens the gate on its own.
- Full-scale plants bench (n=4,745) — operator-run via
  `script/bench_bien_worldclim.R`. Expected: SLA r >= 0.35,
  leaf_area r >= 0.30.

# pigauto 0.9.1.9005 (dev)

## WorldClim bioclim covariates (B.2)

New exported helper `pull_worldclim_per_species(species,
gbif_cache_dir, worldclim_cache_dir, ...)` extracts 19 WorldClim v2.1
bioclim variables at each species' GBIF occurrence points, aggregates
per species (median + IQR), and returns a 38-column numeric
data.frame ready for `impute(..., covariates = ...)`.

### What it does

1. Resolves each species's GBIF occurrence cache from
   `pull_gbif_centroids()` (B.1).
2. Downloads WorldClim v2.1 10-arc-minute raster stack (~500 MB) to
   `worldclim_cache_dir` on first call; sentinel file makes subsequent
   calls offline.
3. For each species, extracts bioclim values at its centroid (v1;
   per-occurrence extraction deferred to v1.1) via `terra::extract()`.
4. Aggregates to median + IQR per variable (38 columns total).
5. Caches the per-species extract as one RDS in
   `worldclim_cache_dir/extracts/`.

### Important interaction with the phylogenetic-signal gate

The `phylo_signal_gate` introduced in v0.9.1.9003 fires on *raw trait
values*, so traits with weak phylogenetic signal (e.g. plants SLA,
leaf_area, height_m) get routed directly to the grand-mean corner
BEFORE the GNN sees any covariates.  **To see bioclim lift those
traits, users must set `phylo_signal_gate = FALSE`:**

```r
cov_bio <- pull_worldclim_per_species(
  rownames(traits),
  gbif_cache_dir = "script/data-cache/gbif",
  worldclim_cache_dir = "script/data-cache/worldclim")
res <- impute(traits, tree, covariates = cov_bio,
              phylo_signal_gate = FALSE)   # <-- required
```

A follow-up spec ("covariate-aware phylo-signal gating") will compute
lambda on residuals-after-covariates so the gate composes cleanly with
covariates without the manual opt-out.

### Dependency

`terra` added to Suggests.  `pull_worldclim_per_species()` errors
with an install hint when `terra` is absent.

### Testing

- `tests/testthat/test-worldclim-covariates.R`: 20 offline
  expectations (cache key, aggregation, download sentinel, extract
  cache, NA handling).
- `tests/testthat/fixtures/worldclim_plants_300.rds`: pre-extracted
  fixture for 300 BIEN species.
- End-to-end smoke (NOT_CRAN-gated): bioclim lifts SLA or leaf_area
  RMSE by >= 10% on a BIEN 200-subset when combined with
  `phylo_signal_gate = FALSE`.

### Follow-ups

- True per-occurrence extraction (v1.1): extend B.1's GBIF cache to
  store raw lat/lon point lists, then aggregate bioclim at each point
  rather than at the centroid.
- SoilGrids (B.3): add 5-10 soil variables similarly.
- Covariate-aware phylo-signal gating: recompute lambda on
  residuals-after-covariates so the gate de-triggers automatically
  when covariates resolve weak-phylo-signal traits.

# pigauto 0.9.1.9004 (dev)

## GBIF range-centroid covariates

New exported helper `pull_gbif_centroids(species, cache_dir, ...)`
fetches species occurrence records from the Global Biodiversity
Information Facility (GBIF) and returns a data.frame of per-species
median lat/lon centroids ready for `impute(..., covariates = ...)`.

### What it does

For each species, pull_gbif_centroids():

1. Resolves the taxon via rgbif::name_backbone() (handles synonyms).
2. Fetches up to occurrence_limit records via rgbif::occ_search(
   hasCoordinate = TRUE), paginated at 300/call.
3. Drops records with hasGeospatialIssues = TRUE,
   basisOfRecord in c("FOSSIL_SPECIMEN", "LIVING_SPECIMEN"),
   or out-of-range coordinates.
4. Computes median lat / lon per species (centroids more robust than
   means to outliers).
5. Caches one RDS per species at cache_dir (strongly recommended to
   avoid GBIF rate-limit issues).

### Why it matters

Plant traits like SLA and leaf area are environment-driven. Even the
simplest geographic covariate -- a species range centroid from GBIF --
carries biogeographic signal that phylogeny alone doesn't. This is the
B.1 proof-of-pipe for the pigauto covariate path; the full B.2 spec
(WorldClim bioclim + SoilGrids raster extraction) follows.

### End-to-end smoke (BIEN 200-subset)

Adding GBIF centroids as covariates keeps SLA and leaf_area RMSE
within +10% of the no-cov baseline (ratios ~1.09 and ~1.01 at n=200).
At this sample size the val-to-test sampling noise dominates any
covariate lift signal; production-grade positive lift reserved for
the B.2 bioclim run at larger n.

### API

- pull_gbif_centroids(species, cache_dir = NULL,
                        occurrence_limit = 500L, sleep_ms = 100L,
                        verbose = TRUE, refresh_cache = FALSE)
- Returns data.frame with species / centroid_lat / centroid_lon /
  n_occurrences, rownames = species.

### Dependency

rgbif added to Suggests (not Imports). pull_gbif_centroids() fails
with a helpful install hint when rgbif is absent.

### Testing

- tests/testthat/test-gbif-centroids.R: 32 offline expectations (cache
  key, aggregation, filtering, cache hit/miss, public function
  integration via mocks).
- End-to-end fixture at tests/testthat/fixtures/gbif_plants_300.rds
  (259/300 species with valid centroids) + live smoke test gated by
  NOT_CRAN=TRUE environment variable.

### Follow-up (separate spec)

B.2: full WorldClim bioclim + SoilGrids extraction at each GBIF
occurrence, aggregated per species. Expected to lift plants RMSE
significantly more than centroids alone.
# pigauto 0.9.1.9003 (dev)

## Phylogenetic-signal gate

Default change since v0.9.1.9003: `impute()` / `fit_pigauto()` now
compute per-trait Pagel's lambda on training-observed cells and route
traits with `lambda < 0.2` to the grand-mean corner `(0, 0, 1)` of the
safety-floor simplex, skipping BM fitting and GNN training effort on
those traits. Complements the v0.9.1.9002 safety floor with an
explicit per-trait decision: "pigauto knows when phylogeny helps".

### Effect on existing benches

- Birds / mammals / fish / amphibians: zero traits gated (all lambda >= 0.2).
  Results bit-identical to v0.9.1.9002.
- Plants (BIEN x V.PhyloMaker2 n=500 smoke): 3 of 5 traits flagged as
  weak-signal (leaf_area, sla, height_m) and gated to grand mean.
  fit$phylo_gate_triggered reports which.

### API

- impute(..., phylo_signal_gate = TRUE, phylo_signal_threshold = 0.2,
   phylo_signal_method = "lambda") - new args.
- fit_pigauto() same pass-through.
- Fit object gains four new slots: phylo_signal_per_trait (named
  numeric lambda values), phylo_gate_triggered (named logical),
  phylo_signal_method, phylo_signal_threshold.

### Opt-out

phylo_signal_gate = FALSE reproduces v0.9.1.9002 safety-floor-only
behaviour bit-identically.

### Reporting

print.pigauto_fit() now surfaces a "Phylogenetic signal" section
listing gated vs passed traits when any trait was gated.

### Dependencies

phytools added to Suggests. When absent, phylo_signal_gate degrades
gracefully to FALSE (safety-floor-only) with a one-time warning.

# pigauto 0.9.1.9002 (dev)

## Safety floor: pigauto is never worse than the grand mean

Default change: `impute()` / `fit_pigauto()` / `multi_impute*` now run
with `safety_floor = TRUE`. The calibration grid post-training searches
a three-way convex combination of (BM baseline, GNN delta, grand mean)
on a 231-point simplex at step 0.05. Because the pure-mean corner
`(0, 0, 1)` is always a candidate in the grid, validation RMSE is
guaranteed by construction to satisfy `pigauto_val_RMSE <= mean_val_RMSE`
on every trait. On held-out test, the invariant holds up to
sampling-noise slack (tolerance +2% in the production canary,
verified on five taxa by `script/regress.R`).

### Effect on existing benches

- Birds, mammals, fish, amphibians: lift unchanged (within 1%).
- Plants: on weak-signal traits (`height_m`, `leaf_area`, `seed_mass`,
  `sla`) the calibrator opens `r_MEAN > 0` and the prediction falls
  toward the grand mean, fixing the boundary-case regression where
  pigauto was previously 15-101% worse than mean; `wood_density` lift
  preserved.

### API

- `impute(..., safety_floor = TRUE)` — new arg, defaults to TRUE.
- `fit_pigauto(..., safety_floor = TRUE)` — same.
- The fit object gains four new slots: `r_cal_bm`, `r_cal_gnn`,
  `r_cal_mean` (each a named numeric of length `p_latent`), and
  `mean_baseline_per_col`.
- `multi_impute()` / `multi_impute_trees()` propagate the mean term
  automatically via `predict.pigauto_fit()`; no signature change.
- Legacy v0.9.1 fit objects keep working via `%||%` fallback in
  `predict.pigauto_fit()`: when the new slots are absent, the 2-way
  blend `(1 - r_cal) * BM + r_cal * GNN` is reconstructed from the
  scalar `r_cal`.

### Opt-out

`safety_floor = FALSE` reproduces the v0.9.1 1-D calibration
bit-identically on the legacy path.

### Testing

- `tests/testthat/test-safety-floor.R`: smoke canary, ~3 min on MPS.
  23 `test_that` blocks, 75 expectations covering: simplex grid,
  mean-baseline scalar, calibrate_gates 3-way path, fit_pigauto
  integration, predict 3-way blend + legacy fallback, multi_impute
  propagation, multi_impute_trees share_gnn propagation, AVONET300
  regression (continuous RMSE within +2%, discrete accuracy within
  -2pp), plants safety smoke (cached BIEN n=1000, RMSE within +15%
  of grand mean).
- `script/regress.R`: full canary, ~20 min on MPS at n=1000 per taxon.
  Writes `script/regress_result.json` with per-bench pass/fail.

### Files

- `R/calibration_three_way.R`: new — `simplex_grid()`,
  `mean_baseline_scalar()` helpers.
- `R/fit_helpers.R`: `calibrate_gates()` now returns list of 3 weight
  vectors and optionally searches the simplex grid.
- `R/fit_pigauto.R`: computes `mean_baseline_per_col` from training
  cells; passes `safety_floor` through; stores the new slots.
- `R/predict_pigauto.R`: 3-way blend with `%||%` backward compat.
- `R/impute.R`: pass-through arg + roxygen.
- `R/multi_impute.R`, `R/multi_impute_trees.R`: roxygen only.
- `inst/extdata/legacy_fit_v091.rds`: fixture for backward-compat
  test.
- `data-raw/make_legacy_fit_v091.R`: one-shot fixture builder.
- `specs/2026-04-23-safety-floor-mean-gate-design.md`: design spec.
- `plans/2026-04-23-safety-floor-mean-gate.md`: implementation plan.

# pigauto 0.9.1.9000 (dev)

## Median pooling for MI on count / proportion / zi_count traits (fixes #40)

- New argument `pool_method = c("median", "mean")` on `impute()` and
  `predict.pigauto_fit()`.  Default `"median"` takes the per-cell
  median of the M decoded draws when `n_imputations > 1` for **count**,
  **proportion**, and **zi_count** magnitude traits — robust to
  dropout-noisy latents that get amplified by `expm1()` / `plogis()`
  decoders.  `"mean"` restores pre-v0.9.2 arithmetic-mean pooling.
- **Why this matters**: the PanTHERIA full-scale bench at n = 4,027
  flagged a pathological RMSE blow-up on `litter_size` at
  `n_imputations = 20` (default **RMSE 7.7, em5 RMSE 60.0**) — a single
  dropout-noisy latent draw at ~+5 SD decoded to thousands and
  contaminated the mean.  With median pooling the RMSE returns to
  `n_imputations = 1` scale.  Coverage was unaffected (conformal ≥ 0.95,
  MC-dropout ≥ 0.92); this is purely a point-estimate fix.
- **Continuous / ordinal / binary / categorical** traits are
  unaffected — linear or probability-averaged decoders don't amplify
  latent outliers the same way.  `pool_method` has no effect on them.
- New test file `tests/testthat/test-count-mi-pooling.R` guards the
  robustness: 5-draw synthetic with one injected outlier of 1000 on a
  count trait returns median = 2 (expected) but mean ≈ 202 (bug).
## PanTHERIA mammal benchmark (second real-data validation)

Second real-data benchmark for pigauto after AVONET (birds). Tests the
"general-purpose phylogenetic trait imputation" claim on a different
taxon with a different trait mix.

- **`script/fetch_pantheria_and_tree.R`** — one-shot downloader. Fetches
  PanTHERIA (Jones et al. 2009, *Ecology*) from the ESA archive and
  builds a **taxonomy-derived cladogram** from the Order/Family/Genus/
  Species columns via `ape::as.phylo.formula()` + Grafen branch lengths.
  Not a time-calibrated phylogeny, but encodes the hierarchical
  taxonomic structure pigauto's phylo prior uses. Self-contained; no
  external tree-database dependency.
- **`script/bench_pantheria_full.R`** — full-scale bench on ~4,629 mammals
  × 8 canonical traits (body mass, head-body length, gestation length,
  litter size, max longevity, diet breadth, habitat breadth,
  terrestriality), MCAR 30% per trait. `pigauto_default` +
  `pigauto_em5` vs `mean_baseline`.
- **`script/bench_pantheria_bace_head_to_head.R`** — stratified 500-
  species subset with optional `BACE::bace()` for cross-package parity
  (graceful `requireNamespace` skip when BACE isn't available).
- **`script/make_pantheria_summary_html.R`** — aggregate landing page
  linked from the validation suite alongside the Phase 8 summary.
- Two new rows in the pkgdown validation suite table for the full
  bench + BACE head-to-head.
## Phase 8: discriminative benchmark suite (complete)

Five reproducible bench scripts + one aggregate report, all linked from
the pkgdown validation suite. No `R/` code changes; bench infrastructure
only.

- **`script/bench_signal_sweep.R`** — Pagel's λ ∈ {0.1, 0.3, 0.5, 0.7,
  0.9, 1.0} × mixed-type traits (2 cont + 1 bin + 1 cat K=3) × 4 methods
  × 3 reps. Headline: at λ = 1.0 pigauto reaches **94.4% binary accuracy
  vs `mean_baseline` 76.3%**; at λ = 0.1 all methods collapse near chance
  (expected — no signal).
- **`script/bench_bace_avonet_head_to_head.R`** — `pigauto_default` vs
  `pigauto_em5` vs optional `BACE::bace()` on `avonet300`/`tree300` with
  identical splits. Graceful `requireNamespace` guard when BACE is
  unavailable. Honest finding: Phase 6 EM does NOT universally beat the
  plug-in at n = 300 (default **80.5% vs em5 65.9%** on Trophic.Level),
  consistent with the "Calibration at small n" caveat from v0.9.1 — EM
  is opt-in for a reason.
- **`script/bench_correlation_sweep.R`** (Phase 8.1) — cross-trait
  correlation ρ ∈ {0, 0.2, 0.4, 0.6, 0.8} × 4 continuous traits × 3 reps.
  pigauto delivers consistent **6–10× RMSE reduction** over `mean_baseline`
  across all ρ (0.07–0.14 vs 0.64–0.80). Pearson r averages 0.97 at all ρ.
- **`script/bench_evo_model_sweep.R`** (Phase 8.2) — 4 evolutionary
  models × 3 reps. BM RMSE 0.13 (6× lift over mean); OU 0.32 (3×);
  **regime_shift 0.07 (14×)**; nonlinear 0.63 (1.6× — pigauto struggles
  on genuinely non-BM correlations, Pearson r drops to 0.69). Honest
  graceful-degradation story.
- **`script/bench_clade_missingness.R`** (Phase 8.3) — realistic MAR
  pattern via random-clade masking on focal trait. At every target_frac
  tested pigauto maintains **Pearson r ≥ 0.96** and RMSE **5–8× lower**
  than `mean_baseline`: 0.10→0.18 vs 0.99 (r 0.97); 0.25→0.14 vs 1.11
  (r 0.97); 0.40→0.16 vs 1.16 (r 0.96). Strong validation of pigauto's
  phylo prior in the realistic missingness regime (real databases
  undersample clades, not random species). Clade-picker caps at
  `target_frac` to avoid degenerate 100%-masked runs.
- **`script/phase8_summary.html`** — aggregate TL;DR + sub-report links
  + reproducibility block (package versions, `sessionInfo()`).
- Validation suite (`pkgdown/assets/validation_suite.html`) gains five
  new rows, one per bench, with graceful `pending` fallback on missing
  RDS files.
## Taxonomic-breadth benchmarks: 4 vertebrate classes + plant boundary case

Real-data benches now cover four vertebrate classes plus a plants
run that establishes the scope of phylogenetic imputation. All use
30% MCAR held-out, seed 2026, and report both conformal and
MC-dropout 95% coverage alongside RMSE / accuracy. The vertebrate
benches consistently lift point estimates by 27-75% RMSE /
10-40 pp accuracy; the plants bench is the first honest
boundary-case result, with a clean wood_density lift but r ≤ 0.21
on four other traits, attributable to weak phylogenetic signal in
pooled BIEN species means and random polytomy resolution in
V.PhyloMaker2 (details below). **Conformal coverage still lands at
0.90-0.98 on plants**, so the uncertainty story generalises across
the kingdom jump even where point estimates do not.

- **Birds** (`script/bench_avonet9993_bace_n3000.rds`, Vulcan L40S):
  AVONET n=3,000 subset x 7 traits. Mass RMSE -45%, Beak -55%,
  Tarsus -46%, Wing -57%; Trophic.Level accuracy +16 pp;
  Primary.Lifestyle +13 pp. Conformal 0.94-0.96.
  New driver `script/bench_avonet_full_local.R` runs the full
  n=9,993 locally on Mac MPS (Vulcan hit a predict-stage OOM at
  this scale); overnight job, HTML generator
  `script/make_bench_avonet_full_local_html.R` ready.
- **Mammals** (from `feature/bench-pantheria`): PanTHERIA n=4,027 x
  8 traits. **terrestriality accuracy 0.55 -> 0.95 (+40 pp)**;
  body_mass_g RMSE -27%, head_body_length -75%; diet/habitat
  breadth +10 pp each. Conformal 0.93-0.96.
- **Fish** (`script/bench_fishbase.rds`, Mac MPS):
  FishBase x fishtree n=10,654 x 6 traits.
  **Vulnerability RMSE -45%**, Length -38% (r=0.81), BodyShapeI
  accuracy +31 pp; Troph -23%, Depth -10%; Weight improved from
  r=0.04 (noise) to r=0.42 under the new median-pool MI fix.
- **Amphibians** (`script/bench_amphibio.rds`, Mac MPS): AmphiBIO
  n=5,237 x 2 continuous traits. **Body_size_mm RMSE 89 -> 44
  (-51%)**, Body_mass_g -27% (r=0.98). Continuous-only v1 --
  AmphiBIO binary / categorical columns hit a character/double
  type mismatch in the threshold-joint baseline, parked for
  v0.9.2. Calibrated gates = 0 on both traits: pigauto's GNN
  correctly recognises that the Level-C joint MVN baseline is
  already optimal, and still beats the mean baseline by 27-51%
  because the BM baseline captures cross-trait correlation +
  phylogenetic signal.
- **Plants** (`script/bench_bien.R`, honest boundary-case finding):
  BIEN x V.PhyloMaker2 at n=4,745 species, n_imputations=20.
  Only `wood_density` lifts (-6% RMSE, r=0.43); `height_m`, `sla`,
  `seed_mass`, `leaf_area` show r ≤ 0.21 and are 15-101% *worse*
  than grand mean on RMSE. Root cause is in the data, not pigauto:
  (i) BIEN species means are pooled from heterogeneous individual
  observations, diluting phylogenetic signal, and (ii) V.PhyloMaker2
  scenario S3 resolves within-genus polytomies randomly, so most
  species sit behind random branches relative to the Smith & Brown
  2018 backbone. pigauto's gate safety contains the damage: on
  weak-signal traits the calibrated gate closes to 0 and the
  pipeline degrades gracefully to the (also weak) BM prior rather
  than blowing up. **Conformal coverage still lands at 0.90-0.98
  on all 5 traits** -- the distribution-free uncertainty story
  holds even when point estimates are weak, separating the UQ
  narrative (always robust) from the point-estimate narrative
  (taxon-dependent). A first pass at `n_imputations = 1` showed
  `height_m` RMSE blowing up to 47.7 via Jensen exp()-decode bias;
  rerunning at `n_imputations = 20` activated the `dc8cffa`
  median-pool MI correction and dropped it to 15.15. The weak-
  signal result is what remains after that fix -- it is a property
  of BIEN x V.PhyloMaker2 at this species pool, not a pigauto
  regression. See `script/bench_bien.html` for the full honest
  reading and the in-page Jensen note.

Validation suite (`pkgdown/assets/validation_suite.html`) and the
paper-draft summary (`useful/results_summary.md`) collect all
numbers in one place.

## FishBase + fishtree benchmark (vertebrate breadth triad complete)

- New `script/bench_fishbase.R` benchmarks pigauto on the intersection
  of `fishtree::fishtree_phylogeny()` (Rabosky et al. 2018) and
  rfishbase's `load_taxa() + species() + ecology()` -- 10,654 species
  with 6 mixed-type traits (Length, Weight, BodyShapeI, DepthRangeDeep,
  Vulnerability, Troph). Completes the vertebrate breadth triad:
  birds (AVONET), mammals (PanTHERIA), fish (FishBase + fishtree).
- Full-scope result on Apple Silicon MPS (2.5 hr wall, post median-
  pool fix dc8cffa):
  Vulnerability RMSE 17.9 → 9.9 (-45%); Length RMSE 41.2 → 25.5
  (-38%, r=0.81); BodyShapeI accuracy 0.46 → 0.78 (+31 pp);
  Troph RMSE -23%; DepthRangeDeep RMSE -10%; Weight RMSE -3%
  (r=0.42 vs 0.04 under mean pool).
- HTML generator: `script/make_bench_fishbase_html.R` + pkgdown
  mirror at `pkgdown/assets/dev/bench_fishbase.html`.

## MI-pool robustness: median pooling for decode-amplifying traits

- `pool_imputations()` now uses **median pooling** across decoded
  values for all trait types where the decode step amplifies
  dropout-noisy draws: log-transformed continuous (new), count
  (extended), zi_count (extended), and proportion (new). Untransformed
  continuous keeps mean pooling (backward-compat default).
- Rationale: when `n_imputations > 1`, a few dropout-noisy latent
  draws with high-tail values decode via `expm1()` / `plogis()` to
  absurd magnitudes that dominate `rowMeans()`. Median is the
  outlier-robust pooling choice that matches PR #41's approach for
  count / proportion, now extended across the full set of
  decode-amplifying trait types.
- Concrete example: on the FishBase n=10,654 bench, pigauto's Length
  RMSE was 3,718 vs mean-baseline's 41 under the old mean-pool
  scheme -- a pure decode artefact (the calibrated gate on Length
  was 0). Median pool eliminates the artefact without retraining.
- Binary / categorical / ordinal pooling is unchanged (mean of
  probabilities / rowMeans of integer classes is correct there).
- 4 new regression tests in `test-mi-pool-robust.R` cover the four
  trait types that switched to median, verifying that a single
  extreme draw does not dominate the pooled output.

## GPU memory fix at predict stage (large n)

- `fit_pigauto()` now moves its returned `model_state` to CPU and
  calls `torch::cuda_empty_cache()` before returning, so the training
  run's activations, optimizer state, and per-epoch intermediate
  tensors can be reclaimed by torch's CUDA caching allocator. Prior
  to this fix, the fit object held GPU tensor refs that kept
  ~40 GB of training-time memory resident, and the downstream
  `predict()` path OOM'd on any card with <= 80 GB at n >= 5000.
- `impute()` now calls `gc()` + `torch::cuda_empty_cache()` between
  `fit_pigauto()` and `predict()` as belt-and-braces.
- Reproducer: Vulcan L40S (46 GB) at n=5000 or n=9993, default or
  compact config; predicted in 382 MB / 192 MB / 762 MB allocations
  on a 43 GB-already-used GPU. All four configurations on 2026-04-21
  died at the same step with the same root cause.
- No behavioural change for users: same `pigauto_fit` shape,
  `predict()` output identical; just no longer OOM at scale.

## Phase 7 EM: off-diagonal conditioning (opt-in, on top of Phase 6)

- New argument `em_offdiag = FALSE` on `impute()` and `fit_baseline()`.
  When `TRUE` AND `em_iterations >= 2L`, each binary/ordinal liability
  cell's prior at iteration `k + 1` is the full conditional-MVN
  `(mu, sd)` given the posterior liability of other traits at iteration
  `k`. This means observing one discrete trait shifts (not just
  tightens) the prior on correlated other traits — the off-diagonal
  entries of `Σ` now enter the E-step, instead of being ignored as in
  Phase 6.
- `em_offdiag = FALSE` default preserves Phase 6 behaviour byte-for-byte.
- `em_offdiag = TRUE` with `em_iterations < 2L` is silently clamped
  (iter 0 has no EM; iter 1 is plug-in with no previous Σ to condition
  on).
- **Scope**: binary + ordinal only. OVR categorical stays on Phase 6
  diagonal — going off-diagonal on OVR would re-couple the K classes
  and reintroduce the rank-(K − 1) singular-matrix instability that OVR
  was built to dodge.
- Missing-pattern handling: cells with all-NA other-trait posteriors
  fall back to the unconditional Phase 6 prior; cells with partial-NA
  use a restricted conditional on the observed subset.
- `em_state` gains `em_offdiag` field.

## Phase 6 EM for threshold-joint baseline (opt-in)

- New argument `em_iterations = 0L` on `impute()` and `fit_baseline()`.
  When `>= 1`, the threshold-joint path (binary + ordinal + OVR
  categorical) iterates: the BM rate `Σ` learned by
  `Rphylopars::phylopars()` at iteration `k` is fed back as the
  per-trait prior SD at iteration `k + 1`, up to `em_iterations` times
  (default 5 when enabled) or until
  `||Σ_k - Σ_{k-1}||_F / ||Σ_{k-1}||_F < em_tol` (default 1e-3). Closes
  the final open item from the v0.9.0 "Deferred to future releases" list.
- Default `em_iterations = 0L` preserves v0.9.1 output byte-for-byte.
- Under independent-discrete data the EM path converges in 1-2 iters
  at the plug-in answer (no free lunch, no harm). Under
  correlated-discrete data (ρ >= 0.5), the prior tightens and
  discrete-trait accuracy typically gains a few pp.
- Full off-diagonal conditioning on `Σ` is deferred to a future Phase 7.
  Phase 6 uses `sqrt(diag(Σ))` only.

---

# pigauto 0.9.1 (2026-04-19)

pigauto 0.9.1 is a consolidation release on top of 0.9.0. Two headline
improvements: (a) **tree-sharing GNN is now the default** in
`multi_impute_trees()` for historical descriptive sensitivity work; and (b) **opt-in
calibration smoothers** (bootstrap conformal, median-over-splits gate,
low-val-cells warning) for small-n regimes. This release also ships the
three post-0.9.0 feature branches (B1 soft-liability, B2 rate-aware
attention, B3 full-threshold ordinal baseline), a 9,993-species AVONET
missingness sweep, a separate single-replicate timing curve through 5,000
tips, and a clean `R CMD check` (0 errors / 0 warnings / 1 note, down from
1 / 4 / 3 on v0.9.0).

## Calibration diagnostics and opt-in smoothing for small-n regimes

- New `fit_pigauto()` argument `min_val_cells = 10L`. Warns at fit time
  if any trait had fewer than this many validation cells available for
  gate calibration and conformal-score estimation. Default of 10 is the
  floor of pathological territory (operational target is 20-30).
- New optional `gate_method = "median_splits"` runs the half-A / half-B
  grid search on `gate_splits_B = 31L` random splits and takes the
  median best-gate. Small empirical benefit at small `n_val` (gate SD
  0.406 → 0.360 across 10 seeds on the calibration sim). Default stays
  `"single_split"` for backward compat.
- New optional `conformal_method = "bootstrap"` averages the conformal
  quantile across `conformal_bootstrap_B = 500L` bootstrap resamples of
  the val residuals. Empirically reduces conformal-score variance ~30%
  but **does not** reliably improve 95%-interval coverage stability on
  the evaluation sim. Shipped as experimental; default stays
  `"split"`.
- Roxygen for `fit_pigauto()` gains a `@section Calibration at small n:`
  explaining when the 95% intervals should be treated as approximate.
  Short version: at n_val < 20 the split-conformal guarantee degrades;
  increase `missing_frac` or collect more species rather than relying
  on estimator smoothing.

## Historical tree workflow — now unsupported for pooling or inference

- New default `share_gnn = TRUE` in `multi_impute_trees()`. The GNN is
  trained once on a reference tree (MCC via `phangorn::maxCladeCred`,
  fallback `trees[[1]]`) and reused across posterior trees, with only
  the BM baseline recomputed per tree. This historical feature is now
  descriptive sensitivity only: do not send its completions to downstream
  fitting or pooling, and do not interpret them as MI, Rubin results, SEs,
  or FMI.
- The historical `m_per_tree` setting remains part of the API but does not
  create an inference-supported tree workflow.
- Opt-out: `share_gnn = FALSE` restores the pre-v0.9.1 per-tree fit
  path for users who need exact per-tree model independence.
- New optional arg `reference_tree` lets users override the MCC choice.
- `predict.pigauto_fit()` gains a `baseline_override` argument (mostly
  internal — used by the shared-GNN path).
- New Suggests: `phangorn` (for `maxCladeCred()`).
- Historical tree-sensitivity analysis: changes across trees may be described,
  but they are not calibrated uncertainty or downstream inferential output.

## Full threshold-model ordinal baseline (B3)

- Ordinal traits now use proper interval-truncated Gaussian E-step
  in the Level-C baseline instead of z-scored integer passthrough.
  Observing "class 3 out of 5" constrains the liability to the
  interval [threshold_2, threshold_3] rather than treating it as a
  point value. The liability joins the joint Rphylopars fit alongside
  continuous + binary traits.
- New internal decoder: `decode_ordinal_liability()` converts the
  Rphylopars liability posterior back to z-scored integer class for
  downstream GNN compatibility.
- `fit_baseline()` threshold-joint dispatch now fires when ordinal
  cols are present (in addition to binary / categorical). Ordinal
  cols that can't be populated (e.g., <2 observations) fall back to
  per-column BM unchanged.

## Rate-aware message passing via learnable per-head Gaussian bandwidth (B2)

- `GraphTransformerBlock` attention bias now uses learnable per-head
  Gaussian bandwidth computed from raw squared cophenetic distances:
  `bias_h = -D_sq / (2 * softplus(log_bw_h)^2)`. Each head can learn
  its own phylogenetic scale — tight for fast-evolving traits, broad
  for conserved traits. Replaces the fixed `adj_bias_scale * log(adj)`
  formulation.
- `build_phylo_graph()` returns `D_sq` (squared cophenetic distances)
  alongside `adj`. Persists through training (not freed like `D`).
- Backward compat: when `D_sq = NULL` (pre-B2 saved fits), the old
  `log(adj)` path fires unchanged. Legacy attention path (`use_transformer_blocks = FALSE`) is completely unaffected.

## Soft-liability E-step for multi-obs aggregation (B1)

- New argument `multi_obs_aggregation = c("hard", "soft")` on `impute()`
  and `fit_baseline()`. Default `"hard"` preserves v0.9.0 behaviour.
  `"soft"` uses Rao-Blackwell convex-combination E-step for binary and
  categorical traits: a species with 6/10 class-1 observations now
  produces a less-extreme posterior liability than 10/10, fixing the
  threshold-at-0.5 / argmax-one-hot information loss from Phase 10.
- New helpers: `estep_liability_binary_soft(p, mu_prior, sd_prior)` and
  `estep_liability_categorical_soft(p_vec, mu_prior, sd_prior)` in
  `R/liability.R`. Both reduce to their hard counterparts at boundary
  (one-hot) proportions; both return the prior mean at maximum ambiguity
  (p = 0.5 for binary, uniform for categorical).
- `aggregate_to_species()` gains `soft_aggregate` flag: when TRUE,
  preserves species-level proportions instead of thresholding/argmax.
- Benchmark: binary accuracy consistently improves +1.4–2.4pp across
  all 3 phylogenetic-signal regimes. Categorical shows +2.0pp at high
  signal but mixed results at moderate/low signal (hard threshold
  sometimes snaps to the correct majority class by luck).

## Large-dataset and scaling validation

- **AVONET 9,993 + BirdTree missingness sweep** (`script/bench_avonet_missingness.R`).
  Mean / mode vs BM baseline vs pigauto at 20% / 50% / 80% missing, run
  from Compute Canada (Narval; one run per missingness setting). At 80%
  missing, continuous RMSE matches BM for all four traits. Across the two
  categorical traits and three settings, pigauto accuracy differs from BM
  by −4.1 to +4.2 percentage points; the direction varies by trait and
  setting. These are descriptive results from this run, with no uncertainty
  estimates from repeated runs. Output: `bench_avonet_missingness.rds` +
  `bench_avonet_missingness.md`, rendered into the pkgdown validation
  suite.
- **Single-replicate timing curve** (`script/bench_scaling_v090.R`).
  This v0.9.0 run measured per-stage wall time and R heap use at
  n ∈ {100, 300, 1,000, 3,000, 5,000}, with four traits and 25% MCAR
  missingness. It completed the 5,000-tip case in 23.1 minutes overall;
  graph construction used about 1,971 MB of R heap at that size. The
  recorded run did not include 7,500 or 10,000 tips, so it does not support
  a current 10,000-tip runtime claim. Results are in
  `script/bench_scaling_v090.md` and `script/bench_scaling_v090.log`.

## Benchmarks

- `bench_covariate_sim.R` rerun on v0.9.0 (previously pinned to v0.6.0).
  Now the reference entry for the environmental-covariates path in the
  validation suite.
- `bench_multi_obs_mixed.R` output regenerated with the B1 soft E-step
  path enabled; captures the +12–28pp categorical lift under soft
  aggregation vs hard.

## Historical tree workflow — now unsupported

- This historical documentation entry described tree completions as a
  downstream MI workflow. Current tree completions are descriptive sensitivity
  only: do not fit or pool them, and do not interpret variation as Rubin
  results, standard errors, or FMI. See `vignettes/tree-uncertainty.Rmd` for
  the current descriptive boundary.
- pkgdown trait-type consistency pass: `zi_count` and `multi_proportion`
  are now listed everywhere alongside the other six trait types
  (Getting Started, Mixed Types, the validation suite, and the README).

## Internal

- **`R CMD check` clean**: 0 errors / 0 warnings / 1 note, down from
  1 / 4 / 3 on v0.9.0. The remaining note is the `BACE` in-tree
  "Package sources not in a standard location" flag, which is a
  deliberate `.Rbuildignore` choice so BACE ships as a comparison
  reference without being part of the installed pigauto package.
- **Compute Canada SLURM bundles**. `submit_v090_cloud/` (Narval;
  renamed clusters after the 2026 Alliance Canada infrastructure
  renewal — Cedar → Fir etc.) ships one-shot scripts for the AVONET
  missingness sweep and the scaling curve. `submit_v090_vulcan/` (PAICE
  account `aip-snakagaw`) ships a SLURM array driver for the 60-cell
  calibration-coverage grid.
- **pkgdown CI path filter**: the pkgdown workflow now only rebuilds on
  changes to user-facing files (`R/`, `vignettes/`, `pkgdown/`,
  `README.md`, `NEWS.md`, `DESCRIPTION`). Saves ~50% of the
  GitHub Actions minutes previously consumed by pigauto PR checks.
- **Gap fixes**: replaced a hardcoded worktree path in
  `bench_multi_obs_mixed.R` with a portable relative path; refreshed
  the bench_multi_obs_mixed `.rds`.

---

# pigauto 0.9.0 (2026-04-16)

pigauto 0.9.0 is a large release that ships two complementary upgrades:
a **Level-C phylogenetic baseline** (captures cross-trait correlation
and threshold structure), and a **Graph Transformer GNN backbone**
(replaces the 2-layer single-head attention stack with a proper
multi-head transformer). Both are gate-safe — pigauto still closes its
per-trait gate when the baseline is already optimal, so high-phylo-signal
datasets retain identical behaviour to v0.7.0.

## Level-C baseline improvements

A new family of joint multivariate baselines replaces per-column
Brownian motion + label propagation on datasets where cross-trait
correlation carries signal.

- **Liability encoding (`R/liability.R`)**. Every trait type now has an
  explicit liability interpretation: continuous types are their own
  liability; binary uses a 1D threshold at 0; ordinal uses K-1
  thresholds; categorical uses K liabilities with an argmax constraint.
  A single dispatcher `estep_liability(tm, observed, mu_prior, sd_prior)`
  returns posterior mean/variance of the underlying liability given an
  observation. This is the foundation the joint paths below build on.

- **Joint multivariate BM baseline (`R/joint_mvn_baseline.R`)**. When
  Rphylopars is installed and the dataset has ≥2 BM-eligible latent
  columns, the baseline now fits a single joint multivariate BM across
  continuous, count, ordinal, proportion, and ZI-magnitude cols via
  `Rphylopars::phylopars()`, capturing phylogenetic correlation across
  traits. Benchmark on correlated simulated BM data:
  **33.7% RMSE lift** vs per-column BM (`bench_joint_baseline.R`).

- **Threshold-joint binary baseline (`R/joint_threshold_baseline.R`)**.
  Binary traits get a truncated-Gaussian E-step posterior mean via
  `estep_liability_binary` and join the joint MVN alongside continuous
  traits. Decoded back to `logit(P(y=1))` so BCE and gate math are
  unchanged. Benchmark: 3/3 scenarios with ≥2pp accuracy lift over the
  LP baseline, peaking at **+16pp** at rho = 0.6
  (`bench_binary_joint.R`).

- **OVR categorical baseline (`R/ovr_categorical.R`)**. Each K-class
  categorical trait is decomposed into K independent "is_class_k vs
  rest" binary threshold fits, then normalised into a row-stochastic
  distribution. Historical comparator figures for this path are withdrawn as
  current evidence; the external comparator gate remains open. The K-independent-fits path
  sidesteps the rank-(K-1) numerical instability that made earlier
  single-fit approaches unstable; each individual fit has only one
  categorical-related column.

- **ZI-count gate routing**. The binary gate col of zero-inflated count
  traits now joins the threshold-joint path alongside binaries (the
  magnitude col already rode the Phase-2 joint MVN).

- **Graceful fallback throughout**. Any Level-C path that can't fit
  (Rphylopars missing, too few observations per column, multi_proportion
  trait present) falls through to the legacy per-column BM + LP paths
  without user-visible breakage.

## GNN improvements

- **Graph Transformer backbone (`R/graph_transformer_block.R`)**. The
  2-layer single-head attention stack is replaced by `n_gnn_layers`
  instances of a `GraphTransformerBlock` — multi-head attention (default
  4 heads) with learnable per-head `log(adj + eps)` bias (so the phylo
  prior is respected by each head independently), feed-forward network
  (default 4× width), pre-norm, two residual skips. FFN output
  projection initialises to zero so each block starts near-identity,
  preserving pigauto's gate-closed-at-init safety.

- **New hyperparameters on `ResidualPhyloDAE`** and `fit_pigauto()`:
  `use_transformer_blocks = TRUE` (new default), `n_heads = 4L`,
  `ffn_mult = 4L`. The legacy architecture is fully preserved behind
  `use_transformer_blocks = FALSE` and reproduces pre-0.9.0 numbers
  exactly. Pre-0.9.0 saved `pigauto_fit` objects reconstruct via the
  legacy path automatically.

- **Empirical characterisation**. On the 4-scenario discriminative
  benchmark the transformer and legacy GNN produce identical predictions
  in high-signal regimes (gate closes to zero — architecture below the
  gate is irrelevant) and the transformer shows small RMSE lift in
  moderate/low signal scenarios where the gate stays partly open.
  Runtime is ~25–30% slower per fit. Larger transformer gains likely
  need self-supervised pretraining on a large tree corpus (future work).

## Multi-observation unlock

- **Multi-obs data now uses Level-C paths**. Previously the joint MVN,
  threshold-joint, and one-versus-rest categorical paths refused multi-obs input via
  four `!multi_obs` guards in `fit_baseline()`. Those guards are all
  removed; multi-obs data is aggregated to species level inside each
  Level-C helper via a new internal `aggregate_to_species()` helper.
  Aggregation rules: mean for continuous-family, threshold-at-0.5 for
  binary/ZI-gate, argmax-one-hot for categorical. Splits are
  mask-then-aggregated so val/test leakage is impossible; single-obs
  data passes through unchanged.

- **Benchmark (`bench_multi_obs_mixed.R`)**. On a synthetic multi-obs
  mixed-type simulation (150 species, 2 continuous + 1 binary + 1 K=4
  categorical, Poisson-5 obs per species), the Level-C path beats
  the LP path by **+12–28pp categorical accuracy** and **+5–7.5pp
  binary accuracy** across all three phylogenetic-signal regimes.

- **Aggregation caveat**. Binary/categorical aggregation is lossy —
  a species with split observations (e.g., 6/10 class-1) becomes a
  single class-1 observation at species level. For datasets with
  strong within-species variability on discrete traits, prefer
  single-obs mode with a user-computed species-level summary.

## Benchmarks

Nine new or reran benchmark reports quantifying the release's impact:

- `bench_joint_baseline.R` — Phase-2 joint MVN A/B on correlated BM data.
- `bench_binary_joint.R` — Phase-3 threshold-joint A/B on binary traits.
- `bench_discriminative.R` + `bench_discriminative_phase9.R` — 4-scenario
  mixed-signal sweep, including the transformer vs legacy GNN A/B.
- `bench_avonet_phase6.R` — post-Phase-6 AVONET 300 vs LP baseline.
- `bench_categorical_joint.R` — OVR K-fits A/B on synthetic categorical
  data.
- `bench_covariate_sim.R` — rerun on 0.9.0. Shows **−10.6% RMSE** on the
  low-phylo-strong-env scenario vs pre-Phase-6. Pre-0.9.0 snapshot in
  `bench_covariate_sim_preP6.md`.
- `bench_multi_obs.R` — rerun on 0.9.0. Numbers unchanged from pre-0.9.0
  (bench is single-trait so it can't exercise Level-C dispatch
  conditions; `bench_multi_obs_mixed.R` is the correct validator).
- `bench_multi_obs_mixed.R` — new synthetic mixed-type multi-obs
  benchmark specifically to validate Phase 10's multi-obs unlock.

## Internal

- `joint_mvn_available()` gates the Level-C dispatch — returns `TRUE`
  iff Rphylopars is installed. All Level-C paths fall back gracefully
  when it returns `FALSE`.
- `aggregate_to_species()` is the sole multi-obs → species-level helper
  and is the right place to hook future soft-liability aggregation
  (currently threshold-at-0.5 for binary, argmax for categorical).
- 20+ new test blocks across `test-liability.R`,
  `test-joint-threshold-baseline.R`, `test-joint-baseline.R`,
  `test-ovr-categorical.R`, `test-graph-transformer-block.R`,
  `test-phase9-integration.R`, and `test-multiobs-levelc.R`. Full suite
  is 778 PASS, 0 FAIL.

## Deferred to future releases

- Soft-liability E-step for multi-obs aggregation (addresses the
  threshold-at-0.5 lossiness documented above).
- Rate-aware message passing in the transformer blocks.
- Full threshold-model ordinal baseline (ordinal currently rides the
  Phase-2 joint MVN via its z-scored integer encoding).
- Self-supervised pretraining of the transformer backbone on a large
  tree corpus.
- CRAN submission preparation (BACE in-tree separation, torch handling,
  absolute-path cleanup in `script/`).

# pigauto 0.7.0

## New trait type: multi_proportion (compositional data)

- **`multi_proportion`**: a new trait type for compositional data — K columns
  per row that sum to 1 (e.g. plumage-colour proportions, diet composition,
  microbiome relative abundances, allele frequencies). Declared via a new
  `multi_proportion_groups = list(colour = c("black", ..., "yellow"))`
  argument to `impute()`, `preprocess_traits()`, and `multi_impute()`.

- **Encoding**: centred log-ratio (CLR) + per-component z-score. Small
  epsilon (`1e-6`) is applied to zero components before log to keep the
  transform safe; rows are re-normalised so the composition is preserved.

- **Baseline**: K independent Brownian-motion imputations on the CLR
  columns. BM is well-defined on CLR space (Euclidean), unlike the raw
  simplex.

- **GNN output**: K logits projected to sum-zero, then softmax at decode
  time — guaranteed to lie on the simplex.

- **Loss**: MSE on CLR columns (averaged across K), applied group-wise so
  the whole composition is masked together during DAE corruption.

- **Metrics**: Aitchison distance (the natural compositional-data metric),
  RMSE on CLR space (comparable to continuous traits), and simplex MAE
  (mean absolute error on decoded proportions).

- **Benchmark**: `script/bench_multi_proportion.R` with 5-scenario
  signal sweep and K ∈ {3, 5, 8, 12} secondary sweep. Report rendered
  by `script/make_bench_multi_proportion_html.R`.

- **Tests**: `tests/testthat/test-multi-proportion.R` (5 test blocks,
  20 expectations) — encoding, validation, baseline, end-to-end `impute()`.

## Internal

- `evaluate_imputation()` output adds three columns: `aitchison`,
  `rmse_clr`, `simplex_mae`. Existing metrics columns are unchanged.

- `impute()` gains explicit `trait_types` and `multi_proportion_groups`
  arguments (previously `trait_types` was documented as passed through
  `...` but was not actually forwarded; this fixes that).

# pigauto 0.6.2

## Historical tree workflow — now unsupported

- This historical two-step recipe is superseded. `multi_impute_trees()` now
  supports descriptive prediction sensitivity only; its completions must not
  be passed to downstream fitting or pooling and do not provide MI, Rubin,
  standard-error, or FMI output.
- **Compute-cost table added** to the tree-uncertainty docs: wall-clock
  budgets at `n` = 300 / 5,000 / 10,000 species with `T` = 10 / 50
  trees, plus guidance on reducing `T` for large trees and
  parallelising across machines.

## Internal

- No API changes; no numerical changes to any fitted model. Doc-only
  patch release.

# pigauto 0.6.1

## Bug fixes

- **MC dropout zero variance fixed** (`R/predict_pigauto.R`): when
  `n_imputations > 1`, the blend equation now uses a BM posterior draw
  `t_BM_draw ~ N(BM_mu, BM_se)` instead of the deterministic `t_MU`.
  When the calibrated gate is zero (BM dominates), each imputation now
  samples from the correct BM posterior rather than returning the same
  point estimate, giving non-zero between-imputation variance.

- **Conformal draw scale bug fixed** (`R/multi_impute.R`): for
  log-transformed traits (Mass, Wing length, etc.), draws are now made
  on the latent z-score scale and back-transformed, avoiding near-zero
  variance caused by dividing a log-scale SE by an original-scale value.
  The same fix applies to log1p-scaled counts and logit-scaled
  proportions.

## New features

- `draws_method = "conformal"` is now the default for `multi_impute()`.
  Historical wording about downstream pooling is superseded: these draws are
  prediction diagnostics and are not supported for downstream inference.
- `draws_method = "mc_dropout"` remains available and is now correct
  (see bug fix above).

## Hex sticker

- New `man/figures/logo.png`: pink pig driving a car with a 7-tip
  ultrametric pectinate cladogram above the pig's head. Forest green /
  mint palette (v3) selected as the official sticker.

# pigauto 0.6.0

## Observation-level covariate refinement for multi-obs data

When datasets have multiple observations per species measured under
different conditions (e.g. CTmax at different acclimation temperatures),
the GNN now produces **covariate-conditional predictions within species**.
A new refinement MLP (`obs_refine`) re-injects user-supplied covariates
after species-level phylogenetic message passing, so that different
observations of the same species receive different predicted values
based on their covariate context. This is controlled by a residual
connection that preserves the phylogenetic signal from message passing.

- `R/model_residual_dae.R`: new `n_user_cov` parameter and `obs_refine`
  MLP (activated only when `species_col` + `covariates` are both supplied)
- `R/fit_pigauto.R`: `n_user_cov` stored in model config
- `R/predict_pigauto.R`: backward-compatible model reconstruction

## New bundled dataset: `ctmax_sim`

Simulated multi-observation-per-species CTmax data (1,464 observations
across 300 species, with acclimation temperature as an observation-level
covariate). 30% of species are entirely unobserved. Uses `tree300`.
See `data-raw/make_ctmax_sim.R` for the generation script.

## New benchmark: multi-observation imputation

`script/bench_multi_obs.R` simulates CTmax-like datasets under varying
phylogenetic signal and within-species acclimation response ratios,
comparing species_mean, pigauto (no covariates), and pigauto (with
covariates). The observation-level refinement gives measurable RMSE
improvement when within-species covariate effects are strong.

---

# pigauto 0.5.0

## Three sources of information

pigauto now explicitly combines three sources of information for
imputation: (1) the phylogenetic tree, (2) cross-trait correlations,
and (3) optional environmental covariates. The `covariates` argument
is accepted by `impute()`, `multi_impute()`, `multi_impute_trees()`,
and the lower-level pipeline functions. Covariates are threaded
through the GNN with the same gated safety that protects against
GNN degradation — they only contribute when they demonstrably
improve accuracy.

## Internal BM baseline (Rphylopars no longer required)

The Brownian-motion baseline for continuous, count, ordinal, and
proportion traits is now computed internally using conditional
multivariate normal imputation on the phylogenetic correlation matrix
`R = cov2cor(vcv(tree))` (Goolsby et al. 2017). This removes the
hard dependency on `Rphylopars`, which is now in `Suggests` only.
The internal implementation (`R/bm_internal.R`) uses univariate
per-column imputation with Cholesky decomposition and nugget
regularisation for near-singular submatrices. Validation against
`Rphylopars` shows r = 0.97–0.98 (expected given univariate vs
multivariate difference).

## Historical tree workflow — now unsupported

This historical feature description is superseded. Posterior-tree completions
may be compared as descriptive prediction sensitivity, but they are not
multiple-imputation datasets and must not be used for Rubin pooling, standard
errors, or FMI.

## New bundled datasets

- `trees300`: 10 posterior trees from the BirdTree Hackett backbone,
  pruned to the same 300 tips as `tree300`
- `delhey5809`: plumage lightness and 4 environmental covariates
  (absolute latitude, mean temperature, mean precipitation,
  tree cover) for 5,809 bird species (Delhey 2019)
- `tree_delhey`: matching BirdTree phylogeny for `delhey5809`

## Benchmark suite

Thirteen benchmark reports are now accessible from the pkgdown site
under Articles > Benchmarks:

- Per-type benchmarks: continuous, binary, ordinal, count,
  categorical, proportion, zero-inflated counts
- Missingness mechanisms: MCAR vs MAR (trait/phylo) vs MNAR
- Tree uncertainty: single-tree vs multi-tree MI
- Environmental covariates: Delhey 5,809-species real data
  (high phylo signal, covariates give ~zero lift) and simulation
  sweep (4 lambda x beta scenarios; 8–15% RMSE reduction when
  env effects are strong, ~0% when phylo signal dominates)

Each report is a self-contained HTML page generated from
`script/make_bench_*_html.R` and backed by reproducible
`script/bench_*.R` drivers.

## Documentation

- All user-facing prose updated from "two sources" to "three
  sources" of information
- Rphylopars references replaced with "phylogenetic BM" or
  "internal conditional-MVN baseline" throughout
- `DOCS.md` updated with new benchmarks, datasets, and functions

---

# pigauto 0.4.0

## Breaking: TabPFN baseline removed

`fit_baseline_tabpfn()` and `setup_tabpfn()` are gone, along with the
`reticulate` suggested dependency, the `script/bench_tabpfn.*` files,
`script/run_tabpfn.py`, `tests/testthat/test-tabpfn.R`, and the
`dev/bench_tabpfn.html` benchmark page. The TabPFN wrapper was
originally added as a curiosity — a test of whether a general-purpose
tabular transformer could compete with pigauto as a drop-in baseline.
In practice it is a poor fit for what pigauto is trying to do:

1. **It is not phylogenetic.** TabPFN treats rows as exchangeable and
   cannot use the tree at all. The whole point of pigauto is that the
   tree carries information about trait evolution; feeding traits
   through a tree-blind model throws that away.
2. **Quadratic attention does not scale.** TabPFN's attention is
   O(n²) in the number of rows. At `n = 9,993` species (the full
   AVONET dataset) this is already near the edge of what a single
   GPU can handle, and most users of pigauto care precisely about
   scales at which a baseline must be cheap.
3. **The cross-language subprocess architecture was fragile.** R
   `torch` and Python `torch` share `libtorch` and cannot coexist in
   the same process, so TabPFN had to run via `system2()` on a
   separately-installed Python venv. Every time the user's Python,
   `tabimpute`, or `torch` versions drifted, the wrapper broke. This
   is not maintenance the project can afford.
4. **Keeping the benchmark page gave a misleading impression of
   relevance.** Users who hit the "pigauto vs TabPFN" page came away
   thinking TabPFN was a first-class supported baseline in pigauto.
   It never was.

Users who still want to benchmark pigauto against TabPFN can install
`tabimpute` separately and call it directly from Python. The removal
simplifies pigauto's installation, CI, and documentation.

## Docs cleanup (carried over from v0.3.3 work)

- `DOCS.md`: rewritten benchmark and developer-reports sections to
  reflect the v0.3.2+ benchmark set (scaling to 10,000 tips and the
  AVONET missingness sweep). Dropped the obsolete `benchmark_report`
  and `benchmark_final_report` links that v0.3.2 had already pruned
  from `_pkgdown.yml` but had not yet removed from `DOCS.md`.
- `CLAUDE.md`: removed the TabPFN Python-venv setup recipe and the
  "R torch ↔ Python torch cannot share a process" gotcha (no longer
  applicable). Version line bumped to 0.4.0.

# pigauto 0.3.3

## Correctness fix: Vphy must be a correlation matrix in `glmmTMB`'s `propto()`

The multiple-imputation example in `README.md`, the two HTML
tutorials (`pigauto_intro.html`, `pigauto_workflow_mixed.html`), and
`tests/testthat/test-multi-impute.R` all constructed the phylogenetic
random-effect structure with

```r
Vphy <- ape::vcv(tree)            # WRONG: covariance, diag = tree height
glmmTMB(... + propto(0 + species | dummy, Vphy), ...)
```

`propto()` estimates `sigma^2` freely, so passing the raw covariance
matrix (whose diagonal is the tree height) silently rescales the
phylogenetic variance component by tree height. The correct usage
passes a *correlation* matrix:

```r
Vphy <- cov2cor(ape::vcv(tree))   # diag = 1
```

All four sites are now fixed. Thanks to the user who flagged this.

## Honest framing: the GNN is a gated ensemble, not a residual model

The user-facing prose throughout the package historically described
pigauto as a *Residual Phylogenetic Denoising Autoencoder
(ResidualPhyloDAE) that learns a residual correction on top of a BM
baseline*. This wording was misleading for binary and categorical
traits in two ways:

1. The "baseline" for those types is **phylogenetic label propagation**
   (a similarity-weighted average of observed labels using a Gaussian
   kernel on the cophenetic distance) — not a generalised linear model
   that produces residuals on a link scale.
2. The GNN is trained **end-to-end** by minimising the type-appropriate
   loss (MSE for continuous/count/ordinal, BCE for binary,
   cross-entropy for categorical) on the **blended output**, not on
   `y - baseline`. So the GNN's output `delta` is a full per-cell
   prediction, not a statistical residual.

What pigauto actually is, in honest terms, is a **gated ensemble** of
two predictors:

- A phylogenetic **baseline** (Brownian motion via Rphylopars for
  continuous/count/ordinal traits; phylogenetic label propagation for
  binary/categorical traits).
- A **graph neural network correction** (an internal torch module that
  produces a full per-cell prediction `delta` from spectral node
  features and an attention-biased message passing over the
  phylogeny).

Prediction is the per-trait blend
`(1 - r_cal) * baseline + r_cal * delta`, where `r_cal` is calibrated
on a held-out validation split (with a split-validation cross-check
for discrete traits). When the baseline is already optimal the gate
closes and the GNN becomes a no-op.

The internal torch class name `ResidualPhyloDAE` is preserved because
its GNN layers use ResNet-style residual skip connections — that is a
correct, well-defined ML term. But user-facing prose no longer
describes the GNN as "learning a residual on top of the baseline".

Files updated: `README.md`, `DESCRIPTION`, `CLAUDE.md`, `_pkgdown.yml`,
`DOCS.md`, `vignettes/getting-started.Rmd`, `vignettes/mixed-types.Rmd`,
`R/fit_pigauto.R` (roxygen), `R/predict_pigauto.R` (roxygen),
`R/model_residual_dae.R` (clarifying header comment),
`R/simulate_traits.R`, `R/plot.R` (plot titles), and
`script/make_intro_html.R`.

## Tracking issue for v0.4.0 architectural work

The honest fix above is a documentation correction, not a model
change. A genuinely *residual* baseline for binary and ordinal traits
would require a liability-scale model (threshold BM, `phylolm::phyloglm`,
or `MCMCglmm` with `family = "threshold"`) — a design decision that
should be made deliberately rather than rolled into a same-day patch.
A v0.4.0 tracking issue lays out the trade-offs.

# pigauto 0.3.2

## New bundled dataset: `avonet_full` / `tree_full`

The full AVONET3 + BirdTree Stage2 Hackett MCC phylogeny, aligned to
9,993 species with 7 mixed-type traits (4 continuous morphometric +
2 categorical + 1 ordinal) and native missingness preserved.
Complements the 300-species `avonet300` / `tree300` bundled data:

- `avonet300` / `tree300` remain the right choice for quick examples,
  unit tests, and the getting-started vignette.
- `avonet_full` / `tree_full` are the right choice for scale
  benchmarks, realistic-missingness experiments, and anything that
  wants to exercise the v0.3.1 sparse Lanczos / cophenetic caching
  code paths on a real-world phylogeny.

The schemas are identical, so any code that runs on `avonet300` runs
on `avonet_full` with no modification. Combined tarball increment is
~328 KB (xz-9).

## New benchmark: AVONET missingness sweep (20 / 50 / 80%)

*Articles -> Benchmarks -> AVONET missingness sweep* is a new pkgdown
page comparing three methods on the full `avonet_full` dataset at
three MCAR missingness levels:

- **mean / mode** — column mean (continuous, ordinal) or class
  frequency (categorical). No phylogeny.
- **BM baseline** — Rphylopars Brownian-motion for continuous /
  ordinal, phylogenetic label propagation for discrete traits.
- **pigauto** — full pipeline (BM baseline + calibrated GNN delta
  + conformal intervals).

Per-trait RMSE, Pearson r, Spearman rho, and accuracy on held-out
test cells. Single seed per cell, trait-level masking so categorical
traits are held out as whole groups. Hyperparameters match the
`validate_avonet_full.R` scaling run for comparability.

## Docs cleanup

- Regenerated `pigauto_intro` and `pigauto_workflow_mixed` HTML
  tutorials against the v0.3.2 package state.
- Removed stale v0.3.0-era benchmark pages from the navbar
  (`benchmark_report.html`, `benchmark_final_report.html`,
  `test_report.html`) and from `pkgdown/assets/dev/`.
- Pruned 45 orphan files from `script/` (trial artefacts from
  pre-v0.3.1 benchmarking phases: `bench_v2/v3/v4.*`,
  `benchmark_avonet2000.*`, `benchmark_final.*`,
  `benchmark_simulation.*`, scaling duplicates, and Apr-6 demo
  artefacts).
- `README.md` citation now points at 0.3.2.
- `DESCRIPTION` updated to mention both bundled datasets.

# pigauto 0.3.1

## Scaling to 10,000 tips

`pigauto` now runs end-to-end on real 10,000-tip phylogenies. Before this
release the pipeline was tested and tuned around the 300-species bundled
AVONET data, and at 10,000 tips it wedged on a single dense eigendecomposition
of the graph Laplacian (hours of CPU time). Two targeted fixes land in this
release; no rewrite was needed.

### Fix A: sparse Lanczos eigensolver for `build_phylo_graph()`

`build_phylo_graph()` now uses `RSpectra::eigs_sym()` sparse Lanczos to
compute the `k + 1` smallest Laplacian eigenvectors when the tree has more
than 7,500 tips and **RSpectra** is installed. This replaces
`base::eigen(L, symmetric = TRUE)`, which was O(n^3) in time and discarded
>99% of its work (we only need the bottom ~32 eigenvectors).

- On the real 9,993-species AVONET + BirdTree Stage2 Hackett MCC phylogeny,
  the graph stage now takes under a minute, compared with roughly seven
  minutes of dense eigen() on the same hardware.
- The old dense path is kept as the default for smaller trees and as a
  safety fallback for when RSpectra is unavailable or Lanczos does not
  converge. The threshold is conservative (7,500) because highly symmetric
  ultrametric simulations (`ape::rcoal`) have degenerate spectra that need
  large Krylov subspaces to resolve.
- **RSpectra** is listed in `Suggests`. Installing it is strongly recommended
  for any tree larger than ~7,500 tips.

### Fix B: cache the cophenetic distance matrix across the pipeline

The cophenetic distance matrix `D = ape::cophenetic.phylo(tree)` was previously
computed four separate times in a single `impute()` call (three times inside
`build_phylo_graph()` and once inside `fit_baseline()`). Each call allocates a
dense n*n double matrix and runs an O(n^2) tree traversal -- wasted work at
scale. In 0.3.1:

- `build_phylo_graph()` computes `D` exactly once and returns it as part of
  the result list (`graph$D`).
- `fit_baseline()` gains an optional `graph` argument; when supplied, it
  reuses `graph$D` instead of recomputing the cophenetic matrix.
- `impute()` and `fit_pigauto()` pass the graph through automatically, so
  users get the speedup without any code changes.
- `impute()` also explicitly releases `graph$D` after `fit_baseline()`
  finishes, so the ~800 MB cophenetic matrix does not sit in R memory
  during training (a subtle side-effect that caused a large per-epoch
  regression at n = 10,000 until it was dropped).

### Scaling benchmark

See `pkgdown/assets/dev/scaling.html` (linked from the site as
*Articles -> Benchmarks -> Scaling to 10,000 tips*) for a side-by-side
comparison of v0.3.0 vs v0.3.1 at n in {300, 1k, 2k, 3k, 5k, 7.5k, 10k},
plus an end-to-end validation run on the full AVONET3 + BirdTree dataset
(9,993 species, 7 mixed-type traits). The pkgdown article also walks
through both a quick 300-species example with the bundled `avonet300`
data and a full 10k-species example using the BirdTree Stage2 Hackett
MCC phylogeny.

## Bug fixes

- `build_phylo_graph()`: the N > 2000 memory warning was out of date (the
  real blocker above that size was wall-clock time, not memory). The
  warning is now issued at N > 10000 and its text points at the true
  bottleneck.

# pigauto 0.3.0

## Major new features

### Attention-based message passing
The GNN now uses learned attention weights (with phylogenetic adjacency
as positional bias) instead of fixed adjacency matrix multiplication.
The model learns which phylogenetic neighbours are most informative for
each species, while the log-adjacency bias ensures initialisation
respects evolutionary distances. Controlled via `use_attention = TRUE`
(now the default).

### Validation-calibrated gates
After training, per-trait gate values are optimised on the validation set
via grid search. This prevents the GNN from adding noise when the
Brownian motion baseline is already optimal. On the AVONET benchmark,
this eliminates the RMSE regression seen in earlier versions.

### Historical conformal description — superseded
This historical statement about guaranteed coverage is superseded. Current
conformal bounds are nominal held-out diagnostics, not package-wide certified
coverage. They remain available for continuous, count, and ordinal traits via
`pred$conformal_lower` and `pred$conformal_upper`.

### Phylogenetic label propagation
Binary and categorical trait baselines now use phylogenetic similarity-
weighted label propagation instead of flat population-level frequencies.
Each species gets a personalised baseline reflecting its phylogenetic
neighbourhood.

### Adaptive spectral encoding
`k_eigen` now defaults to `"auto"`, scaling with tree size:
`min(max(ceil(n/20), 4), 32)`. This gives 4 features for small trees,
15 for 300 tips, and 32 for 640+ tips.

### Auto-generated HTML reports
`pigauto_report()` produces self-contained HTML reports with interactive
Chart.js visualisations: per-trait metrics, calibrated gate values,
training history, and conformal coverage.

### Evaluation framework
- `evaluate()`: per-trait metrics on held-out data
- `compare_methods()`: automated BM vs GNN comparison
- `cross_validate()`: proper k-fold cross-validation
- `summary.pigauto_fit()`: formatted console summary

### Plotting
- `plot.pigauto_fit()`: training history, gate values, conformal scores
- `plot.pigauto_pred()`: scatter plots, conformal intervals, probability
  distributions
- `plot_comparison()`: forest-plot style method comparison

### Simulation benchmark
`simulate_benchmark()` runs a complete simulation study with configurable
scenarios (BM, OU, regime shift, non-linear, mixed types), returning tidy
results with print/summary/plot methods. Useful for methods papers and
for verifying pigauto's behaviour on data with known properties.

## Minor improvements

- Categorical gate calibration now works at the trait level (all K one-hot
  columns share a single gate) using cross-entropy loss, not per-column MSE
- `build_phylo_graph()` default `k_eigen` changed from `8L` to `"auto"`
- `fit_pigauto()` default `k_eigen` changed from `8L` to `"auto"`
- `all_grads_finite()` now handles non-standard tensor types gracefully
- `impute()` uses adaptive k_eigen by default
- Package passes `R CMD check` with 0 errors and 0 notes
- Bumped version to 0.3.0

# pigauto 0.2.0

- Added support for multiple observations per species (`species_col`)
- Added mixed trait type support (continuous, binary, categorical,
  ordinal, count)
- Added AVONET 300 bundled dataset with mixed types
- Extended simulation benchmark (16 scenarios via BACE)

# pigauto 0.1.0

- Initial release
- ResidualPhyloDAE architecture
- Brownian motion baseline via Rphylopars
- Per-column gated blending
- MC dropout for multiple imputation
