#' Several completed data sets for a regression
#'
#' `multi_impute()` returns `m` completed copies of your table in `$datasets`. Measured values are the same in
#' all of them; only the gaps differ. Use it when filled traits go into a regression: put the response and all
#' predictors in `traits`, wherever the gaps are, then fit with [with_imputations()] and combine with
#' [pool_mi()]. If you want one filled table (e.g., for a map or a plot), use [impute()], whose help says which
#' species and traits to include and how to add a species without any measurement.
#'
#' The default draws every gap from the joint model that [impute()] uses, or, with several rows per species,
#' from a joint model for rows. When no completed data sets can be made, it stops with the reason. A note names
#' filled trait types that gave slopes too close to zero in our simulations.
#'
#' @inheritParams impute
#' @param traits data.frame with species as row names and one column for each trait, as in [impute()]
#'   (numeric, integer, factor, ordered factor and logical columns).
#' @param m integer (default `50`): how many completed data sets. More data sets make pooled standard errors
#'   steadier when many values are missing.
#' @param draws_method character: how the gaps are drawn.
#'   \describe{
#'     \item{`"auto"`}{(default) The joint model (`"joint"`): for one row per species, all trait types and
#'       compositions, with or without `covariates`; for several rows per species, the joint model for rows.
#'       Otherwise it stops with the reason. It never starts the Markov chain or the diagnostic draws.}
#'     \item{`"joint"`}{The same draws as `"auto"` with the same seed. See "Draws from one joint model".}
#'     \item{`"posterior"`}{A Markov chain, only on request: continuous traits, one row per species, no
#'       covariates, no network. See "Posterior draws".}
#'     \item{`"conformal"`}{\[Deprecated\] Prediction diagnostics only. See "Deprecated draw methods".}
#'     \item{`"mc_dropout"`}{\[Deprecated\] Prediction diagnostics only. See "Deprecated draw methods".}
#'   }
#'   `"joint"` and `"posterior"` draws may be pooled; that does not show that the estimates are reliable for
#'   your model and data. [with_imputations()] and [pool_mi()] refuse the two diagnostic methods, which biased
#'   pooled slopes badly in simulations.
#' @param seed optional integer that makes a run repeatable; default `NULL` uses the current random numbers.
#'   Joint and posterior draws start from `seed` itself, so any two seeds give other draws. With
#'   `"conformal"`, draw `i` uses `seed + i`, so use seeds at least `m` apart for independent repeats. The same
#'   tree with its tips in another order gives other draws from the same distribution.
#' @param threads The most threads the call asks for, or `NULL` (default); see [impute()] for what it limits.
#'   With yes/no, ordered, unordered or zero-heavy traits and more than 100 species, several short chains can
#'   run side by side. The first fit runs on one core, and so do the chains of tables with more than 16 model
#'   columns. We suggest 4 threads for a large table (8 gave little more). The number does not change
#'   the data sets for a seed.
#' @param profile_precision `"default"` or `"fast"`, for the default draws only: how variances and covariances
#'   are drawn in tables with yes/no, ordered, unordered or zero-heavy traits. `"default"` takes about 1,000 to
#'   2,500 points of the likelihood (for 50 data sets and 11 traits). `"fast"` takes 100 to 400, for a first
#'   look: about 4 times as quick with 11 traits, but its pooled standard errors were on average 7% smaller
#'   with 150 species, within 2% with 1,000 and 3,000, and 11% larger with 10,000 (it does not get safer with
#'   more species), and a pooled slope was typically 0.2 standard errors away. Tables of numbers only always get
#'   accurate draws.
#' @param covariates data.frame or matrix of environmental values with no `NA`, in the format of [impute()],
#'   whose help says how rows are matched. Default `NULL`. The default draws use them as [impute()] does (see
#'   "Repeated rows and covariates"); `"posterior"` takes none; the diagnostic methods pass them to [impute()].
#' @param species_slopes character: one numeric column of `covariates`, e.g. `"year"`. Each species then has its own
#'   slope on it, for every trait (default `NULL`: one slope for all). It needs the default (`"joint"`) draws,
#'   `gnn = FALSE` and traits that are numbers, counts or proportions. See "Species slopes and a group effect" in
#'   [impute()].
#' @param row_group character: a column of `covariates` that says which rows belong together across species, e.g.
#'   study or observer; each group shifts the values of its rows, and the column is not used as a covariate (default
#'   `NULL`). It needs 3 or more groups (very slow with more than a few hundred), and the same draws and traits as
#'   `species_slopes`.
#' @param gnn logical. \[Deprecated\] with `TRUE`; only for `"conformal"` and `"mc_dropout"` draws.
#' @param posterior_control list of settings for `draws_method = "posterior"` (otherwise ignored, with a
#'   message), with defaults:
#'   \describe{
#'     \item{`n_chains`, `n_iter`, `burnin`}{`4L` chains, `5000L` sweeps per chain after `1000L` burn-in sweeps
#'       (burn-in also tunes the step sizes). Chain 1 starts at the REML Pagel's lambda of each trait clamped to
#'       \[0.02, 0.98\] (lambda 0.9 above 2,000 tips or if REML fails); the others start around it.}
#'     \item{`thin`, `keep_draws`}{The chains together keep `keep_draws` (`1000L`, at least `m`) sweeps, used
#'       for the intervals of the cells; `thin` defaults to `n_iter` integer-divided by `ceiling(keep_draws / n_chains)`. If your
#'       `n_iter` or `thin` keep fewer (but at least `m`), you get a warning; fewer than `m` is an error.}
#'     \item{`auto_extend`, `max_extend`}{`TRUE` and `3L` (0 to 10). If a split R-hat is 1.05 or more, or a bulk
#'       ESS 400 or less, every chain runs `n_iter` more sweeps (same chain, no new burn-in), up to
#'       `max_extend` times. The number of kept draws does not change.}
#'     \item{`param_uncertainty`}{`"full"` (default). `"none"` and `"both"` are for validation only: `"none"`
#'       fixes the covariance matrices at their posterior means, and [with_imputations()] and [pool_mi()] refuse
#'       it; `"both"` returns the `"full"` results and also the fixed-matrix draws in `posterior_improper`.}
#'     \item{`residual_prior`}{`"sep"` (default) or `"iw"`, an older inverse-Wishart prior kept to repeat earlier
#'       results, which weakens the link between correlated traits when lambda is near 1.}
#'     \item{`seed`}{Defaults to `seed`.}
#'   }
#' @param missing_frac,epochs,lambda_mode \[Deprecated\] Only the `"conformal"` and `"mc_dropout"` draws use
#'   these; the others ignore them. `missing_frac` (default `0.25`) is the share held out; `epochs` (default
#'   `NULL`: 500, or 2000 with `network = "legacy"`) needs `gnn = TRUE`; `lambda_mode` other than
#'   `"estimate"` selects the older model of [impute()] (see `trait_model` there). The joint draws always use
#'   the joint model and warn when [impute()] would use the older one.
#' @param ... Other settings of [impute()] and [fit_pigauto()]. The joint and posterior draws ignore them, and
#'   a message names those you set. With `"conformal"`, `clamp_outliers` and `match_observed` move the centre of
#'   a draw but do not cap or match the draws, `safety_floor` changes the centre, and
#'   `calibrate_probabilities` fits its slope on the validation cells (assess it on separate holdouts).
#'
#' @return A `"pigauto_mi"` object with:
#'   \describe{
#'     \item{`datasets`}{List of `m` data.frames shaped like `traits`. Columns keep their type, except that
#'       whole numbers declared `"continuous"`, `"proportion"` or part of a composition, and counts too large
#'       for an integer, become `double`, and a declared `"ordinal"` becomes an ordered factor. A gap without a
#'       prediction can stay `NA`.}
#'     \item{`m`, `draws_method`}{The number of data sets and the method used.}
#'     \item{`pooled_point`}{One filled data.frame, for reporting, not for inference (not always the average
#'       of `datasets`). Posterior: the mean latent value over all kept draws. Joint: the mean latent value of
#'       the `m` data sets, the most frequent class, or the median for an ordered class or zero-heavy count
#'       ([impute()] fills a zero-heavy count by another rule; see its trait types).}
#'     \item{`se`}{Uncertainty of each cell, in your row order for joint and posterior draws; descriptive, not
#'       a Rubin's-rules standard error, never pool it. Posterior: SD of the draws on the original scale.
#'       Joint: SD over the `m` data sets; for an ordered trait the SD of its class number; for yes/no and
#'       classes 1 minus the share of the most frequent class (not a standard error). A measured cell is 0 and a
#'       gap without draws (e.g., species not in the tree) `NA`. With one row per species, [impute()] widens
#'       standard errors where hidden values show larger errors; these draws are not widened, so the two can
#'       differ about 1.3 to 4 times when errors are uneven across species (wider draws would pull pooled
#'       slopes towards zero).}
#'     \item{`imputed_mask`}{Logical, input rows by traits: `TRUE` for a gap in a fitted row (it can still be
#'       `NA`).}
#'     \item{`mi_workflow`}{What may be pooled: `"pigauto_posterior_mi_v1"` for joint and posterior draws (the
#'       same analyses can be fitted; the two methods need not have the same statistical properties).
#'       `"pigauto_posterior_plugin_diagnostic"` (`param_uncertainty = "none"`) and `"pigauto_diagnostic_mi"`
#'       (conformal, MC dropout) cannot.}
#'     \item{`data`, `tree`, `species_col`, `fit`}{The prepared data, your tree, the species column, and the
#'       fit (`NULL` for joint and posterior draws; new species cannot be predicted from it).}
#'     \item{`posterior`}{For the joint and posterior draws. Check `mi$posterior$converged` (joint) or
#'       `attr(mi$posterior$diagnostics, "converged")` (posterior) before pooling. Both have `cell_interval`
#'       (`row`, `trait`, `lower`, `upper`, `median`: 95% intervals on the original scale), `converged`,
#'       `params` and `pair_counts`, the number of species in which both traits of a pair were measured (on the
#'       diagonal, one trait). Where it is 0 no species shows the residual covariance of the pair directly: it
#'       rests on the prior and the other correlations, also when converged; where it is small, it depends
#'       strongly on the prior.
#'       Posterior draws add `diagnostics` (`parameter`, `rhat`, `ess_bulk`; attributes `converged`,
#'       `n_extensions`, `sweeps_per_chain`), `control`, `hyper` (priors), `start` (REML lambda, and before limits are applied the chain-1
#'       start), `draw_index`, `wall_s` and `sweeps`; `params` has `Sigma_P`, `Sigma_E` (`K x K x draws`),
#'       `lambda` and `mu` (`draws x K`) on the latent scale. Their class is `c("pigauto_posterior_mi",
#'       "pigauto_mi", "list")`.
#'       Joint draws take `cell_interval` from the mean and spread of the `m` data sets (a t distribution, wide
#'       when `m` is small; for zero-heavy counts the 2.5% and 97.5% points of the data sets, too narrow with
#'       few), and add `cell_probability` (`row`, `trait`, `class`, `probability` = share of data sets),
#'       `sampling` (see "Draws from one joint model") and `wall_s`; `params` holds single estimates
#'       `Sigma_phy`, `Sigma_res`, `lambda`, `mean` and `prior`. An unordered trait has one row and column per
#'       step, named after the class it asks about (that class against all rarer ones; the rarest has none).
#'       With several rows per species or a `row_group`, `row_model` has the `slopes` of the covariates with
#'       95% limits and the variances of `groups`.}
#'     \item{`posterior_improper`}{Only with `param_uncertainty = "both"`: `datasets`, `cell_interval`,
#'       `Sigma_P` and `Sigma_E` with the covariance matrices fixed. Not for inference.}
#'     \item{Diagnostic methods only}{`interval_lower`, `interval_upper`, `interval_method`, `probabilities` and
#'       `evaluation`, as in [predict.pigauto_fit()] (`conformal_lower` and `conformal_upper` are old copies).
#'       Their `se`, bounds and probabilities follow the model's row order, not yours:
#'       `data$input_row_order[k]` is the input row at model row `k` (`NA`: a tip without a row), so
#'       `order(data$input_row_order, na.last = NA)` restores your order. `datasets` and `pooled_point` are in
#'       your order. The conformal draws use conformal scores where they exist, so their spread can differ from
#'       the bounds.}
#'   }
#'
#' @details
#' **Check `result$draws_method` before fitting downstream.** For one missing measurement, use the intervals of
#' [impute()]; they are not for a pooled slope. To allow for an uncertain tree, use [multi_impute_trees()].
#' Nakagawa and Freckleton (2008, 2011) give ecological context on missing data; we did not check their full
#' text for a recommendation on this workflow, and they do not validate pigauto draws.
#'
#' @section Draws from one joint model:
#' All gaps are drawn together from one joint model of all traits, fitted once by restricted maximum likelihood
#' (REML); see "One joint model for all traits" in [impute()] and, for the mathematics,
#' [How it works](https://itchyshin.github.io/pigauto/articles/how-it-works.html#weak-priors).
#' This section is about one row per species, with or without `covariates`; for several rows see "Repeated rows
#' and covariates".
#'
#' **What it takes and refuses.** All trait types and compositions; a composition of K parts costs K - 1
#' columns. Up to 8 parts and one other trait the draws settled in our simulations; with 12 parts they did not,
#' and `multi_impute()` warns. Cell intervals and SEs of parts are on the share scale; in a partly measured row
#' the measured parts stay, the drawn ones share the rest, and the measured parts do not inform the draw. It
#' stops when the model cannot be fitted or a trait has fewer than three measured values (it never starts the
#' chain by itself). A trait whose three or more measured values are all the same is filled with that value,
#' with a message (if that holds for every trait it stops); a `zi_count` with one count above 0 everywhere stops
#' it (declare it `"count"`). If the model did not converge, printing says so and [with_imputations()] warns.
#'
#' **How a class is drawn.** Each non-number has a hidden value on a continuous scale, drawn with all other
#' traits: above or below a cut point (yes/no, ordered, zero or not). An unordered trait of K classes has K - 1
#' such values: the commonest class or not; if not, the second or not; and so on. Counts are whole numbers of 0
#' or more.
#'
#' **How the covariances are drawn.** They are drawn anew for each data set and then all gaps given them. A
#' normal distribution is fitted to the likelihood with its priors (log variances, Fisher z correlations), and
#' each draw starts at a random point of it; a few exact steps (Hamiltonian Monte Carlo) then remove what the
#' normal distribution misses. With numbers only, or 100 species or fewer, the draws are independent; with
#' classes and more species four chains run (the first 8 to 24 steps are not kept). In our tests (16 tables each
#' of 150, 400 and 1,000 species, 11 traits) pooled slopes and SEs did not differ from independent draws beyond
#' chance. `profile_precision = "fast"` leaves the steps out, so variances and correlations vary too little (SDs
#' about two thirds of the right ones). One or two continuous traits can get weighted draws (importance
#' sampling) instead. If no normal distribution can be fitted, weighted draws or short chains are used, with a
#' message; if fitting fails with classes and more than four model columns, draws come from a normal
#' distribution around the fit, without a check.
#'
#' The draws have wider priors on single correlations than [impute()], whose intervals for correlations were too
#' sure; [impute()] does not change. So class shares among the data sets need not equal the class probabilities
#' of [impute()] (the most likely class can differ, mostly in small tables), and the mean of a number over the
#' data sets can differ from the value of [impute()] (in 30 tables of two traits and 40 species, the largest
#' difference in a table was typically 0.3 standard errors, at most 0.9).
#'
#' `posterior$sampling` has `ok`: `TRUE` when the normal distribution had settled or passed its checks; with
#' classes also `from` (`"chains"`, or `"normal"` for fast draws), `moved` and, where exact steps were made,
#' `taken` (shares of accepted steps). Weighted draws have `khat` (how far the weights can be trusted; smaller is
#' better) and `ess` (the independent draws they are worth); `ok` needs `khat` below a limit of at most 0.7 and
#' `ess` at least 200 and `2 * m` (1,000 for `m` above 500; with classes and more than 2,000 species, 60 or
#' `3 * m`). Short chains have `chains`, `rhat` (the largest R-hat) and `ess` (not a number for the `m` data
#' sets); `ok` is `FALSE`, with a warning, when `rhat` is 1.1 or more or `ess` below `m` (400 for larger `m`).
#' Where the normal distribution around the fit was used, `chains` is 0 and `ok` is `NA`.
#'
#' **What we tested.** With continuous traits, 95% intervals of pooled slopes held the truth in 90% to 100% of
#' cases by setting (96% overall) and slopes that are not zero were 2.4% too small on average; the runs had no
#' covariates. The model behind the draws is a little less reliable for correlations: its 95% intervals held the true
#' one in 95% of cases with equal lambda, and in 93% with two traits of which one hardly follows the tree and the
#' other fully. In a harder test, in which the tree and non-tree correlations could differ, they held 95% with three
#' traits, 92% with four and about 90% with five or six. See
#' [the present default](https://itchyshin.github.io/pigauto/articles/validation-results.html#present-default)
#' for these and for yes/no traits, counts and unordered classes.
#'
#' **Which filled traits are good enough for a pooled regression?** Tables were simulated from the model itself
#' (100 and 300 species, lambda 0.5 and 1, hidden correlations 0 or 0.6, 30% gaps at random or depending on a
#' complete trait, `m = 20`, 100 tables per setting). The pooled slope of a regression with the tree was compared
#' with the slope that the same regression gives on average without gaps. Averages with correlation 0.6:
#'
#' | Filled predictor | lambda | Slope too small by | 95% intervals hold the target | the same without any gaps |
#' |:--|:--|:--|:--|:--|
#' | continuous, proportion | 0.5 | 1% to 2% | 95% to 96% | 94% to 96% |
#' | | 1 | 3% to 4% | 93% to 96% | 93% to 96% |
#' | count, as `log1p(count)` | 0.5 | 2% to 5% | 93% to 95% | 91% to 95% |
#' | | 1 | 5% to 8% | 87% to 89% | 82% to 86% |
#' | yes/no | 0.5 | 3% to 10% | 94% to 97% | 92% to 97% |
#' | | 1 | 14% to 22% | 89% to 94% | 82% to 90% |
#' | ordered, as 1, 2, 3 | 0.5 | 2% to 6% | 94% to 96% | 94% to 96% |
#' | | 1 | 12% to 14% | 86% to 94% | 80% to 84% |
#' | three unordered classes | 0.5 | 6% to 14% | 94% to 97% | 93% to 96% |
#' | | 1 | 23% to 32% | 94% to 95% | 86% to 89% |
#' | zero-heavy count, as `log1p(count)` | 0.5 | 2% to 8% | 86% to 92% | 80% to 87% |
#' | | 1 | 9% to 20% | 76% to 83% | 56% to 73% |
#'
#' * With lambda 1 and a predictor that is not continuous, the regression misses its target too often even
#'   without gaps; the completed data sets did not make it worse.
#' * The species without gaps are not a clear way out: with lambda 1 their slopes were 12% to 36% too large for
#'   classes; with lambda 0.5 up to 5% too small, closer than the completed data sets for unordered classes and
#'   some others.
#' * A filled continuous outcome was good in every kind of table (slopes up to 4% too small, 92% to 98%).
#'
#' Yes/no, ordered, unordered and zero-heavy traits miss the rule fixed before the run (no kind of table clearly
#' below 95%), and so do counts with lambda 1. All are still filled, and a note names filled yes/no, ordered,
#' unordered and zero-heavy traits, not counts (`verbose = FALSE` turns it off). In a
#' [second test](https://itchyshin.github.io/pigauto/articles/validation-results.html#present-default), where the regression on classes was the model
#' that made the data, 95% intervals held 94% to 97%, but slopes of filled classes were too close to zero, by up to 0.09
#' with 150 species and 0.06 with 400. Single gaps where all data sets agreed were right in 94% to 98% of cases (yes/no,
#' ordered) and 86% to 96% (unordered); class shares among the draws were within 3 points of the truth on
#' average, up to 8 off for unordered traits with lambda 0.5 and dependent gaps; unrelated traits gave slopes
#' near zero.
#'
#' @section Repeated rows and covariates:
#' With one row per species, a numeric covariate with three or more values is one more column of the joint
#' model; a factor, a two-valued covariate, and all covariates when there are many columns for the number of
#' species, go into the mean of every trait.
#'
#' With several rows per species, a row is the sum of the covariate effects (within and between species apart),
#' the level of its species (a part on the tree and a part off it), optionally its species slope
#' (`species_slopes`) and group effect (`row_group`), and what is left of the row. The traits of one row go
#' together in every part, so a gap is filled given the other traits of that row. All variances, effects and
#' species values are drawn anew for each data set. Classes and zero-heavy counts are in the same model but not
#' with `species_slopes` or `row_group`; a class that never differs within a species gets one value per species
#' if 20 or more species have two or more measured rows of it. Their variances come from four short chains
#' (`profile_precision = "fast"` leaves them out) and Gibbs sampling; if the draws do not settle,
#' `multi_impute()` stops. The model takes at most 24 columns. With numbers only, variances are drawn around
#' their REML fit (common slopes in the same steps); chains run only if that fails its checks, and if the draws
#' do not settle it stops. Without `species_slopes` no common slope is reported.
#'
#' Two rules for the regression that follows:
#' * Fill with at least the terms of the regression (e.g., `species_slopes` if it has species slopes).
#' * If only the outcome has gaps and the covariates are complete, completed data sets add nothing about the
#'   slope. They help when another trait of the same rows is not in the regression.
#'
#' **If slopes may follow the tree, do not trust the interval of a regression without the tree.** Use
#' `posterior$row_model$slopes` or a mixed model with tree slopes; see
#' [completed data sets](https://itchyshin.github.io/pigauto/articles/repeated-measurements.html#filled-tables).
#' In simulations (200 species, 2,000 tables per setting) a pooled mixed model with the tree held the true common
#' slope in 96% of tables with one slope for all, and 91% to 98% when slopes differed (the same without gaps:
#' 91% to 97%; lowest when slopes follow the tree). `row_model$slopes` held it in 93% to 99% (too wide when
#' slopes do not follow the tree).
#'
#' @section Posterior draws:
#' This section is about `draws_method = "posterior"`. In our largest test, four of six settings met our criteria
#' for pooled slopes; at lambda 0.9 the slope was slightly too small. Estimate lambda in your regression: fixing
#' it at 1 failed in all six settings, even without gaps. See the
#' [results](https://itchyshin.github.io/pigauto/articles/validation-results.html#pooled-slope-december).
#'
#' The latent (z-scored, optionally logged) traits follow the multivariate phylogenetic mixed model
#' \deqn{\mathrm{vec}(Y) \sim \mathrm{N}(\mathrm{vec}(1_n\mu^\top), \Sigma_P \otimes R + \Sigma_E \otimes I_n),}
#' where \eqn{Y} is species by traits, \eqn{R} the phylogenetic correlation matrix, and \eqn{\mu} the trait means
#' (flat prior). Pagel's lambda of trait \eqn{k} is \eqn{\Sigma_P[k,k] / (\Sigma_P[k,k] + \Sigma_E[k,k])}.
#' \eqn{\Sigma_P} has a parameter-expanded inverse-Wishart prior on its standardised covariance matrix (Gelman
#' 2006; Normal priors on the expansion parameters). Residual SDs have half-Cauchy priors scaled by the observed
#' SDs, and the residual correlations an LKJ(1) prior (with more than two traits it does not make each
#' correlation uniform). For numerical stability the prior is zero where the smallest eigenvalue of the
#' standardised residual covariance is below 0.000001, which narrows its support. Priors are in
#' `posterior$hyper`. The sampler draws phylogenetic effects, means and gaps as one block (sparse Cholesky
#' factor) and updates the covariances by parameter-expanded Gibbs and Metropolis steps. It is monitored with
#' split R-hat and bulk ESS (Vehtari et al. 2021, who recommend R-hat below 1.01; pigauto's cutoffs, 1.05 and
#' 400, are less strict), and it warns if they still fail after the last extension. They cover `Sigma_P`,
#' `Sigma_E` and `lambda` only, do not validate the sampler, and do not establish calibrated inference. Do not
#' pool while `converged` is not `TRUE`: check the diagnostics, change the settings and refit. The `m` data sets
#' are spaced evenly over the kept sweeps; `cell_interval` uses all kept sweeps.
#'
#' **What may be analysed:** only analyses linear in the imputed traits on the scale of imputation (the log
#' scale for logged traits), using imputed traits only. Not squares or interactions among them, not variables
#' outside the table, not a logged trait on its raw scale. **Errors:** non-continuous traits, several rows per
#' species, `covariates`, no gap in the rows of `traits`, a trait with fewer than two measured values (a software
#' minimum, not enough for reliable estimation) or with the same value in every measured species, and branch
#' lengths that are negative, not finite or all zero. Other fitting arguments (`gnn`, `epochs`, `missing_frac`,
#' `lambda_mode`, ...) are ignored, with a message.
#'
#' @section Deprecated draw methods:
#' `"conformal"` and `"mc_dropout"` will be removed in the next version. They make data sets for exploring
#' predictions only; they do not condition on your analysis model and are not proper multiple imputations.
#' `"conformal"` runs the model once and draws each gap from a Normal centred on the prediction with SD =
#' conformal score / 1.96 (a heuristic). Numeric traits without a finite score use `se_latent`; with several
#' rows per species a missing score stops it unless the joint model gives row SEs (see [impute()]). A trait with
#' fewer than 5 measured values can stop it. Binary and class traits are drawn from their probabilities.
#' `"mc_dropout"` adds independent noise per latent cell, scaled by the baseline SD (or, for a numeric trait that
#' the network helps to fill, the error at held-out cells), with dropout runs if `gnn = TRUE`; with `gnn = FALSE`
#' a message says that there is no dropout. These are not joint Brownian motion draws. With
#' `safety_floor = TRUE`, the 3-way blend of model, network and mean is the centre; the mean term adds no
#' between-draw variance.
#'
#' @references
#' Rubin DB (1987). *Multiple Imputation for Nonresponse in Surveys.* Wiley.
#'
#' Nakagawa S, Freckleton RP (2008). "Missing inaction: the dangers of ignoring missing data." *Trends in Ecology
#' & Evolution* 23(11): 592-596.
#'
#' Nakagawa S, Freckleton RP (2011). "Model averaging, missing data and multiple imputation: a case study for
#' behavioural ecology." *Behavioral Ecology and Sociobiology* 65(1): 103-116.
#'
#' Gelman A (2006). "Prior distributions for variance parameters in hierarchical models." *Bayesian Analysis*
#' 1(3): 515-534.
#'
#' Hadfield JD (2010). "MCMC methods for multi-response generalized linear mixed models: the MCMCglmm R package."
#' *Journal of Statistical Software* 33(2): 1-22.
#'
#' Hadfield JD, Nakagawa S (2010). "General quantitative genetic methods for comparative biology: phylogenies,
#' taxonomies and multi-trait models for continuous and categorical characters." *Journal of Evolutionary
#' Biology* 23(3): 494-508.
#'
#' Vehtari A, Gelman A, Simpson D, Carpenter B, Buerkner P-C (2021). "Rank-normalization, folding, and
#' localization: an improved R-hat for assessing convergence of MCMC." *Bayesian Analysis* 16(2): 667-718.
#'
#' These references give context for priors, phylogenetic models and MCMC diagnostics. They do not establish
#' pigauto's prior specification, sampler or diagnostic thresholds.
#'
#' @seealso [with_imputations()] and [pool_mi()], the next two steps; [impute()] for one filled table;
#'   [multi_impute_trees()] for many trees; [get_imputed_datasets()].
#'
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(60L)])
#' df <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                 c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(df) <- tree$tip.label
#' df$Mass[seq_len(12L)] <- NA_real_
#' # m = 5 keeps the example short; the default is 50.
#' mi <- multi_impute(df, tree, m = 5L, verbose = FALSE, seed = 1)
#' print(mi)
#' fits <- with_imputations(mi, function(d) {
#'   d$species <- rownames(d)
#'   nlme::gls(log(Wing.Length) ~ log(Mass), data = d,
#'             correlation = ape::corPagel(0.9, tree, form = ~species),
#'             control = nlme::glsControl(opt = "optim"))
#' })
#' pool_mi(fits)
#' }
#'
#' @export
multi_impute <- function(traits, tree, m = 50L,
                         draws_method = c("auto", "conformal", "mc_dropout",
                                          "posterior", "joint"),
                         species_col = NULL,
                         trait_types = NULL,
                               multi_proportion_groups = NULL,
                         log_transform = TRUE,
                         missing_frac = 0.25,
                         covariates = NULL,
                         epochs = NULL, verbose = TRUE, seed = NULL,
                         gnn = FALSE,
                         lambda_mode = c("estimate", "fixed_1", "cv", "bayes"),
                         posterior_control = list(),
                         species_slopes = NULL,
                         slope_x = c("within", "raw"),
                         row_group = NULL,
                         ..., ordinal_levels = NULL, threads = NULL,
                         profile_precision = c("default", "fast")) {
  .local_precision(match.arg(profile_precision))
  .check_dots(names(list(...)), "multi_impute", impute, fit_pigauto)
  force(traits)
  .local_threads(threads, one_matrix = draws_method[1L] %in% c("auto", "joint"))

  # Recorded before match.arg() reassigns lambda_mode (used only by
  # draws_method = "posterior" to report ignored fitting arguments).
  supplied_fit_args <- c(if (!missing(gnn)) "gnn",
                         if (!missing(epochs)) "epochs",
                         if (!missing(missing_frac)) "missing_frac",
                         if (!missing(lambda_mode)) "lambda_mode")
  if (!is.null(seed)) withr::local_preserve_seed()

  draws_method <- match.arg(draws_method)
  if (identical(draws_method, "conformal")) {
    .warn_deprecated_once("draws_conformal", "`draws_method = \"conformal\"`", "the default draws (leave it out)")
  }
  if (identical(draws_method, "mc_dropout")) .warn_old_mc_dropout()
  .warn_old_draw_settings(gnn = gnn, epochs = epochs, missing_frac = missing_frac)
  lambda_mode <- match.arg(lambda_mode)
  # Coerce once, before route resolution and the per-draw impute() calls,
  # so every downstream consumer sees the ordered factors.
  traits <- .apply_ordinal_levels(traits, ordinal_levels)
  x_given <- !missing(slope_x)
  slope_x <- match.arg(slope_x)
  row_ask <- .rt_ask(species_slopes, slope_x, row_group, covariates, gnn, seed, x_given, list(...)$trait_model)
  if (!is.null(row_ask) && !draws_method %in% c("auto", "joint")) {
    stop("`species_slopes` and `row_group` need the joint model: leave out `draws_method`, or use \"joint\".", call. = FALSE)
  }
  rows <- FALSE
  if (draws_method %in% c("auto", "joint")) {
    # ("auto" is "joint"; this stops for the tables that the joint model does not take)
    chain <- .mi_resolve_draws_auto(
      traits = traits, tree = tree, species_col = species_col,
      trait_types = trait_types,
      multi_proportion_groups = multi_proportion_groups,
      log_transform = log_transform, covariates = covariates,
      verbose = verbose && draws_method == "auto")
    rows <- identical(chain, "rows") || !is.null(row_ask)
    if (rows) draws_method <- "joint"
    if (draws_method == "auto") draws_method <- chain
  }
  .check_no_decimals(list(m = m, epochs = epochs, seed = seed))
  m <- as.integer(m)
  if (!is.finite(m) || m < 2L) {
    stop("`m` must be an integer >= 2 (stochastic diagnostics need at least ",
         "two draws). Got m = ", m, ".", call. = FALSE)
  }

  if (length(posterior_control) && !draws_method %in% c("posterior", "joint")) {
    message("`posterior_control` sets the Markov chain, so it is not used with ",
            "draws_method = \"", draws_method, "\".")
  }

  if (!missing(profile_precision) && draws_method != "joint") {
    message("`profile_precision` is about the draws from the joint model, so it is not used with draws_method = \"", draws_method, "\".")
  }

  # All gaps drawn together from the one joint model fitted by REML
  # (R/mi_joint.R): the default.
  if (draws_method == "joint") {
    dots <- list(...)
    trait_model <- match.arg(dots$trait_model %||% "auto", c("auto", "joint", "older"))
    dots$trait_model <- NULL
    .warn_old_dots(dots)
    ignored <- c(
      .set_args(list(gnn = gnn, epochs = epochs, missing_frac = missing_frac,
                     lambda_mode = lambda_mode)),
      .set_args(dots, impute, fit_pigauto))
    joint <- if (rows) {
      .multi_impute_rows(traits, tree, m, species_col, trait_types, log_transform, covariates,
                         row_ask, seed = seed, ignored_args = ignored, verbose = verbose,
                         multi_proportion_groups = multi_proportion_groups)
    } else .multi_impute_joint(
      traits = traits, tree = tree, m = m, species_col = species_col,
      trait_types = trait_types,
      multi_proportion_groups = multi_proportion_groups,
      log_transform = log_transform, covariates = covariates, seed = seed,
      ignored_args = ignored, verbose = verbose)
    note <- .joint_flat_slopes(joint)
    if (verbose && length(note)) message(note)
    if (length(posterior_control)) {
      message("`posterior_control` sets the Markov chain, so it is not used with ",
              "draws_method = \"joint\".")
    }
    .warn_not_impute_model(joint$data, trait_model, lambda_mode, dots, gnn)
    return(joint)
  }

  if (draws_method == "posterior") {
    # ---- Posterior: Bayesian phylogenetic mixed model (R/mi_posterior.R) ----
    # No GNN is fitted; arguments that only configure the GNN fit are
    # reported as ignored.
    ignored <- c(supplied_fit_args, names(list(...)))
    return(.multi_impute_posterior(
      traits = traits, tree = tree, m = m, species_col = species_col,
      trait_types = trait_types,
      multi_proportion_groups = multi_proportion_groups,
      log_transform = log_transform, covariates = covariates,
      verbose = verbose, seed = seed, control = posterior_control,
      ignored_args = ignored))
  }

  if (draws_method == "mc_dropout") {
    # gnn = FALSE: there is no GNN dropout. predict() adds independent
    # Gaussian perturbations per latent cell using selected baseline SD;
    # these are prediction diagnostics, not joint phylogenetic BM posterior
    # draws or validated multiple imputations.
    if (isFALSE(gnn)) {
      message("gnn = FALSE: mc_dropout uses independent latent-cell baseline-SD perturbations (no GNN dropout); these are not joint phylogenetic BM posterior draws.")
    }
    # ---- MC dropout: M stochastic GNN forward passes (training mode) --------
    # Run the pipeline with n_imputations = m so predict() runs the model M
    # times with dropout active. Each pass yields a different latent matrix;
    # the M decoded data.frames are returned in pred$imputed_datasets.
    res <- .quietly_deprecated("arg_n_imputations", impute(
      traits        = traits,
      tree          = tree,
      species_col   = species_col,
      trait_types   = trait_types,
      multi_proportion_groups = multi_proportion_groups,
      log_transform = log_transform,
      missing_frac  = missing_frac,
      n_imputations = m,
      covariates    = covariates,
      epochs        = epochs,
      verbose       = verbose,
      seed          = if (is.null(seed)) NULL else as.integer(seed),
      gnn           = gnn,
      lambda_mode   = lambda_mode,
      ...
    ))

    pred <- res$prediction
    if (is.null(pred$imputed_datasets) || length(pred$imputed_datasets) != m) {
      stop("predict.pigauto_fit() did not return ", m,
           " imputed datasets. This is an internal error -- please report.",
           call. = FALSE)
    }
    # Pass `input_row_order` so build_completed re-aligns predictions back
    # to the user's input row order (multi-obs reordering fix, 2026-04-26).
    input_row_order <- res$data$input_row_order
    datasets <- lapply(pred$imputed_datasets, function(imp_df) {
      build_completed(traits, imp_df, species_col,
                       input_row_order = input_row_order,
                       trait_map = res$data$trait_map)$completed
    })

  } else {
    # ---- Conformal: single pass + conformal-width Normal sampling -----------
    # Run once to get point estimates, conformal scores, and probabilities.
    res <- impute(
      traits        = traits,
      tree          = tree,
      species_col   = species_col,
      trait_types   = trait_types,
      multi_proportion_groups = multi_proportion_groups,
      log_transform = log_transform,
      missing_frac  = missing_frac,
      n_imputations = 1L,
      covariates    = covariates,
      epochs        = epochs,
      verbose       = verbose,
      seed          = if (is.null(seed)) NULL else as.integer(seed),
      gnn           = gnn,
      lambda_mode   = lambda_mode,
      ...
    )

    pred      <- res$prediction
    trait_map <- res$fit$trait_map
    imask     <- res$imputed_mask

    # Mondrian (2026-09-23): when the fit was calibrated with
    # conformal_method = "mondrian", draws below use the per-cell
    # near/far stratum score instead of the single global conformal
    # score. mondrian_cell_scores() (R/predict_pigauto.R) is the same
    # helper predict.pigauto_fit() uses for its conformal intervals, so
    # the two are identical in latent scale and stratum assignment. NULL
    # for any other conformal_method (split / bootstrap / none), in which
    # case .sample_conformal_draw() falls back to the global score
    # unchanged.
    cell_scores <- if (identical(res$fit$conformal_method, "mondrian")) {
      mondrian_cell_scores(res$fit, res$fit$graph$D_sq, trait_map,
                            nrow(pred$imputed_latent))
    } else {
      NULL
    }

    input_row_order <- res$data$input_row_order
    # `imask` is in user-input row order (built by build_completed from
    # the original traits data.frame).  But pred$imputed / pred$se /
    # pred$probabilities are in INTERNAL (tree-tip) order from the
    # model.  .sample_conformal_draw (called inside .conformal_draws)
    # therefore maps input-order mask indices to internal-order before
    # perturbing imp; otherwise it perturbs the wrong cells and
    # build_completed re-aligns the unperturbed (internal) values back
    # into the user's missing cells, producing zero between-imputation
    # variance.  See adversarial_review_opus.md (HIGH severity finding
    # C.1).  P1-11: this sampling block is shared with
    # multi_impute_trees(draws_method = "conformal") via .conformal_draws().
    datasets <- .conformal_draws(traits, pred, imask, trait_map, m,
                                 species_col = species_col, seed = seed,
                                 input_row_order = input_row_order,
                                 mondrian_scores = cell_scores)
  }

  structure(
    list(
      datasets        = datasets,
      m               = m,
      draws_method    = draws_method,
      pooled_point    = res$completed,
      se              = pred$se,
      # Exposed for downstream coverage / interval-width / Brier analyses
      # without having to round-trip through `mi$fit` + a fresh predict().
      # `conformal_lower` / `conformal_upper` are the 95%
      # prediction intervals (back-transformed to user scale when the
      # trait was log-transformed); `probabilities` is the per-discrete-
      # trait probability list (binary: numeric vector, categorical: K-
      # column matrix). See predict.pigauto_fit() for shape and scale
      # conventions. Either may be NULL when the underlying conformal
      # scores were unavailable (e.g. zero validation cells for a trait).
      interval_lower  = pred$interval_lower,
      interval_upper  = pred$interval_upper,
      conformal_lower = pred$interval_lower,   # (old copies)
      conformal_upper = pred$interval_upper,
      interval_method = pred$interval_method,
      probabilities   = pred$probabilities,
      imputed_mask    = res$imputed_mask,
      fit             = res$fit,
      data            = res$data,
      tree            = tree,
      species_col     = species_col,
      mi_workflow     = "pigauto_diagnostic_mi",
      evaluation      = res$evaluation
    ),
    class = c("pigauto_diagnostic_mi", "pigauto_mi", "list")
  )
}


# ---- Internal: M conformal-width completed data sets from one prediction ----
# Shared sampling block (P1-11): given a single-pass prediction (`pred`),
# draws `m` conformal-width stochastic completions and re-aligns each to
# the user's input row order via build_completed(). Both multi_impute()
# (draws_method = "conformal") and multi_impute_trees()
# (draws_method = "conformal") call this so the sampling mechanism is
# identical in both places -- only how `pred` / `imputed_mask` / `trait_map`
# are obtained differs (single-tree impute() vs per-tree impute() /
# predict()).
#
# @param traits           original traits data.frame (user input).
# @param pred              a `pigauto_pred` object from a single-pass
#                          (`n_imputations = 1`) predict() / impute() call.
# @param imputed_mask      logical matrix in user-input row order, TRUE for
#                          originally-missing cells (e.g. `res$imputed_mask`).
# @param trait_map         trait map from the fit that produced `pred`.
# @param m                 integer, number of draws to generate.
# @param species_col       character or NULL, forwarded to build_completed().
# @param seed              optional integer base seed; draw `i` uses
#                          `seed + i`. NULL uses the current RNG stream.
# @param input_row_order    forwarded to .sample_conformal_draw() /
#                          build_completed() for row re-alignment.
# @return list of `m` completed data.frames.
.conformal_draws <- function(traits, pred, imputed_mask, trait_map, m,
                             species_col = NULL, seed = NULL,
                             input_row_order = NULL,
                             mondrian_scores = NULL) {
  lapply(seq_len(m), function(i) {
    imp_df <- .sample_conformal_draw(
      pred, imputed_mask, trait_map,
      seed_i = .offset_seed(seed, i),
      input_row_order = input_row_order,
      mondrian_scores = mondrian_scores
    )
    build_completed(traits, imp_df, species_col,
                    input_row_order = input_row_order,
                    trait_map = trait_map)$completed
  })
}


# ---- Internal: seed + offset, wrapped to stay in R's integer range ----------
.offset_seed <- function(seed, offset) {
  if (is.null(seed)) return(NULL)
  x <- as.double(as.integer(seed)) + offset
  top <- .Machine$integer.max
  as.integer(if (x > top) x - 2 * top - 1 else x)
}


# ---- Internal: one conformal-width draw -------------------------------------
# Samples missing cells from N(mu, conformal_score / 1.96) for continuous
# types (on the appropriate transformed scale), and from Bernoulli /
# Categorical for discrete types. zi_count: Bernoulli gate + Normal draw
# on the magnitude log1p-z latent (conformal score or se_latent mag),
# never pred$se of E[X]. Falls back to BM / latent SE when the conformal
# score is not available for a trait.
#
# Converting a conformal half-width to a Normal SD via /1.96 is already a
# heuristic (see multi_impute()'s roxygen). When `mondrian_scores` is
# supplied (fit calibrated with conformal_method = "mondrian"), that same
# /1.96 conversion is applied per cell to a score that is itself a coarse
# near/far stratum step function (mondrian_cell_scores() /
# mondrian_locality() in R/predict_pigauto.R and R/fit_helpers.R), not a
# smooth function of phylogenetic distance -- two compounding
# approximations, not one. NULL (any non-Mondrian conformal_method) keeps
# the single global score, unchanged from before this parameter existed.
.sample_conformal_draw <- function(pred, imputed_mask, trait_map, seed_i,
                                    input_row_order = NULL,
                                    mondrian_scores = NULL) {
  if (!is.null(seed_i)) set.seed(seed_i)
  imp    <- pred$imputed
  probs  <- pred$probabilities
  cscores <- pred$conformal_scores  # named; NA for binary/categorical

  # Build input-row -> internal-row index map.  `imputed_mask` rows are in
  # user-input order; `pred$imputed` / `pred$se` / `pred$probabilities` are
  # in internal (tree-tip) order.  `input_row_order[k] = i` means internal
  # row k holds original input row i, so the inverse map is over the full
  # input mask: `match(seq_len(nrow(imputed_mask)), input_row_order)`.  This
  # preserves NA entries for data-only rows after filtering. When NULL or
  # identity, internal order == input order and the conversion is a no-op.
  input_to_internal <- if (!is.null(input_row_order)) {
    match(seq_len(nrow(imputed_mask)), input_row_order)
  } else NULL

  to_internal <- function(rows_input) {
    if (is.null(input_to_internal)) return(rows_input)
    out <- input_to_internal[rows_input]
    out[!is.na(out)]    # drop input rows with no internal counterpart
  }

  # Unrounded latent prediction of a count or ordinal trait. The callers use
  # it as the centre of the draw unless the decoded value was changed after
  # decoding (clamping, donor matching).
  latent_centre <- function(tm, rows) {
    if (is.null(pred$imputed_latent)) return(rep(NA_real_, length(rows)))
    as.numeric(pred$imputed_latent[rows, tm$latent_cols[1L]])
  }

  for (tm in trait_map) {
    nm   <- tm$name
    if (tm$type == "multi_proportion") {
      comp_cols <- if (!is.null(tm$input_cols)) tm$input_cols else tm$levels
      if (!all(comp_cols %in% names(imp))) next
      if (!all(comp_cols %in% colnames(imputed_mask))) next

      missing_rows <- rowSums(imputed_mask[, comp_cols, drop = FALSE]) > 0
      rows <- to_internal(which(missing_rows))
      if (length(rows) == 0L) next

      lc <- tm$latent_cols
      if (anyNA(pred$se_latent[rows, lc])) {
        stop("Draw scales are unavailable for the composition '", nm, "'",
             if (anyDuplicated(rownames(pred$se_latent))) " with repeated observations",
             "; diagnostic draws cannot be generated.", call. = FALSE)
      }
      latent_mu <- pred$imputed_latent[rows, lc, drop = FALSE]
      s_latent <- pred$se_latent[rows, lc, drop = FALSE]

      latent_draw <- latent_mu +
        matrix(stats::rnorm(length(rows) * length(lc)), nrow = length(rows)) *
          s_latent

      clr_mat <- latent_draw
      for (k in seq_along(lc)) {
        clr_mat[, k] <- clr_mat[, k] * tm$sd[k] + tm$mean[k]
      }
      clr_mat <- clr_mat - rowMeans(clr_mat)
      prop_mat <- softmax_rows(clr_mat)

      for (k in seq_along(comp_cols)) {
        imp[[comp_cols[k]]][rows] <- prop_mat[, k]
      }
      next
    }

    if (!(nm %in% names(imp))) next
    if (!(nm %in% colnames(imputed_mask))) next
    # Map input-order mask indices to internal-order indices for indexing
    # into pred$imputed / pred$se / pred$probabilities.
    rows <- to_internal(which(imputed_mask[, nm]))
    if (length(rows) == 0L) next
    N    <- length(rows)

    # Conformal half-width → approximate 1-sigma SD. Per-cell (vector,
    # one value per row) when this fit used Mondrian conformal and the
    # trait has a populated stratum score; otherwise the single global
    # score (scalar), recycled by rnorm() exactly as before.
    cs <- if (!is.null(cscores) && nm %in% names(cscores) &&
               is.finite(cscores[nm])) {
            if (!is.null(mondrian_scores) &&
                nm %in% colnames(mondrian_scores$scores) &&
                !is.na(mondrian_scores$scores[1L, nm])) {
              mondrian_scores$scores[rows, nm] / 1.96
            } else {
              cscores[nm] / 1.96
            }
          } else {
            NULL
          }
    if (!is.null(cs) && !is.null(pred$beyond_range) && !identical(pred$interval_method[[nm]], "se")) {
      cs <- cs * .widen_beyond(pred$beyond_range[rows, nm])
    }

    if (is.null(cs) && !tm$type %in% c("binary", "categorical") &&
        anyNA(pred$se_latent[rows, rev(tm$latent_cols)[1L]])) {
      stop("No finite conformal score for ",
           "trait '", nm,
           "'; its SE is unavailable for some gaps too, so diagnostic draws ",
           "cannot be generated. Measure it in more species or leave the trait out",
           if (tm$type == "continuous") "; for continuous traits, draws_method = \"auto\" can also work", ". ",
           pred$se_note, call. = FALSE)
    }

    # Transformed draws need the latent SE. The reported SE already
    # includes the derivative of the inverse transformation.
    if (tm$type %in% c("continuous", "count", "ordinal", "proportion")) {
      s_latent <- if (!is.null(cs)) cs else pred$se_latent[rows, tm$latent_cols]
    }

    if (tm$type == "continuous") {
      mu       <- imp[[nm]][rows]           # original-scale point estimate
      if (isTRUE(tm$log_transform)) {
        z_mu  <- (log(mu) - tm$mean) / tm$sd
        gone  <- mu %in% 0                  # (too small for R to store)
        z_mu[gone] <- latent_centre(tm, rows)[gone]
        z_drw <- rnorm(N, z_mu, s_latent)
        imp[[nm]][rows] <- .exp_fill(z_drw * tm$sd + tm$mean, nm)
      } else {
        # Non-log: draw directly in original scale (s_orig = s_latent * sd)
        imp[[nm]][rows] <- rnorm(N, mu, s_latent * tm$sd)
      }

    } else if (tm$type == "count") {
      # log1p transform: draw on z-score scale, back via expm1
      mu       <- as.numeric(imp[[nm]][rows])
      z_mu  <- (log1p(pmax(mu, 0)) - tm$mean) / tm$sd
      z_lat <- latent_centre(tm, rows)
      use   <- !is.na(z_lat) &
        pmax(round(expm1(z_lat * tm$sd + tm$mean)), 0) == mu
      use[is.na(use)] <- FALSE
      z_mu[use] <- z_lat[use]
      z_drw <- rnorm(N, z_mu, s_latent)
      draw  <- pmax(round(expm1(z_drw * tm$sd + tm$mean)), 0L)
      imp[[nm]][rows] <- .count_storage(draw)

    } else if (tm$type == "ordinal") {
      K        <- length(tm$levels)
      int_mu   <- as.integer(imp[[nm]][rows]) - 1
      o_lat    <- latent_centre(tm, rows) * tm$sd + tm$mean
      use      <- !is.na(o_lat) & pmin(pmax(round_class(o_lat, tm), 0), K - 1) == int_mu
      # The expected class of a species that is between two outer classes is
      # the middle one, so version B centres the draws on the filled class.
      use[is.na(use) | isTRUE(pred$expected_class)] <- FALSE
      int_mu[use] <- o_lat[use]
      s_orig   <- s_latent * tm$sd   # ordinal is integer-scale, no transform
      draw_i   <- pmin(pmax(round(rnorm(N, int_mu, s_orig)), 0L), K - 1L)
      imp[[nm]][rows] <- factor(tm$levels[as.integer(draw_i) + 1L],
                                levels = tm$levels, ordered = TRUE)

    } else if (tm$type == "proportion") {
      # logit transform: draw on z-score scale, back via plogis
      mu       <- imp[[nm]][rows]
      p_mu     <- mu
      # A donor of 0 or 1 (match_observed = "pmm") as preprocessing encodes it.
      p_mu[mu == 0] <- 0.001
      p_mu[mu == 1] <- 0.999
      logit_mu <- stats::qlogis(p_mu)
      z_mu     <- (logit_mu - tm$mean) / tm$sd
      z_drw    <- rnorm(N, z_mu, s_latent)
      imp[[nm]][rows] <- stats::plogis(z_drw * tm$sd + tm$mean)

    } else if (tm$type == "binary") {
      p   <- probs[[nm]][rows]
      idx <- rbinom(N, 1L, pmin(pmax(p, 0), 1)) + 1L
      imp[[nm]][rows] <- factor(tm$levels[idx], levels = tm$levels)

    } else if (tm$type == "categorical") {
      pm  <- probs[[nm]][rows, , drop = FALSE]
      idx <- apply(pm, 1L, function(p) {
        p <- pmax(p, 0); p <- p / sum(p)
        sample.int(length(p), 1L, prob = p)
      })
      imp[[nm]][rows] <- factor(tm$levels[idx], levels = tm$levels)

    } else if (tm$type == "zi_count") {
      # Gate: Bernoulli from P(nonzero). Magnitude: log1p-z latent draw
      # using the conformal score (or se_latent of the mag column). Do
      # not use pred$se — that slot is the delta-method SE of E[X].
      p_nz <- pmin(pmax(probs[[nm]][rows], 0), 1)
      gate <- stats::rbinom(N, 1L, p_nz)
      lc   <- tm$latent_cols
      z_mu <- as.numeric(pred$imputed_latent[rows, lc[2L]])
      if (!is.null(cs)) {
        s_latent <- cs
      } else if (!is.null(pred$se_latent) &&
                 ncol(pred$se_latent) >= lc[2L]) {
        s_latent <- pred$se_latent[rows, lc[2L]]
        s_latent[!is.finite(s_latent)] <- 0
      } else {
        s_latent <- 0
      }
      z_drw  <- stats::rnorm(N, z_mu, s_latent)
      # (a count that is not zero is at least 1)
      draw_c <- .count_storage(pmax(round(expm1(z_drw * tm$sd + tm$mean)), 1L))
      draw_c[gate == 0L] <- 0L
      imp[[nm]][rows] <- draw_c
    }
  }
  imp
}


#' @rdname multi_impute
#' @param x A stochastic-completion or posterior MI object.
#' @section Printing:
#' Prints diagnostic or posterior/convergence summaries. Cell counts refer to
#' targeted cells; a targeted cell can remain missing if a prediction is
#' unavailable. Displaying an object does not authorize downstream pooling.
#' The `...` argument is currently unused.
#' @return The print method returns `x` invisibly.
#' @export
print.pigauto_mi <- function(x, ...) {
  n_sp  <- length(x$data$species_names)
  traits <- vapply(x$data$trait_map, "[[", character(1), "name")
  p <- length(traits)

  total_cells <- length(x$imputed_mask)
  n_imp_cells <- sum(x$imputed_mask)
  pct <- if (total_cells > 0) 100 * n_imp_cells / total_cells else 0

  if (identical(x$draws_method, "posterior")) {
    return(.print_posterior_mi(x, n_sp, traits, p, n_imp_cells, total_cells,
                               pct))
  }
  if (identical(x$draws_method, "joint")) {
    return(.print_joint_mi(x, n_sp, traits, p, n_imp_cells, total_cells, pct))
  }
  cat("pigauto experimental stochastic completion diagnostics\n")
  method_label <- switch(x$draws_method %||% "mc_dropout",
    mc_dropout = "MC dropout",
    conformal  = "conformal-width sampling",
    x$draws_method
  )
  cat(sprintf("  M        : %d completion draws (%s)\n", x$m, method_label))
  cat(sprintf("  Species  : %d\n", n_sp))
  if (isTRUE(x$data$multi_obs)) cat(sprintf("  Rows     : %d\n", x$data$n_obs))
  cat(sprintf("  Traits   : %d -- %s\n", p,
              paste(traits, collapse = ", ")))
  cat(sprintf("  Cells    : %d targeted / %d total (%s)\n",
              n_imp_cells, total_cells, .fmt_pct(pct)))

  cat("\n  Access diagnostic draws:  mi$datasets[[i]]\n")
  cat("  Downstream inference:     unsupported for these draws\n")
  cat("  For inference:            use the default draws of multi_impute()\n")
  invisible(x)
}


# Names of the arguments in `args` that differ from the default they have in
# multi_impute() or, for `...`, in the first of the given functions that has them.
.set_args <- function(args, ...) {
  funs <- list(...)
  if (!length(funs)) funs <- list(multi_impute)
  is_set <- vapply(names(args) %||% character(0), function(nm) {
    for (f in funs) if (nm %in% names(formals(f))) {
      default <- eval(formals(f)[[nm]])
      return(!isTRUE(all.equal(args[[nm]], default)) &&
               !identical(args[[nm]], default[1L]))
    }
    TRUE
  }, logical(1))
  names(args)[is_set]
}


# ---- Internal: print method body for draws_method = "posterior" ------------
.print_posterior_mi <- function(x, n_sp, traits, p, n_imp_cells, total_cells,
                                pct) {
  post <- x$posterior
  ctl <- post$control
  dg <- post$diagnostics
  cat("pigauto posterior multiple imputation (phylogenetic mixed model)\n")
  cat(sprintf("  M        : %d completed data sets (posterior predictive)\n",
              x$m))
  cat(sprintf("  Species  : %d\n", n_sp))
  cat(sprintf("  Traits   : %d -- %s\n", p, paste(traits, collapse = ", ")))
  cat(sprintf("  Cells    : %d targeted / %d total (%s)\n",
              n_imp_cells, total_cells, .fmt_pct(pct)))
  # After k automatic extensions each chain ran (k + 1) * n_iter sweeps
  # after burn-in and the kept draws are every thin * (k + 1)-th sweep.
  n_ext <- attr(dg, "n_extensions") %||% 0L
  cat(sprintf("  MCMC     : %d chains x (%d burn-in + %d sweeps, thin %d)%s%s\n",
              ctl$n_chains, ctl$burnin, (n_ext + 1L) * ctl$n_iter,
              (n_ext + 1L) * ctl$thin,
              if (n_ext > 0L) sprintf(", extended %d time(s)", n_ext) else "",
              switch(ctl$param_uncertainty,
                     none = "; covariances fixed (plug-in mode)",
                     both = "; plug-in draws also in mi$posterior_improper",
                     "")))
  lam <- colMeans(post$params$lambda)
  cat(sprintf("  lambda   : %s (%s)\n",
              paste(sprintf("%s = %.2f", names(lam), lam), collapse = ", "),
              switch(ctl$param_uncertainty,
                     none = "at the posterior-mean covariances",
                     "posterior means")))
  cat(sprintf(paste0("  Converged: %s (max R-hat %.3f, needs < 1.05; ",
                     "min bulk ESS %.0f, needs > 400)\n"),
              if (isTRUE(post$converged)) "yes" else if (isFALSE(post$converged)) "NO" else "not recorded",
              .worst(dg$rhat, max), .worst(dg$ess_bulk, min)))
  if (isFALSE(post$converged)) {
    cat("             Increase posterior_control$n_iter before using these draws.\n")
  }
  cat("\n  Access datasets:          mi$datasets[[i]]\n")
  cat("  Per-cell 95% intervals:   mi$posterior$cell_interval\n")
  if (identical(x$mi_workflow, "pigauto_posterior_plugin_diagnostic")) {
    cat("  Downstream inference:     unsupported for these draws (plug-in\n")
    cat("                            validation mode; rerun with\n")
    cat("                            param_uncertainty = \"full\")\n")
  } else {
    cat("  Downstream inference:     with_imputations(mi, f) then pool_mi()\n")
  }
  invisible(x)
}


# The joint draws always come from the joint model. One warning when impute()
# with the same input would use the older model (see .pick_model() and .hold_older()).
.warn_not_impute_model <- function(data, trait_model, lambda_mode, dots, gnn) {
  legacy <- isTRUE(gnn) && identical(dots$network[1L], "legacy")
  by <- if (trait_model == "older") {
    'trait_model = "older"'
  } else if (trait_model == "auto") {
    set <- !is.null(getOption("pigauto.joint_model")) || !is.null(getOption("pigauto.mar_shift"))
    if ((!set && legacy) || identical(.pigauto_shift_opt("model"), "shared")) .older_asked_by(legacy)
  }
  by <- c(by, .older_model_args(
    data, lambda_mode = lambda_mode, lambda_fixed = NULL,
    discrete_lambda = dots$discrete_lambda %||% "estimate",
    em_iterations = dots$em_iterations %||% 0L, joint_solver = dots$joint_solver %||% "inhouse",
    predict_method = dots$predict_method %||% "auto",
    joint_refine_iter = dots$joint_refine_iter %||% 0L,
    multi_obs_aggregation = dots$multi_obs_aggregation %||% "hard", predict_route = NULL))
  if (!length(by)) return(invisible())
  one <- length(by) == 1L
  warning(structure(class = c("deprecatedWarning", "simpleWarning", "warning", "condition"),
    list(message = paste0(
      "multi_impute() draws its completed data sets from the joint model, but impute() with the ",
      "same input would use the older model of pigauto 0.13.0, because of ",
      paste(by, collapse = ", "), ". So these data sets come from another model than impute()'s fill.",
      if (trait_model == "older") " Here trait_model = \"older\" is not used.",
      " The older model is deprecated and will be removed in the next version. Use the default, the ",
      "joint model, in both functions (leave ", if (one) "it" else "them", " out)."), call = NULL)))
  invisible()
}

.warn_old_mc_dropout <- function() {
  .warn_deprecated_once("draws_mc_dropout", "`draws_method = \"mc_dropout\"`",
                        "the default draws (for a prediction on each tree, impute() on each tree)")
}

# ---- Internal: resolve draws_method = "auto" --------------------------------
# "joint" (one row per species: the joint model that impute() uses, for every trait
# type), "rows" (several rows per species, every trait type),
# or stop with a reason. The Markov chain and the diagnostic draws need an
# explicit choice. Missing-cell and tree checks are left to the chosen route so
# its own error messages apply.
.mi_resolve_draws_auto <- function(traits, tree, species_col, trait_types,
                                   multi_proportion_groups, log_transform,
                                   covariates, verbose = TRUE) {
  # Several rows per species: the joint model for rows (R/row_table.R).
  rows <- !is.null(species_col) &&
    anyDuplicated(Filter(function(sp) sp %in% tree$tip.label,
                         .as_species_names(traits[[species_col]]))) > 0L
  reason <- NULL
  # (names that are not in the tree are reported when the tables are made)
  data <- withCallingHandlers(suppressMessages(preprocess_traits(
    traits, tree, species_col = species_col, trait_types = trait_types,
    multi_proportion_groups = multi_proportion_groups,
    log_transform = log_transform)), warning = function(w) {
      if (grepl("species in traits not found in tree", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
    })
  types <- vapply(data$trait_map, `[[`, character(1), "type")
  names(types) <- vapply(data$trait_map, `[[`, character(1), "name")
  # A column of names would be a trait with one class per species: useless, and very slow.
  ids <- .name_columns(traits, data, species_col)
  numbers <- .text_numbers(traits, setdiff(names(types)[types %in% c("binary", "categorical")], names(trait_types)))
  if (is.null(reason) && length(numbers)) {
    stop(paste(unlist(numbers), collapse = " "), " Correct or remove the values that are not numbers, and make the column numeric. ",
         "If the numbers are codes of classes, declare the trait in `trait_types`.", call. = FALSE)
  }
  if (is.null(reason) && length(ids)) {
    reason <- paste0("each value of ", paste(sprintf("`%s`", ids), collapse = ", "),
                     " belongs to one species only, so it looks like a column of names and not like a trait")
  }
  if (!is.null(reason)) {
    stop("multi_impute() cannot make completed data sets for a regression here, because ",
         reason, ". No diagnostic fallback was used. ",
         "If your regression does not use the columns that are in the way, leave ",
         "them out. For one filled table with an interval for each gap, use impute(). Other routes are in the article ",
         "'Regression with filled traits'.", call. = FALSE)
  }
  if (rows) {
    if (verbose) {
      message("All gaps are drawn from the joint model for several rows per species, which impute() uses too; ",
              "see ?multi_impute.")
    }
    return("rows")
  }
  if (verbose) {
    message("The gaps are drawn from the joint model that impute() uses. This does not show that ",
            "your pooled regression is valid; see ?multi_impute.",
            if (all(types == "continuous")) " For the Markov chain, set draws_method = \"posterior\".")
  }
  "joint"
}
