#' Fill missing trait values with a phylogenetic tree
#'
#' `impute()` fills the gaps (`NA`) of a trait table, using a tree and the other traits. Start with
#' `impute(traits, tree)`, then take the filled table with [completed_data()]. By default one joint model
#' of all traits fills the gaps, without a neural network (`gnn = TRUE` adds one).
#'
#' Use it when you want one filled table: to look up a value, or to draw a map or a plot. If the filled
#' traits go into a regression (gaps in the response, in a predictor or in both), use [multi_impute()].
#' An analysis that treats filled values as measured ignores their uncertainty and can give other
#' estimates.
#'
#' @inheritParams predict.pigauto_fit
#' @param traits data.frame with species as row names and one column for each trait. With `species_col`,
#'   a species can have several rows. Column types: `numeric`, `integer` (count), `factor` or `character`
#'   (yes/no or classes), `ordered` (ordinal) and `logical` (yes/no). See "Trait type auto-detection".
#' @param tree object of class `"phylo"`. It need not be ultrametric: pigauto uses the tree as a
#'   correlation matrix, so every species has the same variance.
#' @param species_col character or `NULL` (default: species are the row names, one row each). The column of
#'   `traits` that names the species. With it, a species can have several rows; with one row per species it
#'   works like row names. For repeated rows see `covariates`, and "One joint model for all traits" in [impute()].
#' @param trait_types named character vector, e.g. `c(Survival = "proportion", Parasites = "zi_count")`.
#'   The default `NULL` detects each type. `"proportion"` and `"zi_count"` must be given here.
#' @param ordinal_levels named list with the order of the levels of an ordered trait, e.g.
#'   `list(status = c("LC", "NT", "VU", "EN", "CR"))`. Each named column becomes an ordered factor with
#'   exactly these levels, also in the filled table. A measured value that is not in the list is an error.
#'   Default `NULL`.
#' @param multi_proportion_groups named list of compositions: groups of columns whose rows sum to 1, e.g.
#'   `list(colour = c("black", "blue", "red", "yellow"))`. Do not declare them in `trait_types`. Default
#'   `NULL`. In the joint model a composition of K parts is K - 1 log-ratio columns, so its parts and the
#'   other traits inform each other, and the order of the parts does not matter.
#' @param log_transform logical. With `TRUE` (default), each continuous trait whose measured values are all
#'   positive is logged and back-transformed. One zero or negative value switches this off for the whole
#'   trait; if only a few do so (one, or up to 5%), a message names their species. In [impute()], another message says when
#'   a trait with positive values gets lower limits below zero. Set `FALSE` for traits already on a log
#'   scale (e.g., log body mass), or they are logged twice, which can bias analyses on the log scale. With
#'   a mix of raw and logged traits, log the raw ones yourself and set `FALSE`. In a check on PanTHERIA
#'   (4,027 mammals, four logged traits, posterior draws), `TRUE` moved pooled slopes by up to 3.9 standard
#'   errors of the complete-data slope, in a direction that depended on the gaps; `FALSE` by up to 1.8.
#' @param covariates data.frame or matrix of environmental values with no `NA`. They help to fill the
#'   traits and are not filled themselves (put a variable with gaps in `traits`). Default `NULL`. Numbers
#'   are standardised; factors become one column per level.
#'
#'   **Matching rows.** With one row per species, put the species in the row names of `covariates`; a name
#'   that matches no species is an error. With `species_col`, include that column in `covariates` too: rows
#'   are matched by species, in order within each species (or by row name, for rows with the same name in
#'   both tables, given as text). A table with only row numbers that cannot be matched by `species_col`
#'   must have one row per row of `traits`, and is paired by position: another order gives species the
#'   wrong values, and pigauto warns only if the row names show it. If your species are called `"1"`, `"2"`
#'   and so on, give the row names as text (`rownames(covariates) <- as.character(id)`). Every species in
#'   the tree needs a row, also tips that are not in `traits` (cut the tree first with `ape::keep.tip()`).
#'
#'   A covariate with one value in all rows is not used, and a warning names it. Leave out columns that
#'   identify species. With `gnn = FALSE`, a numeric trait predicted on its own and too few measured values
#'   for the number of columns gives every unmeasured species the same average, without the tree; a warning
#'   says so.
#'
#'   **In the joint model**, which uses covariates for all traits: with one row per species, a numeric
#'   covariate with three or more values is one more column of the model; a factor, a two-valued covariate,
#'   and all covariates when there are many columns for the number of species, go into the mean of every
#'   trait. With several rows per species, each covariate has one slope between species and one within, so
#'   the gaps of one species can differ, also for classes. Classes and zero-heavy counts take at most 24
#'   columns. With `gnn = TRUE` and such traits in several rows, the model under the network has a straight
#'   line within species for each numeric trait and one prediction per species for classes. Only the joint
#'   model gives numeric standard errors of repeated rows. See
#'   [Covariates](https://itchyshin.github.io/pigauto/articles/covariates.html).
#' @param species_slopes character: one numeric column of `covariates`, e.g. `"year"`. Each species then
#'   has its own slope on it, for every trait. Default `NULL`: one slope for all species. See "Species
#'   slopes and a group effect" in [impute()].
#' @param slope_x character. `"within"` (default): the species slope acts on the distance of a row from the
#'   mean of its species. `"raw"`: it acts on the covariate itself, so species measured at other values of
#'   it also differ in level because of their slope.
#' @param row_group character: a column of `covariates` that says which rows belong together across
#'   species, e.g. study, observer or museum. Each group shifts the values of its rows, and the column is not
#'   used as a covariate. It needs 3 or more groups; with more than a few hundred the fit is very slow.
#'   Default `NULL`.
#' @param gnn logical. `FALSE` (default) uses no neural network and no torch or GPU calls. `TRUE` trains a
#'   network correction (see [fit_pigauto()]). Filled values (`completed`, `prediction`) use a model fitted
#'   to all measured cells; `evaluation` and every other score use the held-out fit, so no test cell leaks.
#'   With `FALSE`, `safety_floor = FALSE` and `phylo_signal_gate = FALSE`, the fill is the statistical model
#'   alone. With `missing_frac = 0` there are no conformal scores; a trait that the network helps to fill
#'   then gets its interval from the training values that each network left out.
#' @param gnn_fits positive integer (default `1L`): how many networks to train and average, with
#'   `gnn = TRUE`. Predictions can depend clearly on `seed`; 3 networks depend on it a little less and take
#'   about 3 times as long. Most of the difference between seeds comes from the held-out cells, which the
#'   networks share. See "Averaging several networks" in [fit_pigauto()].
#' @param epochs integer: most training epochs of the network. The default `NULL` uses 500 (2000 with
#'   `network = "legacy"`). It must be positive.
#' @param seed optional integer that makes a run repeatable, without changing the random numbers of your R
#'   session. Default `NULL` uses them. Predictions can differ between seeds; a fixed seed is for repeating,
#'   not a measure of uncertainty. With several rows per species the joint model uses fixed random numbers
#'   of its own, so it gives the same values for every seed. With `gnn = TRUE` on a graphics processor, runs
#'   can differ a little from rounding; `options(pigauto.device = "cpu")` avoids that.
#' @param verbose logical (default `TRUE`): print each step and notes about the fit, and the time so far
#'   for a long fit, or the time left where the steps can be counted.
#' @param threads The most threads the call asks for in this R process: a single whole number of 1 or more,
#'   or `NULL` (default). It limits R's matrix library, OpenMP and 'torch' during the call, and then puts
#'   the old values back, also after an error. It is for the whole call, not for each trait, tree or
#'   imputation. pigauto starts more R processes in one case only: [multi_impute_trees()] with its default
#'   draws and `threads` above 1.
#'
#'   With `NULL`, pigauto uses `options(pigauto.threads = )` if set, and otherwise at most 2 threads, never
#'   more than this process may use or the session is already set to. A number above what the process may
#'   use is lowered, with a warning; if that limit is detected wrongly, set
#'   `options(pigauto.max_threads = )`. The limit of R's package checks still applies. A forked R process
#'   always uses 1 thread.
#'
#'   More threads are often not faster. Without the network, results do not depend on the number of threads,
#'   apart from rounding; with it, repeat a result with the same `seed` and number of threads. Several R
#'   processes at once use processes times `threads` cores.
#'
#'   This is a request to the libraries, not a hard limit of the operating system, and it has been tested
#'   only with OpenBLAS built with OpenMP on Linux. Apple's Accelerate library knows only one thread or
#'   many, so only `threads = 1` limits it; on a Mac, torch takes a number only once in a session, so
#'   pigauto leaves it alone there. Functions without this argument, such as [build_phylo_graph()] and
#'   [evaluate()], follow the same default and option. [with_imputations()] and [pool_mi()] limit threads
#'   only if the option is set.
#' @param missing_frac numeric in `[0, 1)`, default `0.25`: the share of measured cells held out to score
#'   the predictions. `0` holds out none.
#' @param clamp_outliers,clamp_factor With `clamp_outliers = TRUE`, predictions of logged continuous traits,
#'   counts and zero-heavy count sizes are capped at `clamp_factor` (at least 1, default `5`) times the
#'   largest measured value. This limits extrapolation on the original scale; it is not an uncertainty
#'   bound, and a capped fill can lie below its 95% interval. Default `FALSE`.
#' @param conformal_split_val logical, default `FALSE`. `TRUE` splits the validation cells of each trait in
#'   half, one to choose the network weight and one for the conformal score, so the score is not chosen on
#'   the same cells. Intervals get wider when there are few cells, and each trait gets one width for all
#'   its gaps. **Deprecated** where each gap can have its own interval: `TRUE` then warns and will be
#'   removed. See [fit_pigauto()].
#' @param ... Other arguments of [fit_pigauto()], such as `interval_method`, `calibrate_probabilities` or
#'   `n_gnn_layers`. `impute()` sets `data`, `splits`, `graph`, `baseline` and `baseline_full` itself. With
#'   `calibrate_probabilities = TRUE` the probability slope is fitted on the validation cells, so their
#'   scores are optimistic; assess calibration on separate holdouts.
#' @param k_eigen integer or `"auto"` (default, scales with tree size): number of spectral features of the
#'   tree. Used only with `gnn = TRUE` and `network = "legacy"` (deprecated).
#' @param multi_obs_aggregation character: how the rows of a species are summed up for yes/no, class and
#'   zero-heavy traits. `"hard"` (default): the share of each class among a species' rows predicts other
#'   species; for its own missing rows the share is pulled towards the overall share, by an amount learned
#'   from how often rows of one species agree (a middle value if no species has two measured rows).
#'   `"soft"` also uses the shares but keeps probabilities between about 0.21 and 0.79; with several rows
#'   per species it selects the older model (deprecated). With `gnn = FALSE` the joint model for rows uses
#'   every row and not these shares. See [fit_baseline()].
#' @param trait_model character. `"auto"` (default) is the joint model for all traits, also with
#'   `gnn = TRUE` (only `network = "legacy"` starts from the older model). `"joint"`: one model for all
#'   traits, each with its own tree signal. `"older"`: the model of version 0.13.0. **Deprecated:** asking
#'   for the older model. pigauto warns once per session, and this choice will be removed in the next
#'   version. pigauto still uses parts of it for traits that the joint model cannot take, and when the joint
#'   model cannot be fitted.
#' @param lambda_mode,joint_solver,predict_method,joint_refine_iter,em_iterations,em_tol,em_offdiag,discrete_lambda
#'   \[Deprecated\] Settings of the older model; leave them at their defaults. Another value of
#'   `lambda_mode`, `joint_solver`, `joint_refine_iter` or `em_iterations`, `predict_method =
#'   "per_column"`, or `discrete_lambda = "fixed_1"` with a yes/no, class or zero-inflated count trait,
#'   selects that model. `discrete_lambda = "estimate"` (default) gives these traits their own lambda (the
#'   joint model always does). See [fit_baseline()].
#' @param safety_floor,phylo_signal_gate,phylo_signal_threshold,phylo_signal_method \[Deprecated\] Leave
#'   them out; they will be removed in a later version. `safety_floor = TRUE` lets the trait average take
#'   part in a fill (see "Safety floor"). `phylo_signal_gate = TRUE` (default `FALSE`) estimates Pagel's
#'   lambda of each trait from the training cells, and after calibration gives traits below
#'   `phylo_signal_threshold` (default `0.2`) to the mean (with `safety_floor = TRUE`) or to Brownian motion
#'   (otherwise); training is not skipped. A trait with several columns counts by its highest lambda. It
#'   needs validation cells in `splits$val_idx` (else a warning) and \pkg{phytools}. With `gnn = FALSE` it
#'   changes nothing unless `safety_floor = TRUE`. `phylo_signal_method` is `"lambda"`; `"blomberg_k"` uses
#'   the same threshold, which is not comparable, so give a threshold for K.
#'
#' @return A `"pigauto_result"` with:
#'   \describe{
#'     \item{completed}{Your `traits` table with the gaps filled. Measured values never change. A cell stays
#'       `NA` if its row is not in the fit or no prediction is available. A column stored as integers is a
#'       count and gets whole numbers; declared continuous or proportion, it keeps decimals and becomes
#'       numeric. In a partly measured composition row, the missing parts share 1 minus the measured parts,
#'       in the predicted proportions; if the measured parts already sum to 1 (or up to 1.01) the rest are
#'       0.}
#'     \item{imputed_mask}{Logical matrix in your row order, one column per trait (without `species_col`):
#'       `TRUE` marks a gap in a fitted row. It can still be `NA` in `completed`. Measured cells and rows
#'       outside the tree are `FALSE`.}
#'     \item{prediction}{A `pigauto_pred` object (see [predict.pigauto_fit()]) with predictions for every
#'       cell, measured and missing: `imputed`, `se` (**not** always a standard error; see "What `$se` means
#'       per trait type" there), `probabilities` and the 95% limits `interval_lower` and `interval_upper`
#'       (`conformal_*` are old copies). `interval_method` gives the rule per trait: `"se"` or
#'       `"conformal_se"` (each gap has its own width), `"conformal"` (one width), `"mixed"` or `NA`. For
#'       `zi_count` the interval is for the count when it is not zero. Its rows are in **tree order**, not
#'       yours. With species as row names use `i <- match(rownames(traits),
#'       rownames(result$prediction$imputed))` and `result$prediction$imputed[i, ]` (also for `se` and the
#'       limits); a species not in the tree gets `NA`. With `species_col` use
#'       `result$prediction$imputed[match(seq_len(nrow(traits)), result$data$input_row_order), ]`.}
#'     \item{evaluation}{Scores, one row per trait and split (or `NULL`). Judge accuracy by
#'       `split == "test"`: the validation cells were also used to choose and calibrate the predictions.}
#'     \item{fit, baseline, data, splits, tree}{The fitted `pigauto_fit`, the phylogenetic baseline, the
#'       prepared data, the held-out cells (`NULL` with `missing_frac = 0`) and the tree used.}
#'     \item{ordinal_routes}{For ordered traits, the model behind the scores (`scored_route`) and behind the
#'       filled values (`prediction_route`); else `NULL`.}
#'     \item{check}{A short summary of the input checks (see [check_pigauto()]).}
#'     \item{row_model}{Only with `species_slopes` or `row_group`; see "Species slopes and a group effect".}
#'   }
#' @section What gets imputed (read this first):
#'   Only cells that are `NA` in the input are filled. `result$prediction$imputed` has a prediction for
#'   **every** cell; it is for diagnostics, not the filled table. To take the filled values by trait:
#'   \preformatted{
#'   mask <- result$imputed_mask
#'   filled <- lapply(colnames(mask), function(nm) result$completed[[nm]][mask[, nm]])
#'   names(filled) <- colnames(mask)
#'   }
#'   A table with no gap stops with a pointer to [cross_validate()].
#'
#'   \strong{Imbalanced K-class traits.} A small trait with one very common class (in AVONET, `Migration` is about 78% Resident, 11% Partial
#'   and 12% Full at 300 species) can be filled with that class almost everywhere. Look at the filled
#'   classes with `table()`. To check class by class, hide measured values, run `impute()` and compare
#'   (`cross_validate()` gives overall scores only).
#'
#' @section Which species and traits to include:
#'   **Species.** Keep every species with a measured value in one of the traits, even if you do not need it:
#'   pigauto predicts from relatives. A species without any measurement adds almost nothing; keep only those
#'   you want a value for (leave the others out of the table and the tree, which saves time and memory). To
#'   fill a species that is in the tree but not in the table, add a row of `NA`
#'   (`traits[c("Species_a", "Species_b"), ] <- NA`; with a species column, fill that column too). Its value
#'   rests on relatives only, so read its interval and see [far_from_relatives()].
#'
#'   **Traits.** Another trait helps only if it is measured on species that lack the trait you want, and the
#'   two go together. A trait with few values, or missing in the same species, adds time and little else.
#'   To compare two sets of traits, hide known values and see which set predicts them better. See
#'   [Large trees](https://itchyshin.github.io/pigauto/articles/large-tree-imputation.html).
#'
#' @section One joint model for all traits:
#'   By default one model fills all traits together. Each trait has a part that follows the tree and a part
#'   that does not, and both can be correlated between traits; each trait has its own tree signal (lambda).
#'   A class or a count of zero is a cut of an unseen numeric trait. The distances between the cut points of an
#'   ordered trait are estimated from the data. The model is fitted by restricted
#'   maximum likelihood with weak priors, which keep tree signals and correlations away from extremes (with
#'   few species they pull correlations a little); see
#'   [why a REML fit has weak priors](https://itchyshin.github.io/pigauto/articles/how-it-works.html#weak-priors).
#'   Each gap has its own standard error.
#'
#'   **When the filled values are centred on the truth.** If gaps depend on another trait, four things must
#'   hold: that trait is measured where the gap is; the gaps do not depend on the missing value itself; the
#'   relation between the traits is a straight line (on the log scale for a logged trait; `impute()` warns
#'   about a curve); and all groups of species vary at about the same rate. A whole group of relatives with
#'   no measured value cannot show its rate, and a message names the trait.
#'
#'   **Intervals can be too narrow** for very small tables, for deep species in trees with tips at different
#'   depths (e.g., fossils), for proportions of exactly 0 or 1, and for clades that vary more than the rest
#'   and have few measured species.
#'   For numbers, see
#'   [the results](https://itchyshin.github.io/pigauto/articles/validation-results.html#prediction-interval-results).
#'   pigauto hides some measured cells the way the gaps are, predicts them, and widens the standard errors
#'   where their errors are larger than the model says, also in a group of relatives that varies more than the
#'   rest (never narrower; filled values do not change; with
#'   several rows per species only for species with no measured row of the trait). Even then, 95% intervals
#'   held 91 to 92.5% of hidden values in tables of 300 to 1,000 species with gaps that depend steeply on a
#'   trait or curved relations, and less for some traits. Gaps in whole groups of species are hardest.
#'   [multi_impute()] does not widen its draws this way (with one row per species), because wider draws pull
#'   pooled slopes towards zero; when errors are uneven across species, its standard error of a gap and the
#'   one here can differ about 1.3 to 4 times.
#'
#'   A trait with very few measured values says little about its links with other traits, so they are pulled
#'   to zero and its gaps get values near the trait mean (with 5 to 15 values among 60 species, 1.96 SE held
#'   82 to 94% of hidden values).
#'
#'   **More rules.**
#'   \itemize{
#'     \item `predict_method = "auto"` and `"exact"` mean the same here. Settings of the older model
#'       (`predict_method = "per_column"`, `discrete_lambda = "fixed_1"`, or another value of `lambda_mode`,
#'       `em_iterations`, `joint_solver`, `joint_refine_iter` or `multi_obs_aggregation`) select the older
#'       model, and pigauto says so. To repeat version 0.13.0, use `trait_model = "older"` with
#'       `interval_method = "conformal"` (both deprecated).
#'     \item A categorical trait of K classes is K - 1 yes/no steps, from the commonest class to the rarest
#'       (Hadfield and Nakagawa 2010), so each species has one class and the probabilities sum to 1. With the
#'       classes in another order, a class probability moved by 0.03 to 0.05 on average.
#'     \item An ordered trait gets the median class (on average the fewest classes from the truth); its
#'       latent value is the expected class, which can lie between classes.
#'     \item A composition of K parts is K - 1 log-ratio columns (centred log-ratios on the principal axes
#'       of the measured rows). `se_latent` has the standard error of each part on the centred log-ratio
#'       scale. Zeros become 1e-6 before the log, far from other values; merge rare parts if many are zero.
#'       Parts get no 95% intervals here; [multi_impute()] gives them.
#'     \item A trait with one class only, with too few measured values, or a composition with fewer than 3
#'       complete rows is not in the model. The older model fills it on its own (tree signal can still come
#'       from several traits), and a message names it. A warning says when the model could not be fitted or
#'       did not converge.
#'     \item **Several rows per species:** covariates that vary within a species also move the predictions of
#'       single rows. Numeric traits get an SE for each row with `gnn = FALSE`, or with `gnn = TRUE` if the
#'       network gives the trait no weight. It covers the uncertainty of the species value and the spread of
#'       rows within a species (taken as equal in all species), given the other traits of that row. For a
#'       measured cell it is the SE of a further row with the same covariates and no other trait known. A
#'       trait that is the same in all rows of each species gets the value of another row, with an SE of
#'       practically zero. In the older model numeric traits have `NA` SEs when the trait is the same in all
#'       rows of a species or when too few species have two or more rows: its rows minus its species, minus
#'       the covariate effects within species, must be at least 10 and at least 5 times the number of numeric
#'       traits; the same count for rows shared with another trait must reach 5 times that number, directly
#'       or through a third trait that shares enough rows with both (the smaller count is then used, which
#'       rests on the model). Two traits with fewer than 10 shared rows and no such link do not predict each
#'       other within a row. In that model `coverage_95` and `se_latent` are `NA` too, and yes/no and class
#'       uncertainty scores are kept.
#'     \item With several rows per species and a yes/no, ordered, unordered or zero-heavy trait, a fill is
#'       the mean over 500 draws of the covariances around the best fit (in 12 simulated tables, more
#'       accurate draws moved a number by 0.03 SE and a class probability by 0.01). A different order of the
#'       rows within a species changes fills slightly. With one row per species no draws are made.
#'   }
#'   [multi_impute()] draws from this model by default, and for several rows per species from the joint model
#'   for rows. Its help says what we found for each trait type.
#'
#' @section Trait type auto-detection:
#'   \itemize{
#'     \item `numeric`: continuous, logged if all measured values are positive
#'     \item `integer`: count, or continuous if a value is negative
#'     \item `factor` with two levels, ordered or not, and `logical`: binary (yes/no)
#'     \item unordered `factor` with more levels: categorical; ordered with more levels: ordinal
#'     \item `character`: a factor, then binary or categorical
#'   }
#'   Two types must be declared in `trait_types`: `"proportion"` (a number from 0 to 1, e.g. survival) and
#'   `"zi_count"` (a count with many zeros, e.g. parasites). A filled `zi_count` is 0 when zero is more
#'   likely than not; otherwise the probability of not zero times the back-transformed centre of the size,
#'   rounded and at least 1. So it is often lower than the mean of the draws, and `pooled_point` of
#'   [multi_impute()] is the median of its draws. The 95% interval is for the count when not zero, so a
#'   filled 0 can lie below it.
#'
#' @section Traits vs covariates:
#'   A trait is a column you want to fill (`NA` allowed, in `traits`). A covariate is a column you use to
#'   predict better (no `NA`, in `covariates`), for example geography, climate, habitat or a treatment. The
#'   same variable can be either: IUCN status with Data Deficient species is a trait (an ordered factor);
#'   IUCN status known for all species can be a covariate.
#'
#' @section Species slopes and a group effect:
#'   Two parts can be added to the joint model, for numeric traits and without the network. Both are off by
#'   default. Species slopes need several rows per species; a group effect also works with one.
#'
#'   `species_slopes = "year"` gives each species its own slope on year. Slopes are one more trait of the
#'   species, with a tree part and a part off the tree, and can go together with the levels and slopes of
#'   other traits, so a species with few rows borrows from others. `result$row_model` has `slopes` (per
#'   trait: the common slope with a 95% interval, the variance of the species slopes, its two parts, and the
#'   correlation of slope and level) and `by_species` (the slope of each species with a standard error that
#'   includes the uncertainty of the variances). They are in the units of your data, on the log scale for a
#'   logged trait (`log(1 + x)` for counts) and the logit scale for a proportion. The common slope is within
#'   species (differences between species means have their own effect). Its interval comes from draws of all
#'   variances. When slopes follow the tree, it is the slope at the root, not the mean of your species, so
#'   the interval can be wide.
#'
#'   The covariate must be complete and vary within at least 10 species for every trait. With less, or when
#'   nearly every species has two rows at the same distance, pigauto uses the common slope and says so. With
#'   fewer than 50 such species the variance of the slopes is rough.
#'
#'   `row_group = "source"` adds a random effect of the group, one per trait; its variances are in
#'   `result$row_model$groups`. Several species slopes, slopes for classes, and a covariate with gaps are
#'   not supported. The number of variances grows with the square of the number of traits, so use few (up to
#'   about 4).
#'
#' @section Tables that multi_impute() does not take:
#'   A trait with fewer than 3 measured values is filled here by the older model, one trait at a time, with a
#'   message; [multi_impute()] makes no completed data sets for such a table.
#'
#' @section Safety floor:
#'   For the deprecated `safety_floor = TRUE` only. The weights of the baseline and the network are chosen as
#'   with `FALSE`. That fill is then compared with the trait average (mean or class frequencies) on the
#'   validation cells: Brier score for yes/no and classes, squared error of `log1p(expected_counts)` for
#'   zero-inflated counts, squared error on the latent scale otherwise. If the model's mean loss is smaller
#'   or equal, the fill does not change (for yes/no and classes the average must also be better by more than
#'   its standard error). Otherwise the average gets the weight (in steps of 0.05) with the smallest loss,
#'   with a penalty that favours the model when there are few cells. A fixed-effect term stays, so this is
#'   not always a pure grand mean; compositions are excluded. The comparison uses few cells and can be wrong
#'   for others: with gaps that depend on a trait, 3 of 40 simulated tables with 100 species lost 40 to 59
#'   points of class accuracy, and conformal intervals hold fewer values where the average has weight. The
#'   fit stores `r_cal_bm`, `r_cal_gnn`, `r_cal_mean` and `mean_baseline_per_col`; with `FALSE`,
#'   `r_cal_mean = 0` and `r_cal_bm = 1 - r_cal_gnn`.
#'
#' @seealso [completed_data()] for the filled table; [summary.pigauto_result()], [plot.pigauto_result()]
#'   and [far_from_relatives()] to look at it; [evaluate()] and [cross_validate()] to check accuracy;
#'   [multi_impute()] when the filled traits go into a regression.
#'
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' df <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                 c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(df) <- tree$tip.label
#' df$Mass[seq_len(3L)] <- NA_real_
#' result <- impute(df, tree, verbose = FALSE)
#' head(completed_data(result))
#'
#' # Two species that are in the tree but not in the table
#' small <- df[4:28, ]
#' new <- setdiff(tree$tip.label, rownames(small))[1:2]
#' small[new, ] <- NA
#' filled <- impute(small, tree, verbose = FALSE, seed = 1)
#' completed_data(filled)[new, ]
#' }
#' @export
impute <- function(traits, tree, species_col = NULL,
                   trait_types = NULL,
                   multi_proportion_groups = NULL,
                   k_eigen = "auto",
                   log_transform = TRUE,
                   missing_frac = 0.25, n_imputations = 1L,
                   covariates = NULL,
                   epochs = NULL, verbose = TRUE, seed = NULL,
                   multi_obs_aggregation = c("hard", "soft"),
                   lambda_mode = c("estimate", "fixed_1", "cv", "bayes"),
                   discrete_lambda = c("estimate", "fixed_1"),
                   joint_solver = c("inhouse", "rphylopars"),
                   predict_method = c("auto", "exact", "per_column"),
                   joint_refine_iter = 0L,
                   em_iterations = 0L,
                   em_tol = 1e-3,
                   em_offdiag = FALSE,
                   pool_method = c("median", "mean", "mode"),
                   clamp_outliers = FALSE,
                   clamp_factor = 5,
                   match_observed = c("none", "pmm"),
                   pmm_K = 5L,
                   safety_floor = FALSE,
                   phylo_signal_gate = FALSE,
                   phylo_signal_threshold = 0.2,
                   phylo_signal_method = "lambda",
                   conformal_split_val = FALSE,
                   gnn = FALSE,
                   gnn_fits = 1L,
                   trait_model = c("auto", "joint", "older"),
                   species_slopes = NULL,
                   slope_x = c("within", "raw"),
                   row_group = NULL,
                   ..., ordinal_levels = NULL, threads = NULL) {
  .check_dots(names(list(...)), "impute", fit_pigauto)
  force(traits)
  # (the opt-in of .local_train_threads() is for an impute() call of the user's own, not one made by pigauto)
  own_call <- is.null(.thread_state$budget)
  .local_threads(threads)
  if (own_call && isTRUE(gnn)) .local_train_threads()
  # S3 default flip: capture BEFORE match.arg() reassigns predict_method.
  predict_method_explicit <- !missing(predict_method)
  if (!is.null(seed)) withr::local_preserve_seed()

  multi_obs_aggregation <- match.arg(multi_obs_aggregation)
  pool_method <- match.arg(pool_method)
  lambda_mode <- match.arg(lambda_mode)
  discrete_lambda <- match.arg(discrete_lambda)
  joint_solver <- match.arg(joint_solver)
  predict_method <- match.arg(predict_method)
  match_observed <- match.arg(match_observed)
  if (!isTRUE(clamp_outliers) && !isFALSE(clamp_outliers)) {
    stop("'clamp_outliers' must be TRUE or FALSE.", call. = FALSE)
  }
  n_imputations <- .check_positive_integer(n_imputations, "n_imputations")
  epochs <- .check_positive_integer(
    epochs %||% .default_epochs(list(...)$network, legacy = 2000L), "epochs")
  missing_frac <- .check_open_unit(missing_frac, "missing_frac")
  if (!is.logical(gnn) || length(gnn) != 1L || is.na(gnn)) {
    stop("'gnn' must be TRUE or FALSE.", call. = FALSE)
  }
  gnn_fits <- .check_gnn_fits(gnn_fits, gnn, conformal_split_val)
  trait_model <- match.arg(trait_model)
  if (identical(trait_model, "older")) .warn_older('trait_model = "older"')
  .hold_model(.pick_model(trait_model, gnn, network = list(...)$network))
  x_given <- !missing(slope_x)
  slope_x <- match.arg(slope_x)
  row_ask <- .rt_ask(species_slopes, slope_x, row_group, covariates, gnn, seed, x_given, trait_model)
  covariates <- .rt_covariates(covariates, row_ask)
  if (!is.numeric(clamp_factor) || length(clamp_factor) != 1L ||
      !is.finite(clamp_factor) || clamp_factor < 1) {
    stop("'clamp_factor' must be a single finite numeric >= 1.",
         call. = FALSE)
  }
  pmm_K <- .check_positive_integer(pmm_K, "pmm_K")
  .warn_old_settings(n_imputations = n_imputations, pool_method = pool_method,
                     match_observed = match_observed, pmm_K = pmm_K, safety_floor = safety_floor,
                     phylo_signal_gate = phylo_signal_gate,
                     phylo_signal_threshold = phylo_signal_threshold,
                     phylo_signal_method = phylo_signal_method)
  .check_no_decimals(list(seed = seed))
  if (!is.numeric(joint_refine_iter) || length(joint_refine_iter) != 1L ||
      !is.finite(joint_refine_iter) ||
      joint_refine_iter != as.integer(joint_refine_iter) ||
      joint_refine_iter < 0L) {
    stop("'joint_refine_iter' must be a non-negative integer scalar.",
         call. = FALSE)
  }
  joint_refine_iter <- as.integer(joint_refine_iter)

  # Apply declared ordinal orders before ANY consumer of trait columns —
  # including the Phase B3 advisory below, which keys on is.ordered() — so the
  # ordinal_levels route behaves identically to a user-constructed ordered()
  # column. build_completed() later fills this same coerced frame, so
  # `$completed` carries the ordered factors.
  traits <- .apply_ordinal_levels(traits, ordinal_levels)

  # Phase B3 Safety Check
  if (n_imputations == 1L && pool_method == "median") {
    for (trait_name in names(traits)) {
      col <- traits[[trait_name]]
      
      # Is it an Ordinal factor with K >= 3?
      is_ordinal_k3 <- is.factor(col) && is.ordered(col) && length(levels(col)) >= 3
      
      if (is_ordinal_k3 && any(!is.na(col))) {
        # Is it highly imbalanced? (Majority class > 70%)
        class_freqs <- table(col) / sum(table(col), na.rm = TRUE)
        is_imbalanced <- max(class_freqs) > 0.7
        
        # Is the number of observed values small? This is not the validation size.
        n_observed <- sum(!is.na(col))
        has_few_observations <- n_observed < 500
        
        # If ALL conditions are met, throw a formal CRAN-safe warning
        if (is_imbalanced && has_few_observations) {
          warning(
            sprintf(
              "Imbalanced K>=3 ordinal trait '%s' with fewer than 500 observed values may be predicted as the majority class.\nAssess predictions by class on representative held-out data.\nSee ?impute 'Imbalanced K-class traits' or vignette('common-pitfalls').",
              trait_name
            ),
            call. = FALSE
          )
        }
      }
    }
  }

  # 1. Preflight and preprocess. The internal checker captures the prepared
  # object so validation does not repeat preprocessing before graph creation.
  preflight <- .check_pigauto_internal(
    traits, tree, species_col = species_col, trait_types = trait_types,
    multi_proportion_groups = multi_proportion_groups,
    log_transform = log_transform, covariates = covariates,
    probe_runtime = isTRUE(gnn)
  )
  check <- preflight$check
  if (identical(check$status, "error")) {
    problems <- check$messages[check$messages$severity == "error", , drop = FALSE]
    stop("pigauto input check failed: ", paste(problems$text, collapse = " "),
         " Action: ", paste(unique(problems$action), collapse = " "), call. = FALSE)
  }
  check_warnings <- check$messages[check$messages$severity == "warning", , drop = FALSE]
  for (i in seq_len(nrow(check_warnings))) warning(check_warnings$text[[i]], call. = FALSE)
  if (identical(check$status, "not_needed")) {
    stop("All matched target cells are observed; fitting is not needed. Use ",
         "`cross_validate()` to assess predictive performance.", call. = FALSE)
  }
  prep_messages <- check$messages[check$messages$code %in%
                                    c("preprocess_message", "log_blocked_by_few_values"), , drop = FALSE]
  for (i in seq_len(nrow(prep_messages))) message(prep_messages$text[[i]])
  pd <- preflight$prepared

  # A setting of the older model selects that model before any cell is held out.
  .hold_older(pd, list(lambda_mode = lambda_mode, discrete_lambda = discrete_lambda,
                       em_iterations = em_iterations, joint_solver = joint_solver,
                       predict_method = predict_method, joint_refine_iter = joint_refine_iter,
                       multi_obs_aggregation = multi_obs_aggregation))
  pd <- .rt_mark(pd, row_ask)
  if (!isTRUE(pd$multi_obs) && .has_covariates(pd$covariates)) {
    .tell_many_covariates(ncol(.own_covariates(pd)$C), pd$X_scaled)
  }
  # (with the network, classes keep their earlier route: it fits the baseline many times over)
  if (!(isTRUE(gnn) && .cl_has(pd))) pd <- .rt_same(pd)

  # 2. Create val/test splits (unless user opts out).  We give the
  #    validation set a larger share (50%) than the default so that
  #    post-hoc gate calibration has enough cells to detect real
  #    improvements.
  if (missing_frac > 0) {
    # The column networks must not depend on the order of the traits.
    make_splits <- if (isTRUE(gnn) && !identical(list(...)$network, "legacy")) {
      .make_splits_by_name
    } else {
      make_missing_splits
    }
    splits <- make_splits(pd$X_scaled, missing_frac = missing_frac,
                          val_frac = 0.5,
                          seed = seed, trait_map = pd$trait_map)
    attr(splits, "train_on_test") <- TRUE   # (the networks fill the gaps)
  } else {
    splits <- NULL
  }

  # 3. Build phylogenetic graph (auto k_eigen scales with tree size).
  .local_steps(verbose)
  .say_step(paste0("Step 1 of 3: preparing the tree (", format(length(tree$tip.label), big.mark = ","), " species)."), verbose)
  #    Its tables of all pairs of species need about 80 GB each for 100,000
  #    species. fit_pigauto() makes those that the network needs; `graph` here
  #    only carries the tables that several fits of the older model share.
  k_eigen <- .resolve_k_eigen(k_eigen, length(tree$tip.label))
  if (isTRUE(gnn) && length(.graph_needs_early(list(...), pd$multi_obs))) {
    .stop_all_pairs(length(tree$tip.label))
  }
  graph <- .with_shared(NULL)

  # 4. Fit phylogenetic baseline.
  #    With gnn = FALSE, .warn_unused_covariates() below replaces the route
  #    warnings of fit_baseline() and fit_pigauto() with one plain warning.
  quiet_routes <- if (isFALSE(gnn)) .muffle_covariate_routes else identity
  # Tables that multi_impute() refuses: .say_no_mi() says which model fills them,
  # and takes the place of the note on traits outside the joint model.
  no_mi <- .no_mi_traits(pd)
  if (length(no_mi$few)) {
    covariate_quiet <- quiet_routes
    quiet_routes <- function(expr) .muffle_left_out(covariate_quiet(expr))
  }
  .say_step(paste0("Step 2 of 3: fitting the model", if (!is.null(splits)) " without the values set aside for checks", "."), verbose)
  step_start <- proc.time()[["elapsed"]]
  baseline <- .note_trained(pd, splits, quiet_routes(.fit_baseline_dispatch(pd, tree, splits = splits, graph = graph,
                           multi_obs_aggregation = multi_obs_aggregation,
                           em_iterations = em_iterations,
                           em_tol = em_tol,
                           em_offdiag = em_offdiag,
                           lambda_mode = lambda_mode,
                           discrete_lambda = discrete_lambda,
                           joint_solver = joint_solver, predict_method = predict_method,
                           joint_refine_iter = joint_refine_iter,
                           predict_method_explicit = predict_method_explicit,
                           seed = seed,
                           # (else a later fit fills the table and gives the messages)
                           final = isTRUE(gnn) && identical(list(...)$network, "legacy"))))

  if (verbose) {
    took <- proc.time()[["elapsed"]] - step_start
    .say_step(paste0("Step 3 of 3: ", if (isTRUE(gnn)) "training the neural network" else
              "fitting the model again, with all measured values",
            if (took >= 10) sprintf(" (step 2 took %s)", .time_text(took)), "."))
  }

  # gnn = FALSE (S3, docs/dev-log/arc/2026-09-18-gnn-off-contract.md): also
  # fit the tax-free PRODUCTION baseline here (splits = NULL, so every
  # observed cell can inform every other cell), so that fit_pigauto()
  # doesn't need to compute it. `baseline` above
  # stays the held-out fit used for every scorer (evaluate(), val_rmse,
  # test_rmse, conformal_scores).
  baseline_full <- NULL
  if (isFALSE(gnn)) {
    # S5b: reuse `baseline`'s (above, fit WITH splits) per-trait "auto"
    # choice -- this splits = NULL refit has no validation cells of its
    # own to re-decide with. predict_route overrides predict_method inside
    # fit_baseline(); falls back to predict_method unchanged when
    # `baseline` predates this field.
    baseline_full <- .note_trained(pd, NULL, quiet_routes(.fit_baseline_dispatch(pd, tree, splits = NULL, graph = graph,
                                  multi_obs_aggregation = multi_obs_aggregation,
                                  em_iterations = em_iterations,
                                  em_tol = em_tol,
                                  em_offdiag = em_offdiag,
                                  lambda_mode = lambda_mode,
                                  discrete_lambda = discrete_lambda,
                                  joint_solver = joint_solver, predict_method = predict_method,
                                  joint_refine_iter = joint_refine_iter,
                                  predict_method_explicit = predict_method_explicit,
                                  predict_route = baseline$predict_method_by_trait,
                                  earlier = baseline)))
    if (.has_covariates(pd$covariates)) {
      .warn_unused_covariates(baseline_full$covariates_used, pd, baseline_full)
    }
    # See the identical relabel comment in fit_pigauto()'s baseline_full
    # construction: a forced predict_route always reports "auto"; restore
    # `baseline`'s own verdict so an explicit predict_method request is not
    # misreported once replayed onto baseline_full.
    if (!is.null(baseline$predict_method_used)) {
      baseline_full$predict_method_used <- baseline$predict_method_used
    }
  }

  # Without the network no fit follows. With it, fit_pigauto() makes one more fit
  # and then frees the tables itself.
  if (isFALSE(gnn)) .drop_shared(graph)
  invisible(gc(full = TRUE, verbose = FALSE))

  # 5. Train GNN (or, when gnn = FALSE, fit the baseline-only pigauto_fit --
  # see fit_pigauto()'s gnn = FALSE branch, which makes zero torch:: calls)
  fit <- quiet_routes(fit_pigauto(
    data                   = pd,
    tree                   = tree,
    splits                 = splits,
    graph                  = graph,
    k_eigen                = k_eigen,
    baseline               = baseline,
    gnn                    = gnn,
    gnn_fits               = gnn_fits,
    baseline_full          = baseline_full,
    epochs                 = as.integer(epochs),
    verbose                = verbose,
    seed                   = if (is.null(seed)) NULL else as.integer(seed),
    safety_floor           = safety_floor,
    phylo_signal_gate      = phylo_signal_gate,
    phylo_signal_threshold = phylo_signal_threshold,
    phylo_signal_method    = phylo_signal_method,
    lambda_mode            = lambda_mode,
    discrete_lambda      = discrete_lambda,
    joint_solver           = joint_solver,
    predict_method         = predict_method,
    joint_refine_iter      = joint_refine_iter,
    conformal_split_val    = conformal_split_val,
    multi_obs_aggregation  = multi_obs_aggregation,
    em_iterations          = em_iterations,
    em_tol                 = em_tol,
    em_offdiag             = em_offdiag,
    ...
  ))
  .say_no_mi(no_mi, fit$baseline_full %||% fit$baseline)

  # Belt-and-braces GPU memory reclaim before predict().  fit_pigauto()
  # already moves its state_dict to CPU and calls cuda_empty_cache()
  # internally, but doing it again here handles any R-level references
  # to graph/baseline tensors that may linger between calls.  Essential
  # at n >= 5000 on cards with <= 46 GB to avoid OOM on the first
  # predict-stage allocation. Skipped entirely under gnn = FALSE: there is
  # no GNN, no CUDA state, and no torch:: call to make (S3 gnn-off contract).
  if (isTRUE(gnn)) {
    invisible(gc(full = TRUE, verbose = FALSE))
    if (torch::cuda_is_available()) {
      try(torch::cuda_empty_cache(), silent = TRUE)
    }
  }

  # 6. Predict
  pred <- predict(fit, return_se = TRUE,
                  n_imputations = as.integer(n_imputations),
                  pool_method = pool_method,
                  clamp_outliers = clamp_outliers,
                  clamp_factor   = clamp_factor,
                  match_observed = match_observed,
                  pmm_K          = pmm_K)

  .warn_beyond(pred$beyond_range, pd$X_scaled, NCOL(pd$covariates %||% matrix(0, 0, 0)),
               pd$trait_map, .never_widened(pd$trait_map, pred$interval_method))

  # 7. Build the completed data.frame: observed values preserved,
  #    missing cells filled with model predictions.  This is the primary
  #    user-facing output.
  #
  # `pd$input_row_order[k]` tells us the original-input row index for
  # internal position k.  build_completed needs this whenever
  # preprocess_traits reordered rows (multi-obs always; single-obs when
  # input row order didn't already match tree-tip order).
  completed_info <- build_completed(traits, pred$imputed, species_col,
                                     input_row_order = pd$input_row_order,
                                     trait_map = pd$trait_map)
  completed      <- completed_info$completed
  imputed_mask   <- completed_info$imputed_mask
  # (for the plots, in the row order of the prediction: with the network, the
  # prediction of a measured value is not that value)
  pred$imputed_mask <- imputed_mask[pd$input_row_order %||% seq_len(nrow(imputed_mask)), , drop = FALSE]

  for (note in .negative_limit_notes(traits, pd, pred$interval_lower, imputed_mask,
                                     log_transform)) message(note)
  for (note in .zero_heavy_notes(traits, pd, function(nm) {
    if (nm %in% colnames(imputed_mask)) completed[[nm]][which(imputed_mask[, nm])]
  })) message(note)

  # 8. Evaluate on test set (if splits exist)
  evaluation <- NULL
  scored_routes <- NULL
  if (!is.null(splits) && length(splits$test_idx) > 0) {
    eval_pred <- predict(fit, return_se = TRUE,
                         n_imputations = as.integer(n_imputations),
                         pool_method = pool_method,
                         clamp_outliers = clamp_outliers,
                         clamp_factor   = clamp_factor,
                         match_observed = match_observed,
                         pmm_K          = pmm_K,
                         .mask_observed_idx = c(splits$val_idx, splits$test_idx))
    evaluation <- tryCatch(
      evaluate_imputation(eval_pred, pd$X_scaled, splits),
      error = function(e) NULL
    )
    scored_traits <- unique(evaluation$trait[evaluation$n > 0L])
    scored_routes <- eval_pred$ordinal_baseline_routes[
      names(eval_pred$ordinal_baseline_routes) %in% scored_traits
    ]
  }

  ordinal_routes <- NULL
  prediction_routes <- pred$ordinal_baseline_routes
  if (length(prediction_routes)) {
    ordinal_names <- names(prediction_routes)
    ordinal_routes <- data.frame(
      trait = ordinal_names,
      scored_route = as.character((scored_routes %||% character())[ordinal_names]),
      prediction_route = unname(prediction_routes),
      stringsAsFactors = FALSE
    )
  }

  structure(
    c(list(
      completed    = completed,
      ordinal_routes = ordinal_routes,
      imputed_mask = imputed_mask,
      prediction   = pred,
      fit          = fit,
      baseline     = baseline,
      data         = pd,
      tree         = tree,
      splits       = splits,
      evaluation   = evaluation,
      check        = check
    ), if (!is.null(row_ask)) list(row_model = baseline_full$row_model)),
    class = "pigauto_result"
  )
}


# impute() fills some tables for which multi_impute() makes no data sets: a trait
# with fewer than 3 measured values (`few`).
.no_mi_traits <- function(data) {
  name <- vapply(data$trait_map, function(tm) as.character(tm$name), "")
  type <- vapply(data$trait_map, function(tm) tm$type, "")
  n <- vapply(data$trait_map, function(tm) sum(!is.na(data$X_scaled[, tm$latent_cols[1L]])), 1L)
  list(few = name[n < 3L & type != "multi_proportion"])
}

.muffle_left_out <- function(expr) {
  withCallingHandlers(expr, pigauto_model_note = function(m) {
    if (startsWith(conditionMessage(m), "Not in the joint model")) invokeRestart("muffleMessage")
  })
}

# The one message about such a table. `baseline`: the fit that fills it.
.say_no_mi <- function(no_mi, baseline) {
  few <- no_mi$few
  if (!length(few)) return(invisible())
  quoted <- function(x) paste0("'", x, "'", collapse = ", ")
  joint <- identical(baseline$joint_model, "two_part")
  older <- "the older model of pigauto 0.13.0"
  text <- c(
    if (joint) paste0(
      "Not in the joint model for all traits, so filled by the older model, one trait at a time: ",
      quoted(union(baseline$joint_latent$traits_not_in_model, few)), "."),
    if (!joint) paste0("impute() fills this table with ", older, "."),
    paste0("multi_impute() makes no completed data sets for a regression from a table like this",
           ", because ", quoted(few), if (length(few) > 1L) " have" else " has", " fewer than 3 measured values."))
  message(structure(class = c("pigauto_model_note", "simpleMessage", "message", "condition"),
    list(message = paste0(paste(text, collapse = " "), "\n"), call = NULL)))
}

# A binary trait declared on a numeric 0/1 column is decoded as a factor
# whose levels are the observed values ("0", "1").  Map it back through the
# level labels; as.numeric() on the factor would return the codes 1/2.
.imp_as_numeric <- function(x) {
  if (is.factor(x)) as.numeric(as.character(x)) else as.numeric(x)
}

# Route warnings about covariates carry a class so that impute() can replace
# them with one warning that names the traits and says what to do.
.covariate_route_warning <- function(...) {
  structure(class = c("pigauto_covariate_route", "simpleWarning", "warning", "condition"),
            list(message = paste0(...), call = NULL))
}

.muffle_covariate_routes <- function(expr) {
  withCallingHandlers(expr, pigauto_covariate_route = function(w) {
    invokeRestart("muffleWarning")
  })
}

# `used` flags the latent columns whose prediction used the covariates
# (fit_baseline()$covariates_used); NA marks a trait whose gaps got the average
# because of the covariates. Traits without gaps are not mentioned.
# `baseline`: the fit that fills the table. In the joint model for all traits
# (version B) covariates also act on whether a count is zero, and they can
# move single rows of a species (`row_shift`).
.warn_unused_covariates <- function(used, pd, baseline = NULL) {
  gaps <- Filter(function(tm) anyNA(pd$X_scaled[, tm$latent_cols[1L]]), pd$trait_map)
  type <- vapply(gaps, `[[`, character(1), "type")
  name <- vapply(gaps, `[[`, character(1), "name")
  any_used <- vapply(gaps, function(tm) any(used[tm$latent_cols] %in% TRUE), logical(1))
  averaged <- vapply(gaps, function(tm) anyNA(used[tm$latent_cols]), logical(1)) & !any_used
  sizes <- name[averaged & type == "zi_count"]
  unused <- !any_used & !averaged
  joint <- name %in% names(which(baseline$path == "two_part"))
  counts <- name[any_used & type == "zi_count" & !joint]
  by_row <- vapply(gaps, function(tm) {
    any(baseline$row_shift[, tm$latent_cols] != 0)
  }, logical(1))
  same <- any_used & !by_row
  text <- c(
    if (any(averaged)) paste0(
      "`covariates` could not be used to predict: ",
      paste(name[averaged], collapse = ", "),
      ". There are too few measured values for the number of covariate columns ",
      "(each level of a text or factor column counts as one). Every species ",
      "without a measured value was therefore predicted with the same average ",
      "of the measured values (on the log scale for log-transformed traits), ",
      "without using the tree. ",
      if (length(sizes)) paste0(
        "For ", paste(sizes, collapse = ", "), ", this applies only to the ",
        "size of the count, not to whether it is zero. "),
      "Remove columns that identify species, use fewer covariates, or leave ",
      "`covariates` out."),
    if (any(unused)) paste0(
      "`covariates` were not used to predict: ",
      paste(name[unused], collapse = ", "),
      if (any(joint)) paste0(
        ". The joint model uses covariates for all its traits, but the older model fills these. There, ",
        "they are used only for") else ". With `gnn = FALSE`, they are used only for a numeric trait that is ",
      "predicted on its own, has enough measured values (about ten or ",
      "more) and is clearly explained by them (at least 2% less residual ",
      "variance). To use them here, add each covariate to `traits` as a column, ",
      "or impute one numeric trait at a time."),
    if (length(counts)) paste0(
      "`covariates` were used for the size of the count, but not for whether ",
      "it is zero: ", paste(counts, collapse = ", "), "."),
    if (isTRUE(pd$multi_obs) && any(same)) paste0(
      "With `gnn = FALSE`, `covariates` are averaged for each species, so all ",
      "rows of a species get the same prediction",
      if (any(by_row)) paste0(" for: ", paste(name[same], collapse = ", ")), "."))
  if (length(text)) warning(paste(text, collapse = " "), call. = FALSE)
  invisible(NULL)
}

# ---- Internal: merge observed values with model predictions ---------------
# Returns the original traits data.frame with NAs replaced by imputed
# values, plus a boolean mask of which cells were filled.
#
# `input_row_order` (from `pd$input_row_order`) maps internal positions back
# to original input rows: imputed[k, ] corresponds to original[input_row_order[k], ].
# When supplied (post 2026-04-26 row-alignment fix) it is used to recover the
# user's row order; passing NULL falls back to the legacy match-by-rowname /
# 1-to-1 alignment behaviour for backward compat.
build_completed <- function(original, imputed, species_col = NULL,
                             input_row_order = NULL, trait_map = NULL) {
  # Align row order: imputed has rownames = species / obs ids used by the fit
  # Original may have row names OR a species column. We match on the
  # column types.

  # 1. Start from the original so columns are in user order and
  #    non-trait columns (if any, e.g. species_col) are preserved.
  completed <- original
  n_row <- nrow(original)
  trait_cols <- setdiff(names(original), species_col)

  imputed_mask <- matrix(FALSE, nrow = n_row, ncol = length(trait_cols),
                         dimnames = list(rownames(original), trait_cols))

  # 2. Row alignment.
  #
  # Pre-2026-04-26: multi-obs assumed `imputed` rows aligned 1:1 with input
  # rows ("Multi-obs: imputed rows align 1:1 with original rows in input
  # order"), but `preprocess_traits()` reorders rows internally to tree-tip
  # order, breaking that assumption when the input data.frame's species
  # column isn't already tree-tip-sorted.  Result: predictions for masked
  # cells were assigned to the wrong rows in `completed`, producing
  # near-zero correlation with truth on shuffled-input data.
  #
  # Fix: when `input_row_order` is supplied, use it to invert the reorder.
  # input_row_order[k] gives the original input-row index for internal
  # position k; we want the inverse: for each original row i, find the
  # internal position k such that input_row_order[k] == i.  That is
  # `match(seq_len(n_row), input_row_order)`, which is robust to the
  # synthetic NA rows that `preprocess_traits` appends for tree tips that
  # have no input data (those have input_row_order == NA and are simply
  # not matched).
  if (!is.null(input_row_order)) {
    imp_row <- match(seq_len(n_row), input_row_order)
  } else if (is.null(species_col)) {
    # Legacy path: match by rowname (single-obs without input_row_order)
    imp_row <- match(rownames(original), rownames(imputed))
  } else {
    # Legacy path: assume 1:1 (kept for backward compat with any external
    # callers of build_completed; not used by impute() itself anymore).
    imp_row <- seq_len(n_row)
  }

  # 3. Compositions (multi_proportion).  preprocess_traits() uses a
  #    composition row only when every component is present, so a partly
  #    missing row is predicted as a whole.  Keep the observed components and
  #    rescale the predicted missing ones to fill the remainder, so that the
  #    completed row sums to 1.
  for (tm in trait_map) {
    if (!identical(tm$type, "multi_proportion")) next
    cc <- if (!is.null(tm$input_cols)) tm$input_cols else tm$levels
    if (!all(cc %in% trait_cols) || !all(cc %in% names(imputed))) next
    obs <- as.matrix(original[, cc, drop = FALSE])
    miss <- is.na(obs)
    n_miss <- rowSums(miss)
    for (i in which(n_miss > 0 & n_miss < length(cc) & !is.na(imp_row))) {
      k <- cc[miss[i, ]]
      p <- vapply(k, function(v) as.numeric(imputed[[v]][imp_row[i]]), numeric(1))
      if (anyNA(p)) next
      left <- max(0, 1 - sum(obs[i, ], na.rm = TRUE))
      share <- if (sum(p) > 0) p / sum(p) else rep(1 / length(p), length(p))
      for (v in seq_along(k)) imputed[[k[v]]][imp_row[i]] <- left * share[v]
    }
  }

  # Whole numbers in the data, but declared as a measurement, a proportion or
  # part of a composition: their fills are not rounded.
  real_valued <- unlist(lapply(trait_map, function(tm) {
    if (tm$type %in% c("continuous", "proportion")) tm$name
    else if (identical(tm$type, "multi_proportion")) tm$input_cols %||% tm$levels
  }))

  for (nm in trait_cols) {
    if (!(nm %in% names(imputed))) next
    obs_col <- original[[nm]]
    imp_col <- imputed[[nm]][imp_row]
    # Rows with no internal counterpart are data-only input rows. They remain
    # visible in `$completed`, but are outside the fitted tree and must neither
    # be marked as filled nor receive an indexed prediction.
    missing_i <- is.na(obs_col) & !is.na(imp_row)
    imputed_mask[, nm] <- missing_i
    if (is.numeric(imp_col) && any(is.infinite(imp_col[missing_i]))) {
      stop("A fill of '", nm, "' is too large for the computer's numbers (above 1.8e308). ",
           "Use a larger unit for this trait.", call. = FALSE)
    }

    if (is.factor(obs_col)) {
      # Preserve factor levels and ordering from the original
      new_col <- obs_col
      if (any(missing_i)) {
        # imp_col is a factor with potentially the same levels
        imp_chars <- as.character(imp_col)
        new_col <- as.character(obs_col)
        new_col[missing_i] <- imp_chars[missing_i]
        new_col <- factor(new_col, levels = levels(obs_col),
                          ordered = is.ordered(obs_col))
      }
      completed[[nm]] <- new_col

    } else if (is.logical(obs_col)) {
      new_col <- obs_col
      if (any(missing_i)) {
        imp_as_logical <- if (is.factor(imp_col)) {
          as.character(imp_col) %in% c("TRUE", "yes", "1")
        } else {
          as.logical(imp_col)
        }
        new_col[missing_i] <- imp_as_logical[missing_i]
      }
      completed[[nm]] <- new_col

    } else if (is.integer(obs_col) && !(nm %in% real_valued)) {
      new_col <- obs_col
      if (any(missing_i)) {
        new_col[missing_i] <- .count_storage(round(.imp_as_numeric(imp_col)[missing_i]))
      }
      completed[[nm]] <- new_col

    } else if (is.character(obs_col)) {
      new_col <- obs_col
      if (any(missing_i)) new_col[missing_i] <- as.character(imp_col[missing_i])
      completed[[nm]] <- new_col

    } else {
      # numeric / double
      new_col <- obs_col
      if (any(missing_i)) {
        new_col[missing_i] <- .imp_as_numeric(imp_col)[missing_i]
      }
      completed[[nm]] <- new_col
    }
  }

  list(completed = completed, imputed_mask = imputed_mask)
}


#' Print a concise summary of an imputation result
#'
#' @rdname impute
#' @aliases print.pigauto_result
#' @usage \method{print}{pigauto_result}(x, ...)
#' @param x A \code{pigauto_result} object returned by \code{impute()}.
#' @param ... Additional arguments passed by \code{impute()} to \code{fit_pigauto()},
#'   such as \code{calibrate_probabilities = TRUE}, or \code{interval_method = "conformal"}
#'   for the older intervals with one width for each trait (deprecated where each gap can have its own); ignored by \code{print.pigauto_result()}.
#' @return Invisibly returns \code{x}.
#' @section Printing:
#' \code{print.pigauto_result()} reports species, traits and types, the
#' total and per-trait targeted-cell counts, the model that filled the table, which
#' traits have an interval of their own for each gap, and a route-specific inference
#' note. Held-out test metrics are shown for continuous and count traits
#' (RMSE and, when available, Pearson correlation), ordinal traits (Spearman
#' correlation), and binary and categorical traits (accuracy). The printout
#' does not show metrics for proportion, zero-inflated count, or
#' multi-proportion traits; see \code{result$evaluation} or
#' \code{evaluate_imputation()} for the available evaluation metrics.
#' For ordinal traits, \code{result$ordinal_routes} and the printout show the
#' baseline used to score held-out observations and the baseline used for
#' completed predictions. The scored route is \code{NA} when no observations
#' were scored for that trait.
#' Completed values are stored in \code{result$completed}. Some targeted
#' cells can remain \code{NA} when a prediction is unavailable.
#' When some filled continuous values are far from any measured relative, one
#' note says how many; see \code{\link{far_from_relatives}}. For trees of more than
#' 2,000 species the note says that this was not checked. Where it applies, the note
#' also mentions \code{interval_method = "se"}.
#' The method ignores \code{...} and returns \code{x} invisibly.
#' @export
print.pigauto_result <- function(x, ...) {
  cat("pigauto imputation result\n")
  gnn_weights <- x$fit$r_cal_gnn
  if (isFALSE(x$fit$model_config$gnn)) {
    cat("  GNN: off (baseline only)\n")
  } else if (length(gnn_weights) && all(is.finite(gnn_weights) & gnn_weights == 0)) {
    cat("  GNN: fitted, with zero calibrated weight for all traits\n")
  }
  cat("  Species :", length(x$data$species_names), "\n")
  if (isTRUE(x$data$multi_obs)) cat("  Rows    :", x$data$n_obs, "\n")
  cat("  Traits  :", length(x$data$trait_map),
      "--", paste(vapply(x$data$trait_map, "[[", character(1), "name"),
                  collapse = ", "), "\n")

  # Trait type counts
  types <- vapply(x$data$trait_map, "[[", character(1), "type")
  type_tab <- table(types)
  cat("  Types   :",
      paste(names(type_tab), type_tab, sep = "=", collapse = ", "), "\n")

  # Imputation summary
  if (!is.null(x$imputed_mask)) {
    per_trait <- colSums(x$imputed_mask)
    total_imp <- sum(per_trait)
    total_cells <- length(x$imputed_mask)
    cat(sprintf("  Cells   : %d targeted / %d total (%s)\n",
                total_imp, total_cells, .fmt_pct(100 * total_imp / total_cells)))
    if (total_imp > 0) {
      cat("  Per-trait targeted cell counts:\n")
      for (nm in names(per_trait)) {
        if (per_trait[[nm]] > 0) {
          cat(sprintf("    %-20s %d\n", nm, per_trait[[nm]]))
        }
      }
    }
  }

  cat(.model_lines(x), sep = "")
  cat(.rt_lines(x$row_model), sep = "")
  if (!is.null(x$prediction$se_note)) {
    cat("  Uncertainty: ", x$prediction$se_note, "\n", sep = "")
  }

  # The distances need an n-by-n matrix, so large trees get a pointer instead.
  small_tree <- length(x$tree$tip.label) <= 2000L
  far <- if (small_tree) tryCatch(far_from_relatives(x), error = function(e) NULL)
  se_traits <- .could_use_se_intervals(x)
  own <- names(which(x$prediction$interval_method == "se"))
  if (any(far$far, na.rm = TRUE)) {
    cat(sprintf(paste0("  Far from relatives: %d of %d filled continuous values\n",
                       if (all(far$trait[which(far$far)] %in% own)) {
                         paste0("    Their intervals are wider, but assume that all groups of species vary at\n",
                                "    about the same rate. See far_from_relatives().\n")
                       } else {
                         paste0("    If related species are very similar, these intervals can be too narrow.\n",
                                "    Other values are not shown to be safe. See far_from_relatives().\n")
                       }),
                sum(far$far, na.rm = TRUE), nrow(far)))
    if (any(far$trait[which(far$far)] %in% se_traits)) cat(.se_interval_hint)
  } else if (!small_tree && .filled_continuous(x)) {
    cat("  Far from relatives: not checked, because the tree has more than 2,000 species.\n",
        if (!length(own)) "    If whole groups of relatives are missing, these intervals can be too narrow.\n",
        "    far_from_relatives() lists the values, but needs much memory for large trees.\n",
        if (length(se_traits)) .se_interval_hint, sep = "")
  }

  # Evaluation metrics (held-out test set)
  if (!is.null(x$evaluation)) {
    test_df <- x$evaluation[x$evaluation$split == "test", ]
    if (nrow(test_df) > 0) {
      cat("\n  Held-out test-set metrics:\n")
      cat(sprintf("    %-20s %-12s %10s %10s\n",
                  "trait", "type", "metric", "value"))
      cat(sprintf("    %-20s %-12s %10s %10s\n",
                  strrep("-", 20), strrep("-", 12),
                  strrep("-", 10), strrep("-", 10)))
      for (i in seq_len(nrow(test_df))) {
        row <- test_df[i, ]
        if (row$type %in% c("continuous", "count")) {
          cat(sprintf("    %-20s %-12s %10s %10.4f\n",
                      row$trait, row$type, "RMSE", row$rmse))
          if (!is.na(row$pearson_r)) {
            cat(sprintf("    %-20s %-12s %10s %10.4f\n",
                        "", "", "r", row$pearson_r))
          }
        } else if (row$type == "ordinal") {
          cat(sprintf("    %-20s %-12s %10s %10.4f\n",
                      row$trait, row$type, "rho", row$spearman_rho))
        } else if (row$type %in% c("binary", "categorical")) {
          cat(sprintf("    %-20s %-12s %10s %10.3f\n",
                      row$trait, row$type, "accuracy", row$accuracy))
        }
      }
    }
  }

  if (NROW(x$ordinal_routes) > 0L) {
    routes <- x$ordinal_routes
    routes$scored_route[is.na(routes$scored_route)] <- "not scored"
    routes$prediction_route[is.na(routes$prediction_route)] <- "unavailable"
    cat("\n  Ordinal baseline routes:\n")
    print(routes, row.names = FALSE)
  }

  roles <- .describe_pigauto_result()
  cat("\n  Access the completed data.frame with  result$completed\n")
  cat("  Note:", roles$text[roles$role == "inference"], "\n")
  invisible(x)
}

.se_interval_hint <- paste0(   # for fits that asked for one width per trait
  "    When whole groups are missing, impute(..., interval_method = \"se\") held more of the\n",
  "    true values in our tests, but still not always 95%.\n")

# Continuous traits with filled values and default intervals, in a fit for
# which interval_method = "se" was available (see fit_pigauto()).
.could_use_se_intervals <- function(x) {
  if (!(isFALSE(x$fit$model_config$gnn) || identical(x$fit$model_config$network, "columns")) ||
      isTRUE(x$data$multi_obs) ||
      !is.null(x$data$covariates) || is.null(x$imputed_mask)) return(character())
  fit <- x$fit
  if (identical(fit$interval_method, "se")) return(character())
  # Same rule as predict(): the prediction must be the baseline itself.
  fit$interval_method <- "se"
  used <- x$prediction$interval_method
  filled <- colnames(x$imputed_mask)[colSums(x$imputed_mask) > 0]
  intersect(intersect(.se_interval_traits(fit, x$data$trait_map), filled),
            names(used)[used %in% "conformal"])
}

# Which model filled the table and how its intervals were made.
.model_lines <- function(x) {
  b <- x$fit$baseline_full %||% x$fit$baseline
  joint <- identical(b$joint_model, "two_part")
  rest <- b$joint_latent$traits_not_in_model
  quoted <- function(v) paste(v, collapse = ", ")
  used <- x$prediction$interval_method
  used <- used[!is.na(used)]
  own <- names(used)[used %in% c("se", "conformal_se")]; one <- names(used)[used == "conformal"]
  both <- names(used)[used == "mixed"]
  c(if (joint) "  Model   : joint model for all traits\n" else
      if (identical(b$joint_model, "fallback")) {
        "  Model   : older model (the joint model could not be fitted)\n"
      } else "  Model   : older model\n",
    if (joint && length(rest)) paste0("            older model for: ", quoted(rest), "\n"),
    if (joint && length(b$joint_latent$zi_part)) {
      paste0("            for ", quoted(names(b$joint_latent$zi_part)), ": joint model only for ",
             quoted(b$joint_latent$zi_part), ", older model for the other part\n")
    },
    if (length(own)) paste0("  95% intervals: each gap has its own, for ", quoted(own), "\n"),
    if (length(one)) paste0("  95% intervals: one width for all gaps, for ", quoted(one), "\n"),
    if (length(both)) paste0("  95% intervals: some gaps have their own and the others one width, for ",
                             quoted(both), "\n"))
}

.filled_continuous <- function(x) {
  mask <- x$imputed_mask
  if (is.null(mask)) return(FALSE)
  continuous <- vapply(Filter(function(tm) identical(tm$type, "continuous"), x$data$trait_map),
                       function(tm) tm$name, character(1))
  any(mask[, intersect(colnames(mask), continuous), drop = FALSE])
}

# A trait whose measured values are positive (apart from one value or up to 5%,
# as in .log_blocked_note()) but whose filled cells have lower limits below zero.
# Only a trait that was not log-transformed can get such limits. This is a
# message, not a warning: for a trait on a log scale the limits are right.
.negative_limit_notes <- function(traits, pd, lower, mask, log_transform) {
  if (is.null(lower) || is.null(mask)) return(character())
  rows <- pd$input_row_order %||% seq_len(nrow(lower))
  notes <- lapply(pd$trait_map, function(tm) {
    nm <- tm$name
    if (!identical(tm$type, "continuous") || isTRUE(tm$log_transform) ||
        !nm %in% colnames(lower) || !nm %in% colnames(mask)) return(NULL)
    measured <- traits[[nm]][rows]
    measured <- measured[!is.na(measured)]
    low <- sum(measured <= 0)
    if (length(measured) - low < 2L || low > max(1, 0.05 * length(measured))) return(NULL)
    limits <- lower[which(mask[rows, nm]), nm]
    limits <- limits[!is.na(limits)]
    n <- sum(limits < 0)
    if (!n) return(NULL)
    advice <- if (isTRUE(log_transform)) {
      "check its zero or negative values: they prevent the log transformation"
    } else {
      paste0("log_transform = TRUE keeps its limits above zero",
             if (low) ", but only if none of its measured values is zero or negative")
    }
    paste0("Trait '", nm, "': ", n, " of ", length(limits), " filled values have a lower limit below zero, ",
           "although ", if (low) "nearly all" else "all", " measured values are positive. If the trait cannot be ",
           "negative, ", advice, ". If it is on a log scale, or can be negative, this is right.")
  })
  unlist(notes)
}
