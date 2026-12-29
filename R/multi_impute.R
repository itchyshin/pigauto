#' Draw completed trait datasets
#'
#' Return `m` completed data sets in `$datasets`. Measured values are preserved.
#' By default (`draws_method = "auto"`), tables with one row per species are drawn from the joint model
#' that [impute()] uses, with or without `covariates`. With several rows per
#' species, all trait types are drawn from the joint model
#' for rows (see "Repeated rows and covariates"). When no completed data sets can be made, it stops with the reason.
#' Some filled trait types gave slopes too close to zero in our simulations; a note names them.
#'
#' Use this function when filled traits go into a regression. Put the response
#' and all predictors in `traits`, wherever the gaps are, then use
#' [with_imputations()] and [pool_mi()]. If you want one filled table, for
#' example for a map or a plot, use [impute()]. Its help page also says which
#' species and traits to include, and how to add a species without any
#' measurement.
#'
#' The explicit `"conformal"` and `"mc_dropout"` methods produce
#' completed data sets for prediction diagnostics only. Do not fit and pool
#' downstream estimates from those data sets.
#'
#' For what we tested with these draws, see "Draws from one joint model" below.
#'
#' @param threads The most threads the call asks for, or `NULL` (default).
#'   See [impute()] for what it limits and how the default is chosen.
#'   With yes/no, ordered, unordered or zero-heavy traits, several short chains
#'   of the draws can run side by side (from version 0.14.0.9000). The first fit
#'   runs on one core, and so do the chains of tables with more than 16 model
#'   columns. We suggest 4 threads for a large table; 8 gave little
#'   more in our tests. The data sets for a seed do not depend on the number.
#' @param profile_precision `"default"` or `"fast"`: how the variances and covariances are drawn in tables
#'   with yes/no, ordered, unordered or zero-heavy traits. `"default"` takes as many points of the likelihood as
#'   accurate draws need (about 1,000 to 2,500 for 50 data sets and 11 traits). `"fast"` takes 100 to 400, for a first look: in our tests with 11 traits it
#'   was about 4 times as quick. Against those of the default, its pooled standard errors were on average 7% smaller with 150 species, within 2% with
#'   1,000 and 3,000, and 11% larger with 10,000, so it does not get safer with more species. A single pooled
#'   slope was typically 0.2 standard errors away. Tables of numbers only always get accurate draws.
#' @section When to use this:
#'
#' With `draws_method = "conformal"` or `"mc_dropout"`, this function is
#' useful for comparing stochastic prediction behavior from one tree; those
#' draws are not for downstream inference. With the default, or with
#' `draws_method = "posterior"`, it returns draws that the
#' documented software route permits analysts to fit and pool under the
#' conditions in "Draws from one joint model" and "Posterior draws". This software eligibility does not
#' establish model compatibility or inferential performance across regimes;
#' the registered validation of `"posterior"` had five tested slope regimes fail and three
#' remain indeterminate. [with_imputations()] fits eligible analyses and
#' [pool_mi()] pools those fits.
#' [multi_impute_analysis()] is the separate analysis-aware backend for its
#' own documented regime.
#'
#' [multi_impute_trees()] runs this function on each tree of a sample of trees, so that pooled results carry the
#' uncertainty of the tree too.
#'
#' @param traits data.frame with species as rownames and trait columns.
#'   Same input format as [impute()]. Supported column types are
#'   numeric, integer, factor, ordered factor, and logical.
#' @param tree object of class `phylo` aligned with `traits`.
#' @param m integer. Number of stochastic completion datasets to generate
#'   (default `50`). More data sets make pooled standard errors steadier when many values are missing. Observed cells are identical across all `M`
#'   datasets; only originally-missing cells vary.
#' @param draws_method character. How stochastic draws are generated for
#'   missing cells. One of:
#'   \describe{
#'     \item{`"auto"`}{(default) Use `"joint"` for tables with one row per
#'       species, with any trait types and compositions, with or without `covariates`. With several rows per
#'       species, use the joint model for rows (see "Repeated rows and
#'       covariates"; `result$draws_method` is then also `"joint"`). Otherwise
#'       stop with the reason. The Markov chain and the diagnostic draws are never
#'       started automatically. The chosen method is stored in
#'       `result$draws_method`. For prediction diagnostics only, explicitly set
#'       `draws_method = "conformal"` or `"mc_dropout"`.}
#'     \item{`"joint"`}{Draw all gaps from the joint model for all traits. With the same seed it gives the same
#'       datasets as `"auto"`. A trait whose measured values are all the same (three or more of them) is filled with that value.
#'       See "Draws from one joint model".}
#'     \item{`"conformal"`}{Deprecated: to be removed in the next version. Explicit opt-in for prediction diagnostics only.
#'       Run the model once, then sample each
#'       originally-missing cell from a Normal distribution centred on the
#'       point estimate with SD = conformal_score / 1.96. Converting a
#'       split-conformal residual quantile to a Normal scale is a heuristic;
#'       a nominal held-out conformal diagnostic does not establish that these
#'       draws are suitable for downstream multiple-imputation inference.
#'       For continuous, count, ordinal, and proportion traits, when no finite
#'       conformal score is available, pigauto uses the latent-scale standard
#'       error (`pred$se_latent`) and converts draws back to the trait scale.
#'       With repeated observations,
#'       unavailable observation-level scales are never replaced with zero:
#'       a missing conformal score for a numeric trait stops diagnostic draws,
#'       unless the joint model for all traits gives an SE for each
#'       row (see \code{\link{impute}}).
#'       A trait with fewer than 5 measured values can stop with an error,
#'       because it has no SE and often no conformal score. Use `"auto"` instead,
#'       which needs three measured values, or measure the trait in
#'       more species or leave it out.
#'       Fitted point predictions are
#'       unchanged. Binary and
#'       categorical traits use Bernoulli /
#'       categorical draws from predicted probabilities.}
#'     \item{`"mc_dropout"`}{Add independent Gaussian perturbations per latent
#'       cell, scaled by selected baseline SD, or by the error at held-out
#'       cells for a numeric trait to which the network contributes. This
#'       returns `M` stochastic
#'       draws; when the GNN is enabled, its network runs use dropout in
#'       training mode. These prediction-diagnostic draws are not joint
#'       phylogenetic BM posterior draws and are unsupported for downstream
#'       inference.}
#'     \item{`"posterior"`}{The Markov chain, on request only. Continuous traits only, one row per species, no
#'       covariates. Fit a Bayesian multivariate phylogenetic mixed model by
#'       MCMC and return `m` completions drawn from the posterior predictive
#'       distribution of the missing cells. No GNN is fitted. See "Posterior
#'       draws" below. In simulation (continuous traits, 30% missing
#'       completely at random, 200 datasets per cell, n = 100 to 1000,
#'       lambda 0.3 to 1, trait correlation 0 or 0.5), a Rubin-pooled
#'       downstream PGLS slope and phylogenetic correlation had 95% interval
#'       coverage of 0.925 to 0.975 in every cell. At lambda = 1 with trait
#'       correlation 0.5, slope coverage was 0.955, 0.940 and 0.965 at
#'       n = 100, 300 and 1000 (reference frequentist MI:
#'       0.955, 0.920, 0.935). At n = 100 with correlated traits the pooled
#'       slope was biased by about -0.02 at lambda 0.3 and 0.7 (coverage
#'       0.96) and by -0.037 at lambda 1 (coverage 0.955). These results concern only the stated simulation regimes and
#'       do not establish inferential performance elsewhere. The registered
#'       validation found five tested posterior slope regimes failed and
#'       three indeterminate, and a larger December 2026 test met the
#'       criteria in four of six settings; see the [December
#'       results](https://itchyshin.github.io/pigauto/articles/validation-results.html#pooled-slope-december)
#'       and the [registered inferential
#'       results](https://itchyshin.github.io/pigauto/articles/validation-results.html#inferential-results).
#'       The previous residual prior (`posterior_control =
#'       list(residual_prior = "iw")`) attenuated the relationship between
#'       correlated traits at lambda near 1: coverage 0.96, 0.88 and 0.75 at
#'       the same three n.}
#'   }
#'   Conformal and MC-dropout draws perturb missing cells around a point
#'   prediction rather than drawing them jointly from their conditional
#'   distribution given the observed data. In a 16-regime simulation of a
#'   downstream phylogenetic regression (PGLS slope, two traits, 120
#'   replicates per regime), conformal draws biased the pooled slope by
#'   -0.20 to -0.46, and the pooled 95% intervals covered the truth in 0 to
#'   17% of replicates, in all 16 regimes; MC-dropout draws biased it by
#'   -0.03 to -0.38. The documented route permits
#'   `"joint"` and eligible `"posterior"` draws to be fitted with
#'   [with_imputations()] and pooled with [pool_mi()] under the conditions
#'   below. Software eligibility does not show that the resulting estimates
#'   and uncertainty are reliable. In the October registered validation of `"posterior"`, five
#'   of eight tested posterior-slope regimes failed the prespecified
#'   criteria and three were indeterminate; none was supported. In a larger
#'   December test with lambda estimated in the regression, four of six
#'   settings (all with lambda = 0.5) met the criteria, one failed and one
#'   was undecided. These results apply to those tested regimes. Other
#'   analyses need evidence for their model, data, and missingness process;
#'   see the [December
#'   results](https://itchyshin.github.io/pigauto/articles/validation-results.html#pooled-slope-december)
#'   and the [registered inferential
#'   results](https://itchyshin.github.io/pigauto/articles/validation-results.html#inferential-results).
#' @param species_col character or `NULL`. If set, marks the column
#'   in `traits` containing species identifiers and allows multiple
#'   observations per species. One row per species works exactly like row
#'   names. See [impute()] for details.
#' @param trait_types named character vector overriding auto-detected
#'   trait types for specific columns. Required for `"proportion"` and
#'   `"zi_count"`. See [impute()] and [preprocess_traits()]. Default
#'   `NULL` (auto-detect).
#' @param ordinal_levels named list giving the scientific order of ordinal
#'   levels, e.g. `list(status = c("LC", "NT", "VU", "EN", "CR"))`. Each
#'   named column is coerced to an ordered factor with exactly those levels
#'   before type detection, and the completed datasets return it as an
#'   ordered factor. Observed values absent from the declared levels are an
#'   error. See [impute()] / [read_traits()]. Default `NULL`.
#' @param species_slopes character. Name of one numeric column of \code{covariates}, such as
#'   \code{"year"}. Each species then has its own slope on it, for every trait. The default \code{NULL}
#'   gives all species the same slope. See "Species slopes and a group effect" in [impute()].
#' @param slope_x character. \code{"within"} (default): the species slope acts on the distance of a row
#'   from the mean of its species. \code{"raw"}: it acts on the covariate itself, so species that were
#'   measured at other values of it also differ in level because of their slope.
#' @param row_group character. Name of a column of \code{covariates} that says which rows belong together
#'   across species, such as the study, observer or museum. Each group shifts the values of its rows. The
#'   column is then not used as a covariate. It needs 3 or more groups; with more than a few hundred the fit is very slow.
#' @param multi_proportion_groups named list declaring compositional
#'   trait groups (rows summing to 1), e.g.
#'   `list(diet = c("plant", "invert", "vert"))`. Forwarded to
#'   [impute()] / [preprocess_traits()]. Default `NULL`.
#' @param log_transform logical. Log-transform every continuous trait whose
#'   observed values are all positive
#'   (default `TRUE`), then back-transform the imputations. One zero or negative
#'   value switches this off for the whole trait; if only a few values do so, a
#'   message names their species. Set it to
#'   `FALSE` when traits are already on a log scale (for example log body
#'   mass): otherwise they are logged a second time and imputed on a
#'   log(log) scale, which can bias analyses done on the log scale. With a
#'   mix of raw and already-logged traits, log the raw ones yourself and set
#'   `FALSE`. In a real-data check (PanTHERIA, 4,027 mammal species, four
#'   already-logged traits, posterior draws), the default shifted
#'   Rubin-pooled regression slopes by up to 3.9 standard errors of the
#'   complete-data slope, in a direction that depended on which values were
#'   missing; with `FALSE` the largest shift was 1.8.
#' @param missing_frac numeric. Fraction of observed cells held out for
#'   validation/test during training (default `0.25`). Passed through
#'   to [impute()].
#' @param covariates data.frame or matrix of fully observed environmental
#'   covariates, in the format of [impute()]. The default draws use them in the same way
#'   as [impute()] does (see "Repeated rows and covariates"). `draws_method = "posterior"`
#'   does not take covariates. The `"conformal"` and `"mc_dropout"` diagnostics pass them
#'   to [impute()]. Default `NULL`.
#' @param epochs integer. Maximum GNN training epochs, passed to [impute()].
#'   The default `NULL` uses 500, or 2000 with `network = "legacy"`.
#' @param verbose logical. Print progress (default `TRUE`): each step as it starts, and a bar with the
#'   time left where a step can be counted and takes more than 5 seconds.
#' @param seed optional integer. When supplied, makes fitting and imputation
#'   draws reproducible; the default `NULL` uses the current RNG stream.
#'   With `draws_method = "conformal"`, draw `i` uses `seed + i`, so runs whose
#'   seeds are less than `m` apart share draws: for independent repeats, use seeds
#'   at least `m` apart. Posterior and joint draws start from
#'   `seed` itself, so any two seeds give other draws. The same tree with its tips in another order
#'   gives other draws from the same distribution.
#' @param gnn logical. Passed through to [impute()] / [fit_pigauto()]. When
#'   `TRUE`, the neural network is trained. When `FALSE` (default),
#'   no network is used (see [fit_pigauto()]). With
#'   `draws_method = "mc_dropout"` this uses independent latent-cell Gaussian
#'   perturbations scaled by baseline SD, with no GNN dropout; an explanatory
#'   message is printed for that call. These are not joint BM posterior draws;
#'   `draws_method = "conformal"` is unaffected.
#' @param lambda_mode character. Pagel-lambda mode for the BM baseline,
#'   forwarded to [impute()] / [fit_pigauto()]. `"estimate"` (default) fits
#'   a per-trait Pagel's lambda on each continuous-family (BM-eligible)
#'   latent column. Discrete traits estimate their own lambda by default
#'   (`discrete_lambda = "estimate"`, passed through `...` to [impute()]);
#'   with a yes/no, class (ordered or not) or zero-inflated count trait,
#'   `discrete_lambda = "fixed_1"` selects the older model, which is
#'   deprecated. In that model, exact prediction can also use a shared `lambda_block`
#'   for its cross-trait conditional. `"fixed_1"`
#'   preserves the pre-lambda Brownian correlation matrix everywhere;
#'   `"cv"` and `"bayes"` are alternative per-column estimators. See
#'   [fit_pigauto()] for the full contract, including the
#'   `predict_method = "exact"` / `joint_refine_iter > 0` interaction with
#'   `lambda_block`.
#'   It is used by \code{"conformal"} and \code{"mc_dropout"} only. There, a value
#'   other than \code{"estimate"} selects the older model. Asking for that model is
#'   deprecated (see \code{trait_model} in \code{\link{impute}}). The joint draws
#'   always use the joint model: when [impute()] with the same input would use the
#'   older model, a warning says so.
#' @param posterior_control list of settings for `draws_method =
#'   "posterior"` (not used otherwise, and a message says so). Elements, with defaults:
#'   \describe{
#'     \item{`n_chains`}{`4L`. Number of MCMC chains. Chain 1 starts at the
#'       per-trait REML Pagel's lambda clamped to \[0.02, 0.98\] (up to 2,000
#'       tips; above that, or if the REML fit fails, at lambda = 0.9), and the
#'       other chains start from values dispersed around it.
#'       `mi$posterior$start` holds the REML lambda and chain 1's lambda
#'       before clamping.}
#'     \item{`n_iter`}{`5000L`. Sweeps per chain after burn-in.}
#'     \item{`burnin`}{`1000L`. Burn-in sweeps per chain (also used to tune
#'       the Metropolis step sizes).}
#'     \item{`thin`}{Default: `n_iter` integer-divided by
#'       `ceiling(keep_draws / n_chains)`, so
#'       that the chains together keep `keep_draws` sweeps.}
#'     \item{`keep_draws`}{`1000L`. Target number of kept posterior
#'       predictive draws across chains, used for the per-cell intervals.
#'       Must be at least `m`. The default `thin` keeps at least this many
#'       whenever `n_iter` is at least `ceiling(keep_draws / n_chains)`. If
#'       a user-set `n_iter` or `thin` keeps fewer (but at least `m`), a
#'       warning is raised and the intervals use the sweeps that were kept;
#'       keeping fewer than `m` is an error.}
#'     \item{`param_uncertainty`}{`"full"` (default), `"none"` or `"both"`.
#'       `"none"` is an improper plug-in mode for validation only: the
#'       covariance matrices are fixed at their posterior means from a full
#'       run, and only the missing cells (and the trait means) are drawn.
#'       Its result carries `mi_workflow =
#'       "pigauto_posterior_plugin_diagnostic"`, and [with_imputations()]
#'       and [pool_mi()] refuse it.
#'       `"both"` is also for validation only: it runs the sampler once and
#'       returns the proper results exactly as `"full"` does, plus the
#'       plug-in draws from the same run in `mi$posterior_improper`.}
#'     \item{`seed`}{Integer or `NULL`. Defaults to `seed`.}
#'     \item{`auto_extend`}{`TRUE`. If the chains fail the convergence rule
#'       (any split R-hat at least 1.05 or any bulk ESS at most 400), every
#'       chain continues from where it stopped for another `n_iter` sweeps
#'       and the diagnostics are recomputed on all sweeps after burn-in; this
#'       repeats until the rule is met or `max_extend` extensions have been
#'       made. Burn-in is not repeated and the Metropolis step sizes stay as
#'       tuned in burn-in, so an extended chain is the same chain as one run
#'       longer from the start. After `k` extensions the kept draws are every
#'       `thin * (k + 1)`-th sweep, spread over the whole run, so their
#'       number does not change. A fit that meets the rule first time is not
#'       affected. `FALSE` never extends.}
#'     \item{`max_extend`}{`3L`. Maximum number of extensions, a whole
#'       number from 0 to 10. The default allows at most 4 times `n_iter`
#'       sweeps per chain after burn-in.}
#'     \item{`residual_prior`}{`"sep"` (default) or `"iw"`. The default
#'       separation strategy uses half-Cauchy priors for residual standard
#'       deviations, scaled by the trait's observed latent-trait standard
#'       deviation, and an LKJ(1) prior for the full residual-correlation
#'       matrix. Before applying the numerical cutoff, the LKJ(1) prior does
#'       not give each pairwise correlation a uniform distribution when there
#'       are more than two traits. The cutoff also narrows the prior support;
#'       see the posterior-draw details. `"iw"`
#'       selects the legacy inverse-Wishart prior
#'       used before pigauto 0.11.0.9002; it is retained for reproducing
#'       earlier results.}
#'   }
#' @param ... additional arguments forwarded to [fit_pigauto()] via
#'   [impute()]. See [fit_pigauto()] for the full list, including the
#'   optional `safety_floor` control described below.
#'   With `draws_method = "conformal"`, `clamp_outliers` and `match_observed`
#'   move the centre of each draw, but the draws themselves are not capped or
#'   matched to measured values.
#'   With `calibrate_probabilities = TRUE`, the validation cells are used to fit
#'   the probability calibration slope. Scores on those cells can be optimistic.
#'   Use separate holdouts to assess probability calibration.
#'   For discrete traits, this affects diagnostic conformal draws only.
#'
#' @return An object of class `"pigauto_mi"` with components:
#'   \describe{
#'     \item{`datasets`}{A list of length `m`. Each element is a
#'       data.frame with the same shape as the input `traits`; observed cells
#'       are preserved. Columns keep their type, except that whole numbers
#'       declared as `"continuous"`, `"proportion"` or part of a composition become
#'       `double`, as do counts too large for an integer, and a trait declared
#'       `"ordinal"` becomes an ordered factor. Missing cells are filled
#'       with stochastic draws where available. A cell marked for imputation
#'       can remain `NA` if no prediction is available. These datasets are
#'       for prediction diagnostics, not downstream inference, except those of
#'       the joint model (the default; see "Draws from one joint model") and with
#'       `draws_method = "posterior"` (unless
#'       `posterior_control$param_uncertainty = "none"`). Fit the analysis to them with
#'       [with_imputations()] and pool the fits with [pool_mi()] (see
#'       `posterior` below and "Posterior draws").}
#'     \item{`m`}{Number of stochastic completion datasets.}
#'     \item{`pooled_point`}{A single data.frame of observed values and point
#'       completions for reporting; missing cells can remain `NA` when no
#'       prediction is available. It is
#'       the point completion returned by the selected route, not generally
#'       an average of the `m` decoded datasets. Use `datasets` for an
#'       eligible downstream multiple-imputation analysis. For the posterior
#'       route, missing-cell values decode the mean latent value over retained
#'       posterior predictive draws, not necessarily the `m` returned datasets. For the joint
#'       model they decode the mean latent value of the `m` datasets; a class is the most frequent
#'       one, and an ordered class or zero-heavy count the median. For a zero-heavy
#'       count this is the median of the draws. [impute()] fills 0 when zero is more
#'       likely than not, and otherwise the probability of not zero times the
#'       back-transformed centre of the size, at least 1.}
#'     \item{`se`}{Matrix of per-cell uncertainty summaries. For the
#'       conformal and MC-dropout routes, these come from the prediction step;
#'       for posterior draws, they are original-scale posterior predictive
#'       standard deviations calculated from all retained draws (from the `m`
#'       datasets with `draws_method` `"joint"`, where a yes/no trait or a category has 1 minus the share of
#'       its most frequent class). On these two routes a measured
#'       cell has 0, and a gap without draws, such as that of a species that is
#'       not in the tree, has `NA`. With `"joint"`, an ordered trait has the SD of its class
#'       number, and a yes/no or class trait has 1 minus the share of its most frequent
#'       class among the datasets, which is not a standard error. Their
#'       meaning depends on the method and trait type, and they need not
#'       describe the spread among the returned datasets. They are
#'       descriptive, not Rubin's-rules pooled standard errors, and must not
#'       be used for downstream pooling. With one row per species, [impute()]
#'       widens the standard error of a numeric gap where hidden measured cells
#'       show larger errors than the model says; the joint draws are not widened.
#'       When the errors are uneven across species, the two can therefore differ
#'       about 1.3 to 4 times. Wider draws would add noise to the filled values
#'       and pull pooled slopes towards zero.}
#'     \item{`draws_method`}{The method actually used, including the selected
#'       method when `draws_method = "auto"`.}
#'     \item{Diagnostic prediction outputs}{The `conformal_lower`,
#'       `conformal_upper`, `probabilities`, and `evaluation` components are
#'       returned for the conformal and MC-dropout routes, not for joint or posterior
#'       draws.}
#'     \item{`conformal_lower`, `conformal_upper`}{For diagnostic routes,
#'       lower and upper prediction-bound matrices. By default they are made
#'       from the standard error of each gap where it is valid, and otherwise
#'       from conformal scores. `interval_method = "conformal"` (passed to
#'       [fit_pigauto()]) asks for conformal scores. The `"conformal"` draws use
#'       the conformal scores where there are any, whichever rule made the
#'       bounds, so their spread can differ from the bounds. A bound matrix may contain
#'       `NA`; both components are `NULL` when there are no bounds. See
#'       [predict.pigauto_fit()] for scale and trait-specific interpretation.}
#'     \item{`interval_method`}{For diagnostic routes, the rule behind the
#'       bounds of each trait, as in [predict.pigauto_fit()].}
#'     \item{`probabilities`}{For diagnostic routes, a named list of class
#'       probabilities and, for a `multi_proportion` trait, component
#'       proportions (the mean of the draws on the MC-dropout route). See [predict.pigauto_fit()] for the per-type shapes.}
#'     \item{`evaluation`}{For diagnostic routes, validation- and test-set
#'       evaluation metrics
#'       from the underlying imputation fit. This is `NULL` when there are no
#'       test cells or when evaluation fails.}
#'     \item{Prediction row order}{On diagnostic routes, `se`, the bound
#'       matrices, and probability rows follow the fitted model's internal row
#'       order. `data$input_row_order[k]` gives the original input row placed
#'       at internal row `k`; `NA` marks a tree tip without an input row; use `order(data$input_row_order, na.last = NA)` to restore input-row order.
#'       `datasets` and `pooled_point` use original input row order, and so does `se` of joint and
#'       posterior draws.}
#'     \item{`mi_workflow`}{Method-dependent provenance. Prediction-diagnostic
#'       conformal and MC-dropout draws use `"pigauto_diagnostic_mi"`.
#'       Eligible posterior draws with parameter uncertainty use
#'       `"pigauto_posterior_mi_v1"` and can enter [with_imputations()] and
#'       [pool_mi()] under the documented posterior-route conditions. Draws
#'       from the joint model carry the same marker, because the same
#'       analyses can be fitted to them; it does not mean that both routes have
#'       the same statistical properties.
#'       Posterior draws with `param_uncertainty = "none"` use
#'       `"pigauto_posterior_plugin_diagnostic"`: covariance matrices are
#'       fixed while trait means and missing cells are drawn, and these
#'       draws remain ineligible for downstream pooling.}
#'     \item{`imputed_mask`}{Logical matrix aligned to the input rows and
#'       trait columns; `TRUE` marks an originally missing target in a row
#'       included in the fit, not necessarily a successful fill. A marked
#'       cell can remain `NA` if no prediction was available. When
#'       `species_col` is supplied, its column is excluded.}
#'     \item{`fit`}{The underlying [`pigauto_fit`][fit_pigauto()]
#'       object, retained for diagnostics and calls to [predict()][predict.pigauto_fit] on the
#'       fitted data. New-species prediction is not implemented. `NULL` for joint and posterior draws.}
#'     \item{`data`}{The [`pigauto_data`][preprocess_traits()] object.}
#'     \item{`tree`}{The input phylogeny.}
#'     \item{`species_col`}{Passed-through species-column name or
#'       `NULL`.}
#'     \item{`posterior`}{`draws_method = "posterior"`, and with fewer
#'       elements the joint model (see "Draws from one joint model").
#'       A list with
#'       `cell_interval` (data.frame: `row` (row of `traits`), `trait`,
#'       `lower`, `upper`, `median`; 95% posterior predictive interval on
#'       the original scale), `diagnostics` (data.frame: `parameter`, `rhat`,
#'       `ess_bulk`, with attributes `"converged"`, `"n_extensions"` (the
#'       number of automatic extensions made) and `"sweeps_per_chain"` (the
#'       sweeps after burn-in per chain that the diagnostics use)), `params`
#'       (list: `Sigma_P` and `Sigma_E` as `K x K x draws` arrays, `lambda` and `mu`
#'       as `draws x K` matrices, on the latent scale), `converged`,
#'       `pair_counts` (`K x K` matrix: the number of species in which both
#'       traits of a pair were measured; see "Posterior draws"),
#'       `control`, `hyper` (priors), `start` (REML lambda and chain-1 start
#'       lambda, before clamping to \[0.02, 0.98\]), `draw_index` (kept
#'       sweeps used for the `m` datasets),
#'       `wall_s` and `sweeps` (all sweeps, burn-in included, summed over
#'       chains). For this method `fit` is `NULL`, `se` holds
#'       the posterior predictive SD of each imputed cell, the class is
#'       `c("pigauto_posterior_mi", "pigauto_mi", "list")` and
#'       `mi_workflow` is `"pigauto_posterior_mi_v1"`
#'       (`"pigauto_posterior_plugin_diagnostic"` with
#'       `posterior_control$param_uncertainty = "none"`, which
#'       [with_imputations()] and [pool_mi()] refuse).}
#'     \item{`posterior_improper`}{Only with
#'       `posterior_control$param_uncertainty = "both"` (validation only). A
#'       list with `datasets` (`m` data.frames drawn with the covariance
#'       matrices fixed at their posterior means, with the same missing-cell
#'       limits described above, from the same
#'       chain run as `datasets`), `cell_interval` (same columns as
#'       `posterior$cell_interval`), and the fixed `Sigma_P` and `Sigma_E`.
#'       Not for downstream inference: it ignores parameter uncertainty.}
#'   }
#'
#' @details
#' With the default \code{draws_method = "auto"}, the gaps are drawn from the joint model;
#' unsupported inputs produce an error explaining why.
#' Conformal and MC-dropout diagnostics require explicit selection.
#' The completed datasets of these two are for exploring predictions only.
#' \code{with_imputations()} refuses them for downstream analysis.
#' The bounds from \code{impute()} instead describe a prediction
#' interval for a particular missing measurement. Check
#' \code{result$draws_method} before downstream fitting.
#'
#' The conformal and MC-dropout draws do not condition on a declared
#' substantive analysis model.
#' Consequently, stochastic variation alone does not make them proper or
#' congenial multiple imputations. The analysis-aware backend requires the
#' analysis model before generating draws and dispatches only across its
#' documented supported model classes.
#'
#' **`draws_method = "conformal"`**: Run the model once. For a
#' continuous latent column standardized to mean zero and unit variance,
#' missing values are sampled as
#' \eqn{z_{ij}^{(k)} \sim \mathrm{N}(\hat z_{ij},\; (q_{ij}/1.96)^2)}.
#' Here \eqn{q_{ij}} is the available split-conformal score: the global
#' trait score or, with Mondrian calibration, the near/far score for cell
#' \eqn{i}. Other trait types use their type-specific latent representation
#' and decoding described below. Dividing the score by 1.96 is a pragmatic
#' Normal-scale construction,
#' not an inference consequence of a nominal held-out conformal diagnostic. For discrete traits (binary,
#' categorical) it uses Bernoulli / categorical draws from the estimated
#' probability vector. For \code{zi_count} the gate is Bernoulli from
#' P(nonzero) and the conditional magnitude is drawn on the log1p-z
#' latent using the conformal score (or the magnitude latent SE when
#' scores are unavailable), not the reported SE of expected count. For
#' \code{multi_proportion} groups it draws the
#' K CLR latent columns with their BM latent SEs, projects back to
#' sum-zero CLR space, and decodes to the simplex. In a partly observed
#' composition the observed components are kept and the drawn ones share the
#' remainder, so a single missing component is the same in every dataset.
#'
#' **`draws_method = "mc_dropout"`**: Add independent Gaussian perturbations
#' per latent cell, scaled by selected baseline SD. This returns `M` stochastic
#' draws; when the GNN is enabled, its network runs use dropout in training
#' mode. These are prediction-diagnostic draws, not joint phylogenetic
#' BM posterior draws or validated downstream-inference imputations. A
#' baseline perturbation can contribute variation when the GNN weight is zero,
#' but this does not guarantee non-zero variation.
#'
#' **`draws_method = "posterior"`**: see the "Posterior draws" section.
#'
#' Nakagawa & Freckleton (2008, 2011) provide ecological missing-data context.
#' Their full-text passages were not verified for a blanket recommendation
#' about this workflow; they do not establish validity of pigauto draws.
#'
#' @references
#' Rubin DB (1987). *Multiple Imputation for Nonresponse in Surveys.*
#' Wiley.
#'
#' Nakagawa S, Freckleton RP (2008). "Missing inaction: the dangers of
#' ignoring missing data." *Trends in Ecology & Evolution* 23(11):
#' 592-596.
#'
#' Gelman A (2006). "Prior distributions for variance parameters in
#' hierarchical models." *Bayesian Analysis* 1(3): 515-534.
#'
#' Hadfield JD (2010). "MCMC methods for multi-response generalized linear
#' mixed models: the MCMCglmm R package." *Journal of Statistical Software*
#' 33(2): 1-22.
#'
#' Hadfield JD, Nakagawa S (2010). "General quantitative genetic methods for
#' comparative biology: phylogenies, taxonomies and multi-trait models for
#' continuous and categorical characters." *Journal of Evolutionary Biology*
#' 23(3): 494-508.
#'
#' Vehtari A, Gelman A, Simpson D, Carpenter B, Buerkner P-C (2021).
#' "Rank-normalization, folding, and localization: an improved R-hat for
#' assessing convergence of MCMC." *Bayesian Analysis* 16(2): 667-718.
#'
#' Nakagawa S, Freckleton RP (2011). "Model averaging, missing data and
#' multiple imputation: a case study for behavioural ecology."
#' *Behavioral Ecology and Sociobiology* 65(1): 103-116.
#'
#' The references provide methodological context for priors, phylogenetic
#' models and MCMC diagnostics. They do not establish pigauto's exact prior
#' specification, sampler correctness or package-specific diagnostic
#' thresholds. The "Posterior draws" section describes the implementation
#' and retained campaign evidence separately.
#'
#' @section Posterior draws:
#' **Validation boundary:** the results in this paragraph are for `draws_method = "posterior"`,
#' which was the default then, and not for the present default (for that, see "Draws from one joint
#' model"). In October 2026 the registered validation found
#' five of eight tested posterior-slope regimes failed and three were
#' indeterminate; none met the support criteria, and in four the regression
#' assumed lambda = 1 when it was 0.5. In December 2026 a larger test (4,000
#' datasets in each of six settings, 300 or 1,000 species, two continuous
#' traits, 30% missing, one predictor, lambda estimated in the regression) met
#' the prespecified criteria in four settings (all with lambda = 0.5), failed
#' in one (lambda = 0.9, 300 species; the pooled slope was 1.2% too small)
#' and was undecided in one (lambda = 0.9, 1,000 species). At lambda = 1 the
#' pooled slope is still slightly too small. These results are limited to the
#' tested settings and do not establish performance for a new analysis. See
#' [the December results](https://itchyshin.github.io/pigauto/articles/validation-results.html#pooled-slope-december)
#' and [the registered
#' inferential results](https://itchyshin.github.io/pigauto/articles/validation-results.html#inferential-results)
#' before using [with_imputations()] and [pool_mi()]. The separate
#' analysis-aware backend,
#' [multi_impute_analysis()], covers its own documented narrow regime.
#'
#' With `draws_method = "posterior"`, the latent (z-scored, optionally
#' log-transformed) traits follow the multivariate phylogenetic mixed model
#' \deqn{\begin{aligned}
#' \mathrm{vec}(Y) &\sim \mathrm{N}(\mathrm{vec}(1_n\mu^\top),\\
#' &\quad \Sigma_P \otimes R + \Sigma_E \otimes I_n),
#' \end{aligned}}
#' where \eqn{Y} is the \eqn{n}-species by \eqn{K}-trait matrix,
#' \eqn{\mu} is the vector of \eqn{K} trait means, and \eqn{\mathrm{vec}}
#' stacks matrix columns. Here \eqn{1_n} is an \eqn{n}-vector of ones,
#' \eqn{R} is the phylogenetic correlation matrix of the tree, and
#' \eqn{I_n} is the \eqn{n \times n} identity matrix. The model uses full
#' \eqn{K \times K} phylogenetic (\eqn{\Sigma_P}) and
#' residual (\eqn{\Sigma_E}) covariance matrices, with a flat prior on
#' \eqn{\mu}.
#' The implied Pagel's lambda of trait \eqn{k} is
#' \eqn{\Sigma_P[k,k] / (\Sigma_P[k,k] + \Sigma_E[k,k])}.
#'
#' The phylogenetic covariance uses a parameter-expanded inverse-Wishart
#' prior on its standardized covariance matrix and Normal priors on the
#' expansion parameters. The default residual
#' covariance prior uses a separation strategy: residual standard deviations
#' have half-Cauchy priors scaled by the observed latent-trait standard
#' deviations, and the full residual-correlation matrix has an LKJ(1) prior.
#' Before applying the numerical cutoff, the LKJ(1) prior does not give each
#' pairwise correlation a uniform distribution when there are more than two
#' traits. For numerical stability, the sampler gives zero prior density if
#' the smallest eigenvalue of the residual covariance matrix, standardized by
#' observed latent-trait standard deviations, is below 0.000001. In plain
#' language, on this standardized scale, variance along every unit-length
#' direction must be at least 0.000001. This cutoff narrows the prior support. The legacy
#' `posterior_control$residual_prior = "iw"` option instead uses an
#' inverse-Wishart prior on the residual covariance. Prior settings are
#' returned in `mi$posterior$hyper`.
#'
#' The sampler draws the phylogenetic effects, the trait means and the missing
#' cells as one block using the implementation's sparse phylogenetic
#' node-precision Cholesky factor, and updates the covariance matrices by
#' parameter-expanded Gibbs steps plus Metropolis moves with the
#' phylogenetic effects integrated out. Mixing is monitored with
#' rank-normalised split R-hat and bulk effective sample size (Vehtari et
#' al. 2021); `mi$posterior$diagnostics` reports them. Vehtari et al.
#' recommend R-hat below 1.01. Pigauto's R-hat cutoff of 1.05 is less strict
#' than the paper's recommendation; its bulk-ESS cutoff is 400. When any
#' R-hat is at least 1.05 or any ESS is at most 400, the chains are extended
#' automatically (`posterior_control$auto_extend` and `max_extend`), and a
#' warning is raised if the rule still fails after the last extension.
#' These diagnostics cover the monitored elements of `Sigma_P`, `Sigma_E`
#' and `lambda`; they do not establish adequate precision for every posterior
#' quantile or validate the sampler.
#'
#' Before fitting a downstream model, check
#' `attr(mi$posterior$diagnostics, "converged")`. If it is not `TRUE`, inspect
#' the per-parameter diagnostics and sampling controls, then refit and check
#' again. Do not interpret or pool the draws while the flag is false or
#' unavailable. Passing this package-specific convergence rule does not
#' establish calibrated downstream inference.
#'
#' **Evidence scope.** The earlier
#' [Rubin-study campaign](https://github.com/itchyshin/pigauto/blob/abf1229417fea75478205c7f7dfd7e96a6de09b2/docs/dev-log/arc/2026-10-02-rubin-pigauto-campaign.md)
#' used pigauto b565cad and subsequent separation-prior refits, 200 datasets
#' per cell, n = 100, 300 or 1000, lambda = 0.3, 0.7 or 1, trait correlation
#' 0 or 0.5, and 30% MCAR missingness. Its downstream targets were PGLS
#' slopes and phylogenetic correlations; the coverage claims above belong
#' to that study and distinguish the legacy IW from the separation prior.
#' The separate
#' [posterior acceptance sweep](https://github.com/itchyshin/pigauto/blob/main/docs/dev-log/mi-posterior/sep_validation/README.md)
#' used 40 regimes and its own gate rules. The later
#' [registered validation](https://github.com/itchyshin/pigauto/blob/da71711cdc6fcb587babaf4d5b323c4468cb4492/docs/dev-log/validation-20261018/scientific-report.md)
#' froze a different source and used the default separation prior. Its eight
#' posterior slope regimes used Brownian GLS, n = 300 or 1000, lambda = 0.5
#' or 1, trait correlation 0.7, 30% missingness under MCAR or phylogenetic MAR,
#' and 500 replicates per regime. Five failed and three were indeterminate;
#' empirical 95% coverage ranged from 86.2% to 95.2%. No inferential scenario
#' met all prespecified support criteria. In the four regimes with lambda = 0.5,
#' Brownian GLS was misspecified, and it also failed on the complete data;
#' estimating lambda restored near-nominal complete-data coverage in the three
#' regimes that were refitted (see
#' [why the controls failed](https://itchyshin.github.io/pigauto/articles/validation-results.html#why-the-controls-failed)).
#' The December 2026 test then used 4,000 new datasets in each of six
#' settings (300 or 1,000 species, lambda 0.5 or 0.9, 30% missingness,
#' lambda estimated in the regression) and the same three criteria. Four
#' settings (lambda = 0.5) met them; at lambda = 0.9 the pooled slope was
#' 1.2% too small with 300 species (failed, on bias) and 0.3% too small with
#' 1,000 (undecided). With no values missing the regression met the criteria
#' in all six settings, and with lambda fixed at 1 it failed in all six (see
#' [the December results](https://itchyshin.github.io/pigauto/articles/validation-results.html#pooled-slope-december)).
#' These campaigns should be compared
#' within their stated models, priors, missingness and acceptance rules.
#' Bayesian properness under the stated model does not by itself establish
#' that an applied analysis is calibrated.
#'
#' The `m` datasets are posterior predictive draws spaced evenly across the
#' kept sweeps of all chains. Per-cell 95% intervals in
#' `mi$posterior$cell_interval` come from all kept sweeps (`keep_draws` of
#' them by default), never from the `m` datasets.
#'
#' These draws come from a linear-Gaussian model of the imputed traits on
#' the scale where they were imputed (the log scale for traits
#' log-transformed by `log_transform`). The documented software route permits
#' downstream fitting only under the stated eligibility conditions: analyses
#' must be linear in the imputed traits on that scale and use variables among
#' the imputed traits. This fitting eligibility does not establish model
#' compatibility or inferential performance across analyses or tested
#' regimes. In the registered validation, five posterior slope regimes
#' failed and three were indeterminate, and in December four of six
#' settings with lambda estimated met the criteria; see
#' [the December results](https://itchyshin.github.io/pigauto/articles/validation-results.html#pooled-slope-december)
#' and [the registered inferential results](https://itchyshin.github.io/pigauto/articles/validation-results.html#inferential-results).
#' Each imputed trait must also have at least two observed values among the
#' rows being fitted; otherwise posterior mode stops and names the affected
#' traits. This minimum is a software requirement, not evidence that two
#' observations are enough for reliable estimation. A trait with the same
#' value in every measured species is an error too, because the residual prior
#' takes its scale from the spread of the measured values. Branch lengths of the
#' tree must be finite and not negative, and not all zero.
#'
#' The data inform the residual covariance of two traits only through species
#' in which both were measured. `mi$posterior$pair_counts` gives the number of
#' these species for each pair (on the diagonal, the number in which the trait
#' was measured). Where it is 0, no species shows the residual covariance of the
#' pair directly: it rests on the prior and on what the correlations of both
#' traits with other traits allow, also when the chains converged. Where it is
#' small, it depends strongly on the prior.
#' Not covered: covariates from outside the imputed traits, because the
#' imputation model does not contain them; nonlinear terms (such as squares)
#' or interactions among imputed traits; and analysing a log-transformed
#' trait on its raw scale. The GNN is not used,
#' and `gnn`, `epochs`, `missing_frac`, `lambda_mode` and other fitting
#' arguments are ignored (a message lists any that were supplied).
#' For this method, non-continuous traits, multiple observations per species, `covariates`, and input with no missing cells in the rows
#' of `traits` (tree tips absent from `traits` do not count) are errors.
#'
#' @section Draws from one joint model:
#' This section is about tables with one row per species, with or without `covariates`. For several rows
#' per species, see "Repeated rows and covariates" below. The simulations in this section had no covariates.
#'
#' The default draws all gaps together from one joint model of all traits, fitted once by restricted
#' maximum likelihood (REML), without the Markov chain of the posterior route. See the section on this model in
#' [impute()]. A message names the arguments you set that these draws do not use.
#' The default takes all trait types and compositions
#' (\code{multi_proportion_groups}). A composition of K parts counts as K - 1
#' columns of the model, so it costs about as much as K - 1 traits. In our
#' simulations with up to 8 parts and one other trait the draws settled; with 12
#' parts they did not, and \code{multi_impute()} then warns. Its cell intervals
#' and standard errors are given for each part on the share scale. In a partly
#' measured row the measured parts stay, and the drawn ones share the rest; the
#' measured parts do not inform the draw. In our simulations, slopes on a
#' filled trait with 3 or more classes or a zero-heavy count came out too close to zero, and so did
#' slopes on a filled yes/no or ordered trait that followed the tree closely. When such a trait has gaps,
#' `multi_impute()` says so in a note (`verbose = FALSE` turns it off).
#' `posterior_control` belongs to the chain and
#' is not used here. If the joint model cannot be fitted, or a trait has fewer than three measured values, `multi_impute()`
#' stops; it never starts the chain by itself. A trait whose three or more measured values are all the same does not stop it: every gap gets that value, and a message says so (if that holds for every trait, there is nothing to draw and it stops). (A `zi_count` trait with the same count above 0 everywhere does stop it: use the type "count" for it.) If the joint model did not converge, printing
#' the object says so instead of recommending to pool, and [with_imputations()]
#' warns. (With several rows per species, no completed data sets are made if the draws do not settle.)
#' The draws keep the spread of the model itself: the widening of the standard
#' errors that [impute()] does is not used, because it pulls slopes on a filled
#' trait towards zero.
#'
#' All traits of a dataset come from the same draw. Each trait that is not a number has a hidden
#' value on a continuous scale, drawn together with all other traits, and that value decides
#' the class: above or below a cut point (yes/no, ordered classes, zero or not zero). An unordered trait with K
#' classes has K - 1 such values, for K - 1 yes/no steps: the commonest class or not; if not, the second or not; and so on
#' (see [impute()]). Counts are whole numbers of 0 or more.
#'
#' These datasets can also be fitted with [with_imputations()] and pooled with
#' [pool_mi()], under the same conditions on the regression as posterior draws (for the trait types and the number of values see
#' above), but the two routes
#' are not the same method. The joint model is fitted by REML
#' with priors on the correlations. Its covariances are then drawn
#' anew for each dataset, and all gaps are drawn given
#' them. A normal distribution is fitted to the likelihood with its priors, on
#' the scale of log variances and Fisher z correlations, and each draw starts at a random point of it. A few long
#' steps on the exact likelihood (Hamiltonian Monte Carlo) then take away what the normal distribution misses. With traits that are
#' numbers, or with 100 species or fewer (one row for each), each draw takes its own steps, so the draws are independent. With classes and more
#' species a step costs more, so four chains run from such points: the first 8 to 24 steps of each are not kept, and set how long a step is, and
#' then one or two steps lead to the next draw. In our tests (16 tables each of 150, 400 and 1,000 species, 11 traits) pooled
#' slopes and standard errors did not differ from those of independent draws, or of a second run, by more than chance.
#' `profile_precision = "fast"` leaves the steps out: the draws come from the normal distribution itself, with its widths
#' measured on the likelihood in directions about which the data say little. The variances and correlations then vary too
#' little (SDs about two thirds of the right ones), with the effect on pooled results given under that argument. With one or two continuous traits a table can get weighted draws in their place:
#' many candidates, each with a weight that corrects it to the model (importance sampling), and a check of the weights.
#' When no normal distribution can be fitted, the way out is weighted draws, or short Markov chains with a message.
#' In the rare case that the fitting fails with yes/no, ordered, unordered or zero-heavy traits, a table with
#' more than four columns in the model (an unordered trait with K classes has K - 1, a zero-heavy count has two) gets
#' draws from a normal distribution around the fit, without a check.
#'
#' The draws have wider priors for the single correlations than the fit of [impute()]: those of the fit were too sure, and
#' intervals of correlations held the true value too rarely. The filled values of [impute()] do not change. So with one row per species, the class
#' probabilities of [impute()] are not exactly the class shares among these data sets,
#' and the most likely class can differ, mostly in small tables. The mean of a number over the data sets can differ from the value of
#' [impute()] too, because the draws average over what the data leave open about the covariances: in 30 small tables (two traits, 40 species),
#' the largest difference in a table was typically 0.3 standard errors, and at most 0.9. All priors, and why a
#' REML fit has them, are listed under
#' [Why a REML fit has weak priors](https://itchyshin.github.io/pigauto/articles/how-it-works.html#weak-priors).
#'
#' The validation results under "Posterior draws" are
#' for `draws_method = "posterior"` only. We tested the present default with continuous traits in 11,520 simulated tables: 192
#' settings with 2 to 5 traits, 60, 100 or 300 species, equal or very unequal lambda, correlations equal, unequal, of mixed
#' signs or zero, and 30% gaps, at random or depending on a complete trait (`m = 20`). The 95% intervals of the pooled slopes held the
#' true slope in 96% of cases (90% to 100% by setting), and slopes that are not zero were 2.4% too small
#' on average (3.8% with 60 species, 0.9% with 300). The model
#' behind the draws is a little less reliable for correlations: its 95% intervals held the true one in 95% of cases with
#' equal lambda, and in 93% with two traits of which one hardly follows the tree and the other follows it fully. In a harder test,
#' in which the tree and the non-tree correlation could differ, they held 95% with three traits, 92% with four and about 90% with five or six.
#' See [the present default](https://itchyshin.github.io/pigauto/articles/validation-results.html#present-default).
#'
#' **Which filled traits are good enough for a pooled regression?** We simulated tables from the model itself (100 and
#' 300 species, lambda 0.5 and 1, all hidden correlations 0 or 0.6, 30% gaps at random or depending on a complete trait,
#' `m = 20`, 100 tables per setting) and compared the pooled slope of a regression with the tree with the slope that the same
#' regression gives on average without gaps. The slope of the species without gaps is the usual alternative. Averages with correlation 0.6:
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
#' * With lambda 1 and a predictor that is not continuous, this regression misses its target too often even without any gaps. That is a
#'   fault of the regression, not of the filling, and the completed data sets did not make it worse.
#' * The species without gaps are not a clear way out. With lambda 1 their slopes were 12% to 36% too large for classes. With lambda 0.5 they
#'   were up to 5% too small, which is closer than the completed data sets for unordered classes and some others.
#' * A filled continuous outcome was good in every kind of table (slopes up to 4% too small, 92% to 98%).
#'
#' Yes/no, ordered, unordered and zero-heavy traits miss the rule we fixed before the run (no kind of table clearly below
#' 95%), and so do counts with lambda 1, whose intervals still held more often than without gaps.
#' The default takes them all the same. A note names filled yes/no, ordered, unordered and zero-heavy traits, not counts.
#'
#' In these tables a regression on a class is not the model that made
#' the data, so the target is not a true effect. In a second test it was: an outcome that depends on a number, a trait of three
#' unordered classes and a yes/no trait, with gaps in all of them, and a regression of just that form (150 or 400 species, or
#' 100 species with three rows each and a mixed model; gaps at random or depending on a complete trait; `m = 40`, 373 to 400
#' tables per setting). The 95% intervals from Rubin's rules held the true slope in 93.9% to 97.3% of tables, and without gaps in
#' 93.8% to 95.8%. Slopes of 0.4 to 0.5 for a class were too close to zero by up to 0.09 with 150 species and 0.06 with 400.
#' Unrelated traits gave slopes near zero (intervals held 0
#' in 89% to 100% of tables). The share of each class among the draws was within 3 percentage points of the true share on average, but
#' up to 8 points off for unordered traits with lambda 0.5 when gaps depended on another trait. For
#' single gaps, a class that came up in all 20 datasets was right in 94% to 98% of cases for yes/no and ordered traits, and in 86% (lambda 0.5) to 96%
#' (lambda 1) for unordered ones.
#'
#' Here `mi$posterior` holds only `cell_interval` (from the mean and the spread of the `m` datasets on the scale of the
#' model, with a t distribution, so it is wide when `m` is small; for zero-heavy counts the 2.5% and 97.5% points of
#' the datasets, which are too narrow with few), with classes `cell_probability` (`row`, `trait`, `class` and
#' `probability`, the share of the `m` datasets with that class), `converged` (of the fit), `sampling` (the check of the draws of the
#' covariances), `pair_counts`, `wall_s` and `params`: single estimates
#' `Sigma_phy` and `Sigma_res` (`K x K` matrices), `lambda`, `mean` and `prior`,
#' not draws. An unordered trait has one row and column for each of its steps, named after the class that the step asks about:
#' that class against all rarer ones. The rarest class has none. As above, no species shows the residual covariance of a pair of
#' traits with 0 in `pair_counts` directly.
#'
#' For draws around the REML fit, `sampling` has `ok`, `TRUE` when the fitted normal distribution had settled or its draws passed their
#' checks, for tables with classes `from` (`"chains"`, or `"normal"` for the fast draws), with `moved`, the share of the steps of the chains that was accepted,
#' and, where exact steps were made (one row per species, and numbers only or at most 100 species), `taken`, the share of them that was accepted. For
#' weighted draws it has `khat`, which says how far the weights can be trusted (the shape of
#' their largest values; smaller is better), `ess`, the number of independent draws that
#' the weighted ones are worth, and `ok`, `TRUE` when `khat` is below a limit of at most 0.7 and `ess` is at least 200
#' and at least twice `m` (for `m` above 500, at least 1,000). With more than 2,000 species and a trait with classes, fewer draws are
#' made and 60, or three times `m`, are enough. When short chains ran in their place, it has `chains`, `rhat` (the largest R-hat of the tree
#' signals, log variances and correlations (each in total and as the parts that the tree
#' does and does not make, not the correlation inside a part) over the kept part of the chains (split and
#' rank-normalised, for centre and spread), `ess`, the smallest number of independent
#' draws which that part is worth (not a number for the `m` datasets, which are taken
#' from the chains a few steps apart), and `ok`, `FALSE` with a warning when `rhat` is 1.1 or
#' more or `ess` is below `m` (below 400 for a larger `m`). Where the normal distribution
#' around the fit was used, `chains` is 0 and `ok` is `NA`, because there is nothing to check.
#'
#' @section Repeated rows and covariates:
#' With one row per species, `covariates` enter the joint model of [impute()]. A numeric covariate with three or
#' more values is one more column of that model, so its link with each trait has a part that follows the tree and
#' a part that does not. A factor, a covariate with two values, and all covariates when the table has many columns
#' for the number of species, go into the mean of every trait, with one slope for each.
#'
#' With several rows per species, all gaps are drawn from a joint model for rows. A
#' row is the sum of the effects of the covariates (within and between species apart), the level
#' of its species (one part follows the tree, another does not), optionally a slope of its species
#' (`species_slopes`) and the effect of its group (`row_group`), and what is left of the row. The traits of one row
#' go together in every part, so a gap is filled given the other traits measured in the same row. For
#' each dataset, all variances, effects and species values are drawn anew.
#'
#' Yes/no, ordered, unordered and zero-heavy count traits are in the same model, without `species_slopes` and
#' `row_group`. A yes/no trait is yes when a latent value is above 0, an ordered class lies between two cut points,
#' an unordered trait with K classes has K - 1 yes/no columns (the steps described in [impute()]), and a zero-heavy count is a
#' yes/no column for "not zero" and the log count. A class that never differs within a species is
#' filled with one value per species, if 20 or more species have two or more measured rows of it. For these tables the variances come from four short chains that start from a normal distribution fitted around the
#' best fit (with expectation propagation for the classes; `profile_precision = "fast"` leaves the chains out) and the latent values from Gibbs sampling, not from the
#' long chains below; if that does not settle, `multi_impute()` stops. The model takes at most 24 columns.
#'
#' The variances and correlations are drawn around their REML fit, as for one row per species: weighted draws
#' for models with few variances, and otherwise independent draws with a few exact steps each. The common slopes of the
#' covariates are drawn in the same steps, so more covariates add little time. Markov chains run only if these fail their checks. If the draws do not settle, `multi_impute()`
#' stops and makes no completed data sets. Without `species_slopes` no common slope is reported.
#'
#' Two rules for the regression that follows:
#' * Fill with at least the terms of the regression. If the regression has species slopes, use
#'   `species_slopes`: data sets filled with one common slope make the slopes look too much alike.
#' * If only the outcome has gaps and the covariates are complete, completed data sets add nothing about the slope to what
#'   the measured rows say. They help when another trait, measured in the same rows, is not in the regression.
#'
#' **If slopes may follow the tree, do not trust the interval of a regression without the tree.** In our simulations with
#' tree slopes, 95% intervals of `lme4::lmer()` held the true common slope in only 33% to 82% of tables, even
#' without any filling. Use the interval in `result$posterior$row_model$slopes`, or a mixed model with tree slopes.
#'
#' How well this works: in simulations with 200 species (2,000 tables per setting) we pooled a mixed model with the tree
#' and the terms of the truth. Its 95% intervals held the true common slope in 96% of tables when all species had the same slope, and in
#' 91% to 98% when slopes differed. The same model on the data without gaps gave 91% to 97%, so little was lost by
#' the filling. The low values came with slopes that follow the tree, where this model takes its variances as known. When slopes differed, the interval in
#' `result$posterior$row_model$slopes` held the true slope in 93% to 99% (it is too wide when slopes do not follow the tree).
#'
#' @section Optional safety floor:
#'   When \code{fit_pigauto()} is called with \code{safety_floor = TRUE}
#'   (opt-in; the default is \code{FALSE}), the 3-way blend
#'   \code{r_BM * BM + r_GNN * GNN + r_MEAN * MEAN} propagates through
#'   prediction-diagnostic draws through \code{predict.pigauto_fit()}.
#'   The posterior sampler uses its own model and does not use this blend.
#'   For \code{draws_method = "mc_dropout"}
#'   the mean term contributes no between-draw variance (it is a
#'   deterministic scalar per column); between-draw variance comes from the
#'   independent baseline perturbations and, when enabled, GNN-dropout terms
#'   only.  For \code{draws_method = "conformal"} the blend centre is the
#'   3-way prediction and conformal scores remain calibrated on the
#'   blended residuals.
#'
#' @seealso [impute()] for point imputation and [multi_impute_analysis()]
#'   for the narrow analysis-aware inferential backend.
#'
#' @examples
#' \donttest{
#' library(pigauto)
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' df <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                 c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(df) <- tree$tip.label
#' df$Mass[seq_len(3L)] <- NA_real_
#' # m = 2 keeps the example short; use more datasets (the default is 50).
#' mi <- multi_impute(df, tree, m = 2L, verbose = FALSE, seed = 1)
#' print(mi)
#' lapply(mi$datasets, head)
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
  .local_threads(threads)

  # Recorded before match.arg() reassigns lambda_mode (used only by
  # draws_method = "posterior" to report ignored fitting arguments).
  supplied_fit_args <- c(if (!missing(gnn)) "gnn",
                         if (!missing(epochs)) "epochs",
                         if (!missing(missing_frac)) "missing_frac",
                         if (!missing(lambda_mode)) "lambda_mode")
  if (!is.null(seed)) withr::local_preserve_seed()

  draws_method <- match.arg(draws_method)
  if (identical(draws_method, "conformal")) {
    .warn_deprecated_once("draws_conformal", "draws_method = \"conformal\" of multi_impute() is deprecated and will be ",
                          "removed in the next version. Its draws are for looking at predictions only. The default draws come from the joint model.")
  }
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
    res <- impute(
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
    )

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
      conformal_lower = pred$conformal_lower,
      conformal_upper = pred$conformal_upper,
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


# ---- Internal: M conformal-width completed datasets from one prediction ----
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
  cat("  Analysis-aware MI:        multi_impute_analysis(...)\n")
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
  cat(sprintf("  M        : %d completed datasets (posterior predictive)\n",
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
      " The older model is deprecated and this choice will be removed in the next version: leave ",
      if (one) "it" else "them", " out, so that both functions use the joint model."), call = NULL)))
  invisible()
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
  if (is.null(reason) && length(ids)) {
    reason <- paste0("each value of ", paste(sprintf("`%s`", ids), collapse = ", "),
                     " belongs to one species only, so it looks like a column of names and not like a trait")
  }
  if (!is.null(reason)) {
    stop("multi_impute() cannot make completed data sets for a regression here, because ",
         reason, ". No diagnostic fallback was used. ",
         "If your regression does not use the columns that are in the way, leave ",
         "them out. To see only how much the predictions vary, set ",
         "draws_method = \"conformal\"; those data sets are not for a regression. ",
         "For one filled table, use impute(). Other routes are in the article ",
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
