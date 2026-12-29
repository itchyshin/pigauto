#' Impute missing phylogenetic traits (convenience wrapper)
#'
#' Fill missing values in a trait table using a phylogenetic tree. Start with
#' \code{impute(traits, tree)}, then call \code{\link{completed_data}} for the
#' completed table. The default is one joint model of all traits together, which
#' follows the tree (see "One joint model for all traits"). Set
#' \code{gnn = TRUE} to add the optional neural network.
#'
#' Use \code{impute()} when you want one filled table: to look up a value, to
#' draw a map or a plot. Use \code{\link{multi_impute}} when the filled traits
#' go into a regression, whether the gaps are in the response, in a predictor
#' or in both.
#'
#' A single completed data set is useful for point prediction, but analysing
#' it as if its imputed values were observed ignores imputation uncertainty and
#' can also change estimates. See \code{\link{multi_impute}} and the
#' multiple-imputation article for downstream workflows and their limitations.
#'
#' With \code{calibrate_probabilities = TRUE}, the validation cells are used
#' to fit the probability calibration slope. Scores on those cells can be
#' optimistic. Use separate holdouts to assess calibration. See
#' \code{\link{fit_pigauto}} for details.
#'
#' @param traits data.frame with species as rownames and trait columns,
#'   or (when \code{species_col} is supplied) a data.frame with a species
#'   column that may have multiple rows per species.
#'   Supported column types: \code{numeric} (continuous), \code{integer}
#'   (count), \code{factor} (binary/categorical), \code{ordered} (ordinal),
#'   \code{character} (factor → binary/categorical), \code{logical} (binary).
#'   See the \strong{Trait type auto-detection} section below.
#' @param tree object of class \code{"phylo"}. It need not be ultrametric: pigauto
#'   uses the tree as a correlation matrix, so every species has the same variance.
#' @param k_eigen integer or \code{"auto"}. Number of spectral node
#'   features used to build the phylogenetic graph. The default \code{"auto"}
#'   scales the dimension to tree size; an integer overrides that choice.
#' @param species_col character. Name of the column in \code{traits} that
#'   identifies species.  When supplied, multiple observations per species
#'   are supported. A column with one row per species works exactly like row
#'   names. Default \code{NULL} uses row names (one row per species).
#'   When species have repeated rows, numeric observation-level SEs are unavailable: prediction
#'   \code{se}, \code{se_latent}, and baseline \code{coverage_95} are
#'   \code{NA} in the older model; binary/categorical uncertainty scores are retained. The
#'   joint model for all traits gives numeric traits an SE for each row (see
#'   the section on that model below).
#'   Conformal prediction bounds remain diagnostic and are not confidence
#'   intervals for downstream coefficients. See \code{\link{multi_impute}}.

#' @param trait_types named character vector overriding the auto-detected
#'   type for specific trait columns, e.g.
#'   \code{c(Survival = "proportion", Parasites = "zi_count")}. Required for
#'   the two types that cannot be inferred from R class (see
#'   \strong{Trait type auto-detection} below). Default \code{NULL} (auto).
#' @param ordinal_levels named list giving the scientific order of ordinal
#'   levels, e.g. \code{list(status = c("LC", "NT", "VU", "EN", "CR"))}.
#'   Each named column is coerced to an ordered factor with exactly those
#'   levels before type detection (so no \code{trait_types} entry is
#'   needed), and \code{$completed} returns it as an ordered factor.
#'   Observed values absent from the declared levels are an error. Same
#'   semantics as the \code{ordinal_levels} argument of
#'   \code{\link{read_traits}}. Default \code{NULL}.
#' @param trait_model character. \code{"joint"}: one model for all traits together, each with
#'   its own tree signal; see \strong{One joint model for all traits}. \code{"older"}: the
#'   model of version 0.13.0. \code{"auto"} (default) is
#'   the joint model, also with \code{gnn = TRUE}. Only the network of version 0.13.0
#'   (\code{network = "legacy"}, see \code{\link{fit_pigauto}}) starts from the older model.
#'   \strong{Deprecated:} asking for the older model. This choice will be removed in
#'   the next version. pigauto warns once in a session when
#'   \code{trait_model = "older"}, or a setting that selects that model, is asked for.
#'   For new work leave them out. pigauto still uses parts of the older model by itself
#'   for traits that the joint model cannot take, and when the joint model cannot be
#'   fitted.
#' @param species_slopes character. Name of one numeric column of \code{covariates}, such as
#'   \code{"year"}. Each species then has its own slope on it, for every trait. The default \code{NULL}
#'   gives all species the same slope. See "Species slopes and a group effect".
#' @param slope_x character. \code{"within"} (default): the species slope acts on the distance of a row
#'   from the mean of its species. \code{"raw"}: it acts on the covariate itself, so species that were
#'   measured at other values of it also differ in level because of their slope.
#' @param row_group character. Name of a column of \code{covariates} that says which rows belong together
#'   across species, such as the study, observer or museum. Each group shifts the values of its rows. The
#'   column is then not used as a covariate. It needs 3 or more groups; with more than a few hundred the fit is very slow.
#' @param multi_proportion_groups named list declaring compositional
#'   (\code{multi_proportion}) traits, e.g.
#'   \code{list(colour = c("black", "blue", "red", "yellow"))}. Each list
#'   element names a group and gives the K trait columns that form a
#'   simplex (rows summing to 1). Encoded via CLR + per-component z-score.
#'   Multi_proportion traits \emph{cannot} be declared through
#'   \code{trait_types}. Use this argument instead. Default \code{NULL}
#'   (no multi_proportion groups). In the joint model for all traits a
#'   composition of K parts is K - 1 log-ratio columns, so its parts and the
#'   other traits inform each other, and the order of the parts does not
#'   matter.
#' @param log_transform logical. Log-transform every continuous trait whose
#'   observed values are all positive
#'   (default \code{TRUE}), then back-transform the imputations. If only a few
#'   zero or negative values (one, or up to 5%) prevent this, a message names
#'   their species. Another message says when a trait with positive values gets
#'   lower limits below zero. Set it to
#'   \code{FALSE} when traits are already on a log scale (for example log body
#'   mass): otherwise they are logged a second time and imputed on a
#'   log(log) scale, which can bias analyses done on the log scale. With a
#'   mix of raw and already-logged traits, log the raw ones yourself and set
#'   \code{FALSE}. In a real-data check (PanTHERIA, 4,027 mammal species, four
#'   already-logged traits, posterior draws), the default shifted
#'   Rubin-pooled regression slopes by up to 3.9 standard errors of the
#'   complete-data slope, in a direction that depended on which values were
#'   missing; with \code{FALSE} the largest shift was 1.8.
#' @param missing_frac numeric. Fraction of observed cells held out for
#'   validation/test evaluation (default \code{0.25}). Must be in
#'   \code{[0, 1)}. \code{0} adds no extra missingness (no val/test
#'   hold-out).
#' @param n_imputations Positive integer giving the number of prediction
#'   diagnostic draws (default \code{1}). With multiple draws, pigauto
#'   perturbs each latent cell independently using its baseline SD.
#'   GNN dropout also varies across runs when \code{gnn = TRUE}. The
#'   \code{pool_method} combines the decoded draws into one completed table.
#'   Where available, inspect the diagnostic draws in
#'   \code{prediction$imputed_datasets}. For several completed datasets,
#'   use \code{\link{multi_impute}} and set \code{m}. Check whether the
#'   chosen method supports your downstream analysis.
#' @param covariates data.frame or matrix of environmental covariates
#'   (fully observed, with no NAs).  Covariates are conditioners: they inform
#'   imputation but are not themselves imputed.  Numeric/integer columns are
#'   z-scored; factor/ordered columns are one-hot encoded automatically.
#'   If a variable has missing values, include it in \code{traits} instead.
#'   With one row per species, put the species names in the row names of
#'   \code{covariates}; rows are then matched by name, and names that match
#'   no species are an error. If you pass \code{species_col}, include that
#'   column in \code{covariates} too, and rows are matched by species, in order
#'   within each species (or by row name, for rows with the same name in both tables,
#'   given as text). If \code{covariates} has only default row numbers and
#'   cannot be matched by \code{species_col}, it must have one row for each row
#'   of \code{traits}, and the rows are paired by
#'   position. A table in another order then gives species the wrong values.
#'   pigauto warns only if the row names show it. If your species are called
#'   \code{"1"}, \code{"2"} and so on, give the row names as text, for example
#'   \code{rownames(covariates) <- as.character(id)}.
#'   A covariate with the same value in every row is not used, and a warning
#'   names it. Every species in the tree needs a covariate row, including
#'   tips that are not in \code{traits}; if the tree has more species, cut it
#'   first with \code{ape::keep.tip()}.
#'   Leave out columns that identify species. A text column becomes one column
#'   per level. With \code{gnn = FALSE} and a numeric trait predicted on its own,
#'   too few measured values for the number of columns means that every species
#'   without a measured value gets the same average, without using the tree. A
#'   warning says so.
#'   The joint model uses covariates for all its traits. With one row per species, a numeric covariate with
#'   three or more values is one more column of the joint model, so its link with each trait has a part that
#'   follows the tree and a part that does not; a factor, a covariate with two values, and all covariates when
#'   the table has many columns for the number of species, go into the mean of every trait. With several rows per
#'   species, each covariate is split into the mean
#'   of the species and the distance of a row from it, each with its own slope for every trait, so the gaps of
#'   one species can get different predictions, also for classes. Classes and zero-heavy counts take at most 24
#'   columns. With \code{gnn = TRUE} and a yes/no, ordered, unordered or zero-heavy trait in such a table, the model under the network
#'   fits a straight line within species for each numeric trait, and classes get one prediction per species from it.
#'   Only the joint model gives numeric standard errors of repeated rows.
#'   For covariates in the older model, see "Older versions of the model". See also the article
#'   \href{https://itchyshin.github.io/pigauto/articles/covariates.html}{Covariates}.
#'   Default \code{NULL} (no covariates).
#' @param epochs integer. Maximum GNN training epochs. The default
#'   \code{NULL} uses 500, or 2000 with \code{network = "legacy"}.
#'   Must be a positive integer.
#' @param verbose logical. Print each step as it starts, and notes about the
#'   fit (default \code{TRUE}). While a long fit runs, the time so far is shown; how much is left is not known.
#' @param seed optional integer. When supplied, makes the stochastic fitting
#'   and prediction steps reproducible; the default \code{NULL} uses the
#'   current RNG stream. An explicit seed preserves the caller's R RNG state. Predictions can vary between seeds; a fixed seed
#'   supports reproducibility, not a measure of predictive uncertainty. With several rows per
#'   species the joint model averages over draws with fixed random numbers of its own, so its
#'   predictions are the same for every seed. With
#'   \code{gnn = TRUE} on a graphics processor, results can still differ a little
#'   between runs, from rounding; \code{options(pigauto.device = "cpu")} avoids that.
#' @param multi_obs_aggregation character. How to aggregate multiple
#'   observations per species before a joint baseline of binary,
#'   categorical and zero-inflated traits. With \code{"hard"} (default), the
#'   share of each class among the rows of a species is used to predict
#'   other species. For the species' own missing rows, that share is pulled
#'   towards the overall share, by an amount learned from how often rows of
#'   one species agree. If no species has two measured rows, this cannot be
#'   learned and a middle value is used. \code{"soft"} also uses the shares, but keeps the
#'   probabilities between about 0.21 and 0.79. Passed to
#'   \code{\link{fit_baseline}}. With \code{gnn = FALSE}, the joint model for rows uses every row and not
#'   these shares; \code{impute()} uses them with \code{gnn = TRUE} and in the older model.
#'   With several rows per species, \code{"soft"} selects the older model,
#'   which is deprecated (see \code{trait_model}).
#' @param lambda_mode character. Pagel-lambda mode for continuous-family
#'   baseline columns (continuous, count, proportion, and zi_count magnitude).
#'   \code{"estimate"} (default) estimates each eligible column's lambda
#'   within its selected joint or per-column fit. \code{"fixed_1"} uses
#'   lambda = 1. \code{"cv"} and \code{"bayes"} use alternative per-column
#'   estimators and cannot use the joint numeric route. Discrete-liability
#'   lambda is controlled separately by \code{discrete_lambda}. Exact joint
#'   prediction and optional cross-trait cell refinement also use a shared
#'   \code{lambda_block} for cross-trait computations, without replacing
#'   continuous-family column-specific lambdas. A covariate-aware per-column
#'   BM fit accepts \code{"estimate"} or fixed lambda; unsupported
#'   \code{"cv"}/\code{"bayes"} requests warn and use lambda = 1. See
#'   \code{\link{fit_baseline}} for route details and fixed-lambda controls.
#'   A value other than the default selects the older model, which is
#'   deprecated (see \code{trait_model}).
#' @param joint_solver character. Solver for the joint MVN,
#'   threshold-joint, and categorical one-vs-rest baselines.
#'   \code{"inhouse"} (default) uses pigauto's joint solver.
#'   \code{"rphylopars"} delegates to \code{Rphylopars::phylopars()},
#'   using its lambda model under \code{lambda_mode = "estimate"}, with
#'   automatic fallback to \code{"inhouse"} on failure or implausible
#'   output. This does not affect routes outside these joint fits.
#'   \code{"cv"}/\code{"bayes"} lambda modes instead use per-column
#'   numeric fits. See \code{\link{fit_baseline}} for dispatch and fallbacks.
#'   A value other than the default selects the older model, which is
#'   deprecated (see \code{trait_model}).
#' @param predict_method character. A setting of the older model
#'   (\code{trait_model = "older"}); in the joint model \code{"auto"} and \code{"exact"}
#'   mean the same, and \code{"per_column"} selects the older model. Prediction route for the in-house joint
#'   solver, passed to \code{\link{fit_baseline}}. \code{"auto"} (default)
#'   fits the baseline with both the \code{"exact"} and
#'   \code{"per_column"} routes and picks, per trait, whichever has the
#'   lower loss on that trait's validation cells (mean squared error on the
#'   z-scored latent scale for continuous/count/proportion/ordinal/zi_count
#'   magnitude; mean log-loss for binary/zi_count gate; mean multinomial
#'   log-loss for categorical), falling back to \code{"exact"} on a tie or
#'   when fewer than 5 validation cells belong to that trait. With no
#'   validation split, exact prediction is requested but route-specific
#'   per-column fallbacks remain possible. \code{"exact"} uses the
#'   full cross-trait conditional
#'   mean and variance of \code{vec(L) ~ MVN(0, Sigma \%x\% R(lambda_block))}
#'   (Hadfield & Nakagawa, 2010 sparse precision form), each column
#'   centred at a mean that is estimated together with those of the other
#'   traits. When the gaps in one trait depend on another trait and the
#'   tree signal is weak, \code{"exact"} gives less shifted fills than
#'   \code{"auto"}, which compares the two routes only on measured
#'   cells. In simulations of this kind the default fills were on average 0.09
#'   standard deviations too low with 300 species and 0.30 with 100. See the
#'   article \href{https://itchyshin.github.io/pigauto/articles/check-accuracy.html}{Check
#'   your own predictions}, and the joint model below. Discrete
#'   liability columns share \code{lambda_block} under this route (see
#'   \code{lambda_mode} above). Falls back to \code{"per_column"} above
#'   roughly 20000 unknown cells (roughly 4000 species at 5 traits), on a
#'   singular/unusable Sigma, or when fewer than 2 joint columns or no
#'   Henderson sparse precision are available; prints a one-time
#'   \code{message()} per R session when \code{predict_method} was left at
#'   its default, or a \code{warning()} every time when \code{"exact"} was
#'   requested explicitly. \code{"per_column"} retains the original
#'   per-column conditional prediction route (no cross-trait borrowing in
#'   the prediction step). None of the three options change covariance
#'   estimation or the \code{"rphylopars"} solver. The route actually used
#'   is recorded in \code{fit$model_config$predict_method_used}
#'   (\code{"exact"}, \code{"per_column"}, or \code{"auto"}) and, per
#'   trait, in \code{fit$model_config$predict_method_by_trait}. Under
#'   \code{"auto"} with real validation cells, \code{fit$model_config
#'   $route_val_n} / \code{$score_val_n} record, per trait, how many of
#'   its validation cells chose the route versus were reserved for gate
#'   calibration and conformal scoring (see \code{\link{fit_baseline}}'s
#'   \code{predict_method} docs). Because \code{"per_column"} predicts each
#'   trait independently, species with identical phylogenetic relationships
#'   to the observed species can receive identical predictions for that trait,
#'   even when another observed trait differs. The \code{"exact"} route uses
#'   cross-trait conditional information when available, but does not guarantee
#'   distinct predictions or better accuracy. Since \code{"auto"} can select
#'   \code{"per_column"} from held-out loss, inspect
#'   \code{fit$model_config$predict_method_by_trait} when this distinction
#'   matters.
#'   \code{"per_column"} selects the older model, which is deprecated
#'   (see \code{trait_model}).
#' @param joint_refine_iter integer, default \code{0L}. Maximum passes of
#'   optional cross-trait refinement of joint-baseline cell imputations
#'   using the estimated covariance matrix. \code{0L} disables this
#'   refinement. The covariance step must shrink each iteration; otherwise
#'   the last accepted iterate is restored.
#'   This has no effect on traits predicted by the \code{"exact"} route,
#'   which returns the analytic conditional directly. Under
#'   \code{predict_method = "auto"}, it can therefore affect only traits
#'   routed to \code{"per_column"}. Evaluate this opt-in setting on held-out
#'   cells from the intended data.
#'   A value other than the default selects the older model, which is
#'   deprecated (see \code{trait_model}).
#' @param em_iterations integer. Maximum passes through each liability-prior
#'   refinement loop for binary, ordinal, and one-vs-rest categorical
#'   baselines. Default \code{0L} disables iterative refinement and uses a
#'   single-pass baseline. \code{1L} also permits only the initial pass;
#'   \code{2L} permits at most one feedback pass. The classes do not say how
#'   large the liability variance is, so every pass keeps it at 1. Later
#'   passes therefore repeat the first one, except for binary and ordinal
#'   traits with \code{em_offdiag = TRUE}. A categorical pass may require
#'   K one-vs-rest fits; \code{predict_method = "auto"} may fit two route
#'   candidates. Continuous-only joint MVN fits are unaffected.
#'   Passed to \code{\link{fit_baseline}}.
#'   A value other than the default selects the older model, which is
#'   deprecated (see \code{trait_model}).
#' @param em_tol numeric. Relative-Frobenius convergence tolerance for
#'   liability-prior refinement (default \code{1e-3}). The binary/ordinal
#'   threshold-joint loop compares the variance diagonal by default, or the
#'   full covariance matrix when \code{em_offdiag = TRUE}. Categorical
#'   one-vs-rest refinement compares the vector of class variances.
#'   Passed to \code{\link{fit_baseline}}.
#' @param em_offdiag logical. When \code{TRUE} and
#'   \code{em_iterations >= 2L}, binary/ordinal liability priors use
#'   conditional-MVN means and SDs based on the other traits and the full
#'   covariance matrix from the preceding pass. If that matrix becomes
#'   singular (some traits are copies of others), a warning is given and the last good pass is used. In 60
#'   simulated data sets this option did not improve ordinal classes and
#'   made binary probabilities worse (Brier score higher by about 0.03).
#'   It does not change categorical one-vs-rest refinement.
#'   Passed to \code{\link{fit_baseline}}.
#' @param pool_method character. How to pool stochastic prediction-diagnostic
#'   draws (\code{n_imputations > 1}) for count, proportion, and zi_count
#'   magnitude traits: \code{"median"} (default) takes the per-cell
#'   median of the \code{M} decoded draws. This is robust to dropout-noisy
#'   latents amplified by \code{expm1()} / \code{plogis()} decoders.
#'   \code{"mean"} takes the arithmetic mean.
#'   \code{"mode"} is intended for ordinal
#'   traits: per-cell majority vote across the \code{M} draws,
#'   avoiding the integer-mean-round bias toward middle classes.  For
#'   continuous-family traits, \code{"mode"} falls back to
#'   \code{"median"}.  Binary / categorical / multi_proportion traits
#'   always pool by probability average; unaffected by this argument.  See
#'   \href{https://github.com/itchyshin/pigauto/issues/40}{issue #40}.
#' @param safety_floor logical. Default \code{FALSE}. When \code{TRUE},
#'   the trait average (the mean, or the class frequencies) can take part in
#'   the fill. The weights of the baseline and the GNN are chosen as with
#'   \code{FALSE}. The average then gets weight only if its mean loss on the
#'   validation cells is smaller than that of the model; see the section
#'   "Safety floor" in \code{\link{impute}}. An additive fixed-effect term
#'   remains when present, so the average is not always a pure grand mean;
#'   \code{multi_proportion} groups are excluded. This is a validation-set
#'   safeguard, not a guarantee for future data. With \code{FALSE},
#'   calibration uses the baseline/GNN line with \code{r_cal_mean = 0}.
#' @param phylo_signal_gate,phylo_signal_threshold,phylo_signal_method Pass-through to
#'   [fit_pigauto()]. \code{phylo_signal_gate = FALSE} by default; enable it
#'   to apply the documented training-data signal override after calibration.
#'   Assess the selected setting on held-out data.
#' @param discrete_lambda character, \code{"estimate"} (default) or
#'   \code{"fixed_1"}. Controls lambda for binary, ordinal, and zi_count gate
#'   liabilities in threshold-joint fits and for each categorical one-vs-rest
#'   fit. Exact joint predictions share \code{lambda_block}; categorical
#'   class-fit lambdas are not reported in \code{$lambda_per_trait}. See
#'   \code{\link{fit_baseline}} for route-specific behavior and the evaluated
#'   benefits and costs. Stored in the fitted model configuration.
#'   With a yes/no, class (ordered or not) or zero-inflated count trait, \code{"fixed_1"} selects
#'   the older model, which is deprecated (see \code{trait_model}).
#' @param gnn logical. When \code{TRUE}, trains the
#'   neural network correction (see \code{\link{fit_pigauto}}). When
#'   \code{FALSE} (default), no GNN is constructed or trained -- \code{impute()} makes
#'   no torch/GPU calls, and the fit is the phylogenetic baseline alone
#'   (optionally re-weighted against a grand-mean floor when
#'   \code{safety_floor = TRUE}). With the defaults
#'   (\code{safety_floor = FALSE, phylo_signal_gate = FALSE}) this is the pure
#'   traditional-stats arm. Production predictions
#'   (\code{result$completed}, \code{result$prediction}) use a full-data
#'   baseline fitted using all observed cells (\code{baseline_full}, with
#'   no validation/test hold-out);
#'   \code{result$evaluation} and every other scorer keep using the
#'   held-out \code{baseline}, so evaluation never leaks test cells.
#'   The joint model, the default, uses \code{covariates} for all its traits, and
#'   the network reads them too. With \code{network = "legacy"} they enter the
#'   network and its additive fixed-effect term. For covariates in the older
#'   model, see "Older versions of the model". Without a
#'   validation split (\code{missing_frac = 0}) the fit carries no conformal
#'   scores. The network can still contribute; the interval of a trait that it helps to fill then comes
#'   from the training values that each network left out.
#'   In the reported simulated and real-data comparison at the evaluated
#'   baseline settings, the network of version 0.13.0 did not lower the error and took
#'   20 to 90 times longer to fit (see the
#'   \href{https://itchyshin.github.io/pigauto/news/index.html}{changelog}
#'   for that study). These results do not establish performance on new data.
#' @param gnn_fits positive integer. With \code{gnn = TRUE}, how many networks to
#'   train and average. Default \code{1L}. Predictions with a network can depend
#'   clearly on \code{seed}. An average of 3 networks depends on it a little less
#'   and takes about 3 times as long; most of the difference between seeds comes
#'   from the held-out cells, which the networks share. See \strong{Averaging several networks} in
#'   \code{\link{fit_pigauto}}.
#' @param clamp_outliers logical. When \code{TRUE}, cap back-transformed
#'   predictions for log-transformed continuous, count, and zi_count
#'   magnitude traits at \code{tm$obs_max * clamp_factor}, where
#'   \code{tm$obs_max} is the observed maximum on the original scale,
#'   recorded during preprocessing. This optional cap limits extrapolation
#'   after \code{exp()} or \code{expm1()}; it is not an uncertainty bound,
#'   and a capped fill can lie below its 95% interval.
#'   Default \code{FALSE} leaves these predictions uncapped.
#' @param clamp_factor numeric scalar (>= 1). User-selected multiplier
#'   of the observed maximum for the upper cap when clamping is enabled.
#'   Default \code{5}. Ignored when \code{clamp_outliers = FALSE}.
#' @param match_observed character, one of \code{c("none", "pmm")}.
#'   Pass-through to
#'   \code{\link{predict.pigauto_fit}}.  When \code{"pmm"}, uses
#'   Predictive Mean Matching for log-transformed continuous, count,
#'   zi_count magnitude, and proportion traits: imputed values are
#'   drawn from the observed value pool, never extrapolated. With
#'   \code{n_imputations > 1}, the completed value is the draw nearest to
#'   the pooled value, so it is an observed value too.
#'
#'   \strong{When to use:} PMM is a niche feature.  pigauto already
#'   provides 95% intervals (a matched fill can lie outside its own)
#'   and stochastic prediction draws for diagnostics. PMM is only
#'   worth enabling for: (a) methodological
#'   comparison against mice, or (b) workflows that specifically
#'   require imputed values to come from the observed data pool.
#'   For tail safety, prefer \code{clamp_outliers = TRUE}. PMM failed the
#'   downstream fixed-effect redesign pilot and is unsupported for inference;
#'   see \code{multi_impute_analysis()} for the analysis-aware backend.
#'
#'   Default \code{"none"} leaves predictions unmatched.
#' @param pmm_K integer (>= 1).  Donor pool size for PMM.  Default
#'   \code{5L} (mice convention).  Ignored when
#'   \code{match_observed = "none"}.
#' @param conformal_split_val logical. Default \code{FALSE}. When
#'   \code{TRUE}, the validation cells are split 50/50 per trait into a
#'   gate-calibration half and a conformal-scoring half, so the conformal
#'   quantile is not post-selected on the same cells the gate was tuned
#'   on. Costs interval width at small validation sizes; see
#'   \code{\link{fit_pigauto}} for details. Previously reachable only via
#'   \code{...}; exposed here for discoverability.
#'   With \code{TRUE}, each trait also gets one width for all its gaps, not an
#'   interval for each gap (see \code{\link{fit_pigauto}}).
#' @param ... additional arguments passed to \code{\link{fit_pigauto}}.
#' @param threads The most threads the call asks for in this R process: a
#'   single whole number of 1 or more, or `NULL` (default). It limits R's matrix
#'   library, OpenMP and 'torch' for the length of the call, and the old values
#'   are put back afterwards, also after an error. It is for the whole call, not
#'   for each trait, tree or imputation. pigauto starts no workers itself.
#'
#'   With `NULL`, pigauto uses `options(pigauto.threads = )` if you set it.
#'   Otherwise it uses at most 2 threads, and never more than this R process may
#'   use or than the session is already set to. A number above what the process
#'   may use is lowered, with a warning. If that limit is detected wrongly, set
#'   `options(pigauto.max_threads = )`. The limit that R's package checks set
#'   still applies. A forked R process always uses 1 thread.
#'
#'   More threads are often not faster (for the draws of [multi_impute()], see
#'   its help). Without the neural network, results do
#'   not depend on the number of threads, apart from rounding. With the
#'   network, a result repeats only with the same `seed` and the same number of
#'   threads. When you run several R processes at once, the cores used are the
#'   number of processes times `threads`.
#'
#'   This is a request to the libraries, not a hard limit of the operating
#'   system. It has been tested only with OpenBLAS built with OpenMP on Linux.
#'   Apple's matrix library (Accelerate) knows only one thread or many, so there
#'   only `threads = 1` limits it. On a Mac, torch takes a number only once in a
#'   session, so pigauto leaves torch's own number alone there.
#'   Some functions without this argument, such as [build_phylo_graph()] and
#'   [evaluate()], follow the same default and option. [with_imputations()] and
#'   [pool_mi()] limit threads only if the option is set.
#' @return An object of class \code{"pigauto_result"} with components:
#'   \describe{
#'     \item{completed}{The input \code{traits} data.frame. Observed values
#'       are preserved. Missing cells are filled when the input row is
#'       included in the fit and a prediction is available; other missing
#'       cells remain \code{NA}. A column stored as integers is read as a
#'       count, and its filled values are whole numbers. If you declare it
#'       continuous (or a proportion), its filled values keep their decimals
#'       and the column is returned as a numeric one.
#'       In a partly observed
#'       \code{multi_proportion} row, the missing components share what the
#'       observed ones leave (1 minus their sum), in the proportions the
#'       model predicts, so the completed row sums to 1. If the observed
#'       components already sum to 1 or slightly more (up to the 1 percent
#'       tolerance), the missing ones are 0. Measured values are never
#'       changed, so such a row keeps its sum (up to 1.01).}
#'     \item{imputed_mask}{Logical matrix in original input row order, with
#'       one column per input trait. The \code{species_col} column, when
#'       supplied, is excluded. \code{TRUE} marks an originally missing
#'       target in a row matched to the fitted data; a marked cell can remain
#'       \code{NA} if no prediction is available. Observed cells and rows
#'       outside the fitted tree are \code{FALSE}.}
#'     \item{prediction}{A \code{pigauto_pred} object from
#'       \code{\link{predict.pigauto_fit}} containing raw model
#'       predictions for every cell (observed + missing), per-cell
#'       uncertainty (\code{$se} -- see \code{\link{predict.pigauto_fit}}'s
#'       "What \code{$se} means per trait type" section; it is
#'       \strong{not} uniformly a standard error), class probabilities, and
#'       95% intervals (\code{$interval_lower} and \code{$interval_upper}; the
#'       \code{conformal_*} names hold the same numbers). By default each gap
#'       has its own interval width. \code{$interval_method} names the traits
#'       that have one width for all gaps (\code{"conformal"}). For
#'       \code{"zi_count"} traits the interval is for the count when it is not zero.
#'       The rows of \code{prediction} are in the order of the tree, not of \code{traits}, so do not
#'       combine them with your table or with \code{imputed_mask} by row
#'       position. With species names as the row names of \code{traits}, find the
#'       rows with
#'       \code{i <- match(rownames(traits), rownames(result$prediction$imputed))}
#'       and use \code{result$prediction$imputed[i, ]} (the same works for
#'       \code{$se}, \code{$conformal_lower} and \code{$conformal_upper}). A
#'       species that is not in the tree gets \code{NA}.
#'       With \code{species_col}, which also works with one row per species, use
#'       \code{result$prediction$imputed[match(seq_len(nrow(traits)), result$data$input_row_order), ]}.}
#'     \item{fit}{The trained \code{pigauto_fit} object.}
#'     \item{baseline}{The phylogenetic baseline.}
#'     \item{data}{The preprocessed \code{pigauto_data} object.}
#'     \item{splits}{The val/test splits (or \code{NULL} if
#'       \code{missing_frac = 0}).}
#'     \item{evaluation}{Evaluation metrics for the validation and test cells,
#'       one row per trait and split (or \code{NULL}). Use the rows with
#'       \code{split == "test"} to judge accuracy: the validation cells were
#'       also used to choose and calibrate the predictions.}
#'     \item{check}{A short summary of the input checks (see \code{\link{check_pigauto}}).}
#'     \item{row_model}{Only with \code{species_slopes} or \code{row_group}: slopes and variances; see
#'       "Species slopes and a group effect".}
#'   }
#' @section Species slopes and a group effect:
#'   Two parts can be added to the joint model for tables with several rows per species. Both are
#'   off by default, and only for numeric traits, without the network.
#'
#'   \code{species_slopes = "year"} gives each species its own slope on year. Slopes are treated like
#'   one more trait of the species: one part follows the tree, another part does not, and slopes can go
#'   together with the levels and with the slopes of other traits. A species with few rows borrows from
#'   its relatives and from all others. \code{result$row_model} holds the results:
#'   \code{slopes} (one row per trait: the common slope with a 95 percent interval, the variance of the
#'   species slopes, its two parts, and the correlation of slope and level) and \code{by_species} (the
#'   slope of each species with its standard error, which includes the uncertainty of the variances). They are in the units of your data, on the log
#'   scale for a trait that pigauto logs (`log(1 + x)` for counts), and on the logit scale for a proportion. The common slope is within species: differences between species means
#'   have an effect of their own. Its interval comes from draws of all variances. When slopes follow the tree, it is the
#'   slope at the root of the tree, not the mean of the species in the table, so the interval can be wide.
#'
#'   The covariate must be complete, and it must vary within at least 10 species for every trait. With less, or when
#'   nearly every species has two rows at the same distance, pigauto uses the common slope and says so.
#'   With fewer than 50 such species the variance of the slopes is rough.
#'
#'   \code{row_group = "source"} adds a random effect of the group, one per trait. Its variances are in
#'   \code{result$row_model$groups}.
#'
#'   Several species slopes, slopes for classes, and a covariate with gaps are not supported. The number of
#'   variances grows with the square of the number of traits, so use few traits (up to about 4).
#'
#' @section Tables that multi_impute() does not take:
#' \code{impute()} fills some tables for which \code{\link{multi_impute}} makes no
#' completed data sets: those with a trait that has fewer than 3 measured values (filled
#' by the older model, one trait at a time). A message says so.
#'
#' @section Trait type auto-detection:
#' pigauto infers each trait's type from its R class, so no \code{trait_types}
#' argument is needed for most data:
#' The defaults are:
#' \itemize{
#'   \item \code{numeric}: continuous (automatically log-transformed when all
#'     observed values are positive)
#'   \item \code{integer}: count, except that columns with any negative
#'     observed value are detected as continuous
#'   \item \code{factor} with two levels: binary
#'   \item unordered \code{factor} with more than two levels: categorical
#'   \item ordered \code{factor} with two levels: binary; ordered factors
#'     with other numbers of levels: ordinal
#'   \item \code{character}: converted to a factor, then treated as binary or
#'     categorical according to its number of levels
#'   \item \code{logical}: binary
#' }
#' Two types cannot be inferred from class alone and \emph{must} be declared
#' via \code{trait_types}:
#' \describe{
#'   \item{\code{"proportion"}}{A \code{numeric} bounded 0–1, e.g. survival
#'     rate: \code{trait_types = c(Survival = "proportion")}.}
#'   \item{\code{"zi_count"}}{An \code{integer} with excess zeros, e.g.
#'     parasite count: \code{trait_types = c(Parasites = "zi_count")}. A filled value
#'     is 0 when zero is more likely than not. Otherwise it is the probability of
#'     not zero times the back-transformed centre of the size, rounded, and at
#'     least 1. So filled counts are often lower than the mean of the draws.
#'     In contrast, \code{pooled_point} of \code{\link{multi_impute}} is the median
#'     of its draws. The 95% interval is for the count when it is not zero, so a
#'     filled 0 can lie below it.}
#' }
#' Use a named \code{trait_types} override when the inferred type does not
#' match the measurement. This is an explicit parameter, not a \code{...}
#' pass-through.
#'
#' @section Traits vs covariates:
#' The distinction is \strong{functional, not ontological}: a trait is something
#' you want to impute (NA values allowed in \code{traits}); a covariate is
#' something you use to sharpen imputation accuracy (must be fully observed,
#' passed via \code{covariates}).  The same variable can be either depending on
#' the scientific question.
#'
#' Examples:
#' \itemize{
#'   \item \strong{IUCN status with Data Deficient species} → put it in
#'     \code{traits} as \code{ordered(c("LC","NT","VU","EN","CR"))} so
#'     pigauto predicts the unknown categories.
#'   \item \strong{IUCN status fully known for all species} → pass as a
#'     covariate to inform imputation of other traits (e.g. body mass,
#'     range size).
#'   \item \strong{Realm / biome (factor)} → pass as a covariate; pigauto
#'     one-hot encodes factor columns automatically.
#' }
#'
#' Variables that belong in \code{traits}: anything with missing values you
#' care about predicting.  Variables that belong in \code{covariates}: fully
#' observed, exogenous to the trait space (geography, climate, habitat,
#' experimental treatment).
#'
#' @section One joint model for all traits:
#'   By default one model fills all traits together. Each trait has a part
#'   that follows the tree and a part that does not, and both parts can be
#'   correlated between traits. Each trait has its own tree signal (lambda).
#'   Numeric traits are used as they are; a class or a count of zero is treated
#'   as a cut of an unseen numeric trait. The model is fitted by restricted maximum
#'   likelihood with weak priors (penalised REML). The priors keep tree signals and correlations away from
#'   extreme values, and with few species they pull the correlations a little; one numeric trait without
#'   covariates has none, unless the tree is a star. See
#'   \href{https://itchyshin.github.io/pigauto/articles/how-it-works.html#weak-priors}{why a REML fit has weak priors}.
#'   One fit gives the filled values and their standard errors, and each gap has its own standard error.
#'
#'   The filled values are centred on the truth when gaps depend on another
#'   trait, but only if four things hold.
#'   \itemize{
#'     \item That other trait is measured where the gap is. In simulated tables
#'       where the trait behind the gaps had 35 percent gaps itself, the filled values
#'       were still 0.17 to 0.20 SD too close to the average, however many species.
#'     \item The gaps do not depend on the missing value itself. No method can
#'       see that in the measured data.
#'     \item The relation between the traits is a straight line (on the log scale for
#'       a logged trait). \code{impute()} warns when a trait with gaps is curved in another.
#'     \item All groups of species vary at about the same rate. In simulated tables with
#'       one clade twice as variable as the rest, the 95 percent intervals held 75
#'       percent of the hidden values in that clade and 98 percent elsewhere. When a whole group
#'       of relatives has no measured value, nothing in the data can show its
#'       rate, and a message names the trait.
#'   }
#'
#'   Three more limits of the intervals:
#'   \itemize{
#'     \item Small tables. In simulated tables of two traits with scattered gaps, the
#'       intervals held 84 percent of the hidden values with 6 species, 90 percent
#'       with 12, 92 percent with 20, 94 percent with 40 and 95 percent with 60.
#'     \item Trees with tips at different depths (e.g., with fossils). The model gives every
#'       species the same variance. In simulated tables where the variance grew with
#'       depth and whole clades were missing, the intervals held 81 to 89 percent for the deepest species.
#'     \item Proportions of exactly 0 or 1. In simulated tables the intervals held 93 percent of
#'       all hidden proportions, but only 31 percent of the zeros and 17 percent of the ones.
#'   }
#'
#'   \code{trait_model = "older"} gives the model of version 0.13.0, for example to
#'   repeat old results. Asking for it is deprecated (see \code{trait_model}). With \code{interval_method = "conformal"} as
#'   well, the intervals are also those of 0.13.0. The option \code{pigauto.mar_shift} switched
#'   the joint model on in development versions: \code{TRUE} is no longer needed, and
#'   \code{FALSE} still selects the older model, which is deprecated.
#'
#'   More about the joint model:
#'   \itemize{
#'     \item There is no choice between routes: \code{predict_method = "auto"}
#'       and \code{"exact"} mean the same.
#'     \item Some settings exist only in the older model:
#'       \code{predict_method = "per_column"}, \code{discrete_lambda = "fixed_1"},
#'       and \code{lambda_mode}, \code{em_iterations}, \code{joint_solver},
#'       \code{joint_refine_iter} and \code{multi_obs_aggregation} with a value
#'       other than the default. If you set one of them, pigauto uses the older
#'       model with that setting, and says so.
#'     \item A categorical trait with K classes takes K - 1 columns of the model, as in the
#'       multinomial models of Hadfield and Nakagawa (2010). The columns are yes/no steps, from the
#'       commonest class to the rarest: the first class or not; if not, the second or not; and
#'       so on. So every species has exactly one class, and the probabilities add up to 1. In
#'       tests with the classes in another order, the probability of a class
#'       moved by 0.03 to 0.05 on average, and the fills were about as accurate.
#'     \item Covariates are used for all traits in the model. With several rows per
#'       species, a covariate that varies within species also moves the
#'       predictions of single rows. This needs no GNN.
#'     \item With several rows per species, numeric traits get an SE for each row with
#'     \code{gnn = FALSE}, and with \code{gnn = TRUE} if the network gives the trait no weight. It covers the uncertainty of the species value
#'       and the spread of rows within a species, given the other traits measured
#'       in that row. For a measured cell it is the SE of a further row of the species
#'       with the same covariates, of which no other trait is known.
#'       When a trait is the same in all rows of each species, the joint model gives a gap the value
#'       measured in another row of that species, with an SE of practically zero.
#'       In the older model a trait has \code{NA} when it is the same in all rows of a species, and
#'       when too few species have two or more rows: its rows minus its species,
#'       and minus the covariate effects estimated within species,
#'       must be at least 10, and at least 5 times the number of numeric traits.
#'       The same count for the rows that it shares with another trait must reach
#'       5 times the number of numeric traits, directly or through a third trait that
#'       shares enough rows with both; the smaller of its two counts is then used. That
#'       relies on the model, as few or no rows show the two together. Two traits with
#'       fewer than 10 and no such link do not predict each other within a row. The spread within
#'       species is taken to be the same in all species.
#'     \item With several rows per species and a yes/no, ordered, unordered or
#'       zero-heavy trait, a fill is the mean over 500 draws of the covariances from
#'       a normal distribution around the best fit (as `profile_precision = "fast"`
#'       does in [multi_impute()]). In 12 simulated tables of 60 or 200 species, more accurate draws moved a number
#'       by 0.03 of its standard error and a class probability by 0.01 on average.
#'       With one row per species no draws are made: the fill comes from the best fit.
#'     \item On the latent scale an ordered trait gets its expected class, which
#'       can lie between two classes. The filled class is the median one, which is
#'       on average the fewest classes from the truth.
#'     \item A composition of K parts enters as K - 1 columns of log-ratios (the
#'       centred log-ratios on orthonormal axes, the principal axes of the
#'       measured rows). The standard error of each part (\code{se_latent}, on
#'       the centred log-ratio scale) comes from the errors of those columns.
#'       Zeros are replaced by 1e-6 before the logarithm, which puts them far
#'       from other values; merge rare parts if many are zero. There are no 95
#'       percent intervals for the parts; \code{multi_impute()} gives them.
#'     \item A trait with one class only, a trait with too few measured values
#'       and a composition with fewer than 3 complete rows are not in the model.
#'       The older model fills them one at a time
#'       (the strength of their tree signal can still come from several traits),
#'       and a message names them. A warning says when the model could not be
#'       fitted, or did not converge.
#'     \item For the same \code{seed}, other cells are held out for the scores,
#'       because they no longer depend on the order of species, tree tips and
#'       columns. With several rows per species, a row is known by its species and
#'       its place among the rows of that species, so another order of the rows
#'       within a species still changes the held-out cells.
#'       Do not compare the scores of one run with each model. The held-out
#'       cells also decide the route of each trait in the older model, so a
#'       setting that selects that model need not give the fills of 0.13.0.
#'       Only \code{trait_model = "older"} does.
#'     \item The standard errors of numeric fills, and so the 95 percent
#'       intervals, are checked against the data. Some
#'       measured cells are hidden the way the gaps are and predicted. Where
#'       their errors are larger than the model says, the standard errors of the
#'       gaps are widened. They are never made smaller than the model says, and
#'       the filled values do not change. With several rows per species, this
#'       check is for species without any measured row of the trait; the
#'       standard error of a gap in a species with measured rows is that of the
#'       model. The intervals can still be too
#'       narrow: 95 percent intervals held 91 to 92.5 percent of the hidden values in
#'       tables of 300 to 1,000 species where the gaps depended steeply on a
#'       trait or the traits had curved relations, and less for some single
#'       traits. Gaps in whole groups of species are the hardest case.
#'     \item With one row per species, \code{\link{multi_impute}} does not widen
#'       its draws in this way. When the errors are uneven across species (larger
#'       in the part of the table where the gaps are, say), the standard error of
#'       a gap here and that from \code{multi_impute()} can differ about 1.3 to 4
#'       times. Wider draws would add noise to the filled values and pull pooled
#'       slopes towards zero.
#'     \item A trait with very few measured values says little about its links
#'       with other traits. They are then pulled to zero and the gaps get
#'       values near the mean of the trait. In simulated tables with 5 to 15
#'       values among 60 species its errors were 0 to 5 percent larger than those of the
#'       older model, and 1.96 SE held 82 to 94 percent of the hidden values (83 to
#'       97 percent in the older model).
#'     \item \code{\link{multi_impute}} draws from this model by default (with or without \code{covariates}),
#'       and for several rows per species from the joint model for rows. These draws may be pooled. Its help
#'       says what we found for each trait type.
#'   }
#'
#' @section Safety floor:
#'   With \code{safety_floor = TRUE}, the trait average can take part in the
#'   fill. The weights of the baseline and the GNN are first chosen as with
#'   \code{safety_floor = FALSE}. This fill is then compared with the average
#'   on the validation cells: by the Brier score for binary and categorical
#'   traits, by the squared error of \code{log1p(expected_counts)} for
#'   zero-inflated counts, and by the squared error on the latent scale for
#'   other traits. If the model has the smaller mean loss, or both are equal,
#'   the fill does not change. For binary and categorical traits the advantage
#'   of the average must also be larger than its standard error. Otherwise the
#'   average gets the weight (in steps of 0.05) that has the smallest loss on
#'   these cells, with a penalty that keeps the fill closer to the model when
#'   there are few cells.
#'   An additive fixed-effect term is retained when present, so the average
#'   is not always a pure grand mean; \code{multi_proportion} groups are
#'   excluded. The comparison uses few cells, so it can be wrong for other
#'   cells. Large losses are possible when the gaps depend on a trait: in 3 of
#'   40 simulated tables with 100 species a class trait lost 40 to 59
#'   percentage points of accuracy. Conformal intervals also hold fewer of the
#'   hidden values where the average gets weight. The fit object stores:
#'   \code{r_cal_bm}, \code{r_cal_gnn}, \code{r_cal_mean} (each a named
#'   numeric of length \code{p_latent}), and
#'   \code{mean_baseline_per_col}.
#'
#'   Up to version 0.13.0 the average was chosen by a three-way search that
#'   counted right and wrong classes and gave ties to the average.
#'   \code{options(pigauto.safety_floor_rule = "old")} brings that rule back.
#'
#'   With the default \code{safety_floor = FALSE}, calibration uses no
#'   mean term: \code{r_cal_mean = 0} and
#'   \code{r_cal_bm = 1 - r_cal_gnn}.
#'
#' @section Older versions of the model:
#' This section is only about the older model (\code{trait_model = "older"}), which is deprecated.
#' For new work leave that argument out: the joint model uses the covariates for all its traits.
#'
#' In the older model covariate use depends on the
#' selected route: a covariate-aware per-column BM path may use them. Joint MVN and threshold-joint baselines
#' omit them and emit a separate baseline warning. One-versus-rest categorical
#' baselines also omit them but do not trigger the separate baseline warning
#' themselves. In a mixed fit, another selected joint route can still trigger
#' it. With \code{gnn = TRUE}, the network reads the covariates too (the older network,
#' \code{network = "legacy"}, also has an additive linear component for them). With \code{gnn = FALSE},
#' \code{impute()} replaces these route warnings with one that names the
#' traits that did not use the covariates and says how to use them.
#' \code{predict_method = "per_column"}
#' selects predictions within a joint fit; it does not activate
#' covariate regression. In multi-observation data the older model aggregates
#' observations and covariates to species level; with \code{gnn = FALSE}
#' it does not predict observation-specific covariate effects within a
#' species.
#' @section What gets imputed (read this first):
#'   pigauto only \emph{imputes} cells that are \code{NA} in the input.
#'   Observed cells are preserved as-is in \code{result$completed}.  The
#'   slot \code{result$prediction$imputed} contains the model's
#'   prediction for \strong{every} cell -- observed and missing alike --
#'   and is intended for diagnostics (e.g. checking calibration on
#'   training cells), \emph{not} as the imputed-values output. The mask marks
#'   originally missing targets in fitted rows; some selected cells can
#'   remain \code{NA} when no prediction was available. To extract target
#'   values by trait without coercing mixed columns:
#'   \preformatted{
#'   mask <- result$imputed_mask
#'   imputed_values <- lapply(colnames(mask), function(nm) {
#'     result$completed[[nm]][mask[, nm]]
#'   })
#'   names(imputed_values) <- colnames(mask)
#'   }
#'   For successful fills only, also exclude \code{NA} values from each
#'   trait vector.
#'
#'   \strong{Common pitfall.}  If you call \code{impute()} on a fully
#'   observed trait matrix (no \code{NA}s among matched target rows), there
#'   is nothing to impute. \code{impute()} stops before graph construction or
#'   training and directs you to \code{cross_validate()} for predictive
#'   assessment. To exercise imputation, supply a real missing target cell.
#'
#'   \strong{Imbalanced K-class traits.}  At default settings
#'   (\code{n_imputations = 1L}, \code{pool_method = "median"}), a
#'   small ordered or unordered trait with one very common class
#'   (e.g. AVONET \code{Migration} is about 78 percent Resident,
#'   11 percent Partial, and 12 percent Full at n=300) can be filled with
#'   the common class almost everywhere. Look at the filled classes with
#'   \code{table()}. To check them class by class, hide some measured values,
#'   run \code{impute()}, and compare the fills with the hidden values
#'   (\code{cross_validate()} gives overall scores only).
#'
#' @section Which species and traits to include:
#'   \strong{Species.} Keep every species that has a measured value in one of the
#'   traits, even if you do not need it yourself: pigauto predicts from
#'   relatives. Species without any measurement add almost nothing. Keep only
#'   those that you want a value for. Leaving out the others, from the table and
#'   from the tree, saves time and memory.
#'
#'   \strong{A species without any measurement} can be filled from its relatives,
#'   but it needs a row. For species that are in the tree and not in the table,
#'   add rows with \code{NA} in every trait:
#'   \preformatted{
#'   new <- c("Species_a", "Species_b")   # names as in the tree
#'   traits[new, ] <- NA
#'   }
#'   With a species column, fill that column in the new rows. Such a value rests
#'   on relatives only, so read its interval and see
#'   \code{\link{far_from_relatives}}.
#'
#'   \strong{Traits.} Another trait can help only if it is measured on species
#'   that lack the trait you want, and if the two go together. A trait with few
#'   values, or one that is missing in the same species, adds time and little
#'   else. To choose between two sets of traits, hide some known values and see
#'   which set predicts them better.
#'
#'   The article \href{https://itchyshin.github.io/pigauto/articles/large-tree-imputation.html}{Large trees}
#'   has an example with few wanted species and a large tree.
#'
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' df <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                 c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(df) <- tree$tip.label
#' df$Mass[seq_len(3L)] <- NA_real_
#' result <- impute(df, tree, epochs = 5L, verbose = FALSE)
#' head(result$completed)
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
  .local_threads(threads)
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
  .say_no_mi(no_mi, pd, fit$baseline_full %||% fit$baseline)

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
               pd$trait_map, setdiff(vapply(pd$trait_map, `[[`, "", "name"),
                                     names(which(pred$interval_method %in% c("conformal", "conformal_se")))))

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

  for (note in .negative_limit_notes(traits, pd, pred$conformal_lower, imputed_mask,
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
.say_no_mi <- function(no_mi, data, baseline) {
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
#'   for the older intervals with one width for each trait; ignored by \code{print.pigauto_result()}.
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

  roles <- .describe_pigauto_result(x)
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
