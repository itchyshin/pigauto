#' Fit a pigauto model for trait imputation
#'
#' Fits a phylogenetic baseline, with an optional neural network on top. The
#' network is disabled by default (\code{gnn = FALSE}). By default the baseline
#' is one joint model of all traits (see \code{\link{impute}}). See
#' \code{\link{fit_baseline}} for the traits that this model cannot take and for
#' the older model.
#' All eight trait types share a latent representation.
#'
#' @param threads The most threads the call asks for, or `NULL` (default).
#'   See [impute()] for what it limits and how the default is chosen.
#' @details
#' **Blend:**
#' A fill is \eqn{(1-r)\mu + r\delta}, where \eqn{\mu} is the baseline,
#' \eqn{\delta} is the baseline plus what the network adds to it, and \eqn{r}
#' is a weight (gate) per latent column between 0 and \code{gate_cap}. With
#' \eqn{r = 0} the fill is the baseline.
#'
#' **Training:**
#' The network reads the other measured columns of the same row, traits and
#' covariates, and for each trait a flag that says whether it is measured. In
#' every epoch some measured values are hidden, together with their flag, and
#' the network predicts them. The objective is the type-specific loss at the
#' hidden values plus \code{lambda_shrink} times the mean square of what the
#' network adds to the baseline. Five networks are trained, each without one
#' fifth of the measured values, and their mean fills the gaps. The gate is
#' chosen afterwards, on values that the network predicting them never saw. See
#' \code{network} for details and for the older network
#' (\code{network = "legacy"}).
#'
#' **Type-specific losses:**
#' \describe{
#'   \item{continuous, count, ordinal, and proportion}{MSE on the latent scale}
#'   \item{multi-proportion}{MSE in centred log-ratio (CLR) space}
#'   \item{binary}{binary cross-entropy with logits}
#'   \item{zero-inflated count}{binary cross-entropy for the nonzero gate,
#'     plus MSE for the conditional magnitude}
#'   \item{categorical}{cross-entropy over the K class logits}
#' }
#'
#' @param data object of class \code{"pigauto_data"}.
#' @param tree object of class \code{"phylo"}.
#' @param splits list (output of \code{\link{make_missing_splits}}) or
#'   \code{NULL}. In splits of your own, hold out all latent columns of a
#'   categorical, \code{zi_count} or \code{multi_proportion} trait together;
#'   a split with only some of them is refused.
#' @param graph list (output of \code{\link{build_phylo_graph}}) or
#'   \code{NULL} (default): then only the parts that the network reads are
#'   made, which for \code{network = "columns"} without graph layers are none.
#'   The fit keeps only those parts.
#' @param baseline list (output of \code{\link{fit_baseline}}) or \code{NULL}.
#'   Its species and latent columns are matched to \code{data} by name when its
#'   matrices have names (names that do not match are an error), else by position.
#'   With several rows per species it must have the species in the order of
#'   \code{data}, and the rows too, because values for single rows cannot be
#'   matched by name. Fit it to the same table.
#' @param gnn logical. When \code{TRUE}, trains the neural network
#'   described above. When \code{FALSE} (default), no GNN is
#'   constructed or trained and \code{fit_pigauto()} makes \strong{zero}
#'   \code{torch::} calls -- the fit is the phylogenetic baseline alone,
#'   optionally re-weighted against a grand-mean floor. \code{safety_floor}
#'   and \code{phylo_signal_gate} keep their usual semantics: the blend
#'   collapses to \eqn{r_{BM} \cdot \mu_{BM} + r_{MEAN} \cdot \mu_{MEAN}}
#'   (the GNN corner degenerates to the baseline, so its calibrated weight
#'   is folded into \eqn{r_{BM}}). With the defaults
#'   (\code{safety_floor = FALSE, phylo_signal_gate = FALSE}) this is the
#'   pure traditional-stats arm.
#'   \code{conformal_method = "mondrian"} is not supported when
#'   \code{gnn = FALSE} (its locality statistic conditions on a calibrated
#'   GNN prediction surface that does not exist here) and raises an error.
#'   The joint model, the default, uses \code{covariates} for all its traits, and
#'   the network reads them too (with \code{network = "legacy"} also in an additive
#'   fixed-effect term). For covariates in the older model, see "Older versions of
#'   the model" in \code{\link{impute}}.
#'   Without a
#'   validation split (\code{splits = NULL}) the fit is pure baseline
#'   (\eqn{r_{BM} = 1}) and carries no conformal scores.
#'   In the reported simulated and real-data comparison at the evaluated
#'   baseline settings, the network of version 0.13.0 did not lower the error and took
#'   20 to 90 times longer to fit (see the
#'   \href{https://itchyshin.github.io/pigauto/news/index.html}{changelog}
#'   for that study). These results do not establish performance on new data.
#' @param baseline_full list (output of \code{\link{fit_baseline}} with
#'   \code{splits = NULL}) or \code{NULL}. Not used with \code{gnn = TRUE} and
#'   \code{network = "legacy"}. It is
#'   the production-mode baseline, fit on ALL observed cells (no val/test
#'   hold-out), used by \code{predict.pigauto_fit()} for ordinary
#'   (non-evaluation) predictions. \code{baseline} itself always stays the
#'   held-out fit and is what every scorer (\code{val_rmse}, \code{test_rmse},
#'   \code{conformal_scores}, \code{evaluate()}) reads. When \code{NULL}
#'   (default) it is computed internally via
#'   \code{fit_baseline(data, tree, splits = NULL, ...)}. It is never used for
#'   training.
#' @param hidden_dim integer. Hidden layer width (default \code{64}).
#' @param k_eigen integer or \code{"auto"}. Number of spectral node
#'   features. The default \code{"auto"} scales with tree size; an integer
#'   specifies the dimension directly.
#' @param dropout numeric. Dropout rate. The default \code{NULL} uses 0.1, or
#'   0.3 for \code{network = "columns"} with several rows per species.
#' @param lr numeric. AdamW learning rate (default \code{0.003}).
#' @param weight_decay numeric. AdamW weight decay (default \code{1e-4}).
#' @param epochs integer. Maximum training epochs. The default \code{NULL}
#'   uses 500, or 3000 with \code{network = "legacy"}.
#' @param n_gnn_layers integer or \code{NULL}. Number of graph message-passing
#'   layers. \code{NULL} (default) means \code{2} with
#'   \code{network = "legacy"}. With \code{network = "columns"} it means
#'   \code{1} for data with several rows per species and \code{0} otherwise:
#'   without a layer the network reads the row itself, and related species enter
#'   through the baseline only. With one row per species and 300 species in
#'   simulated data, a layer made the error slightly larger. With 1000 species
#'   one layer made it 2 to 7% smaller and took 9 times as long, so
#'   \code{n_gnn_layers = 1} may be worth trying on large trees.
#'   In the legacy network each layer has its own learnable alpha gate, layer
#'   normalisation, and ResNet-style skip connection.
#' @param gate_cap numeric. Upper bound for the per-column blend gate
#'   (default \code{0.8}).  Safety comes from regularisation, not the cap.
#'   With \code{gnn = TRUE} it must be above 0 and at most 1. With
#'   \code{network = "legacy"} it must also be above the values at which
#'   the gates start: 0.10 for binary, categorical and ordered traits, 0.135
#'   for all others.
#' @param use_attention logical. Use attention in the GNN layers (default
#'   \code{TRUE}).
#' @param use_transformer_blocks logical. Replace the legacy attention
#'   stack with pre-norm transformer-encoder blocks (multi-head attention, a
#'   feed-forward layer and two residual skips). Default \code{TRUE}. Set \code{FALSE}
#'   to reconstruct pre-v0.9.0 fits (single-head attention with a
#'   learnable alpha gate per layer).
#' @param n_heads integer. Number of attention heads when
#'   \code{use_transformer_blocks = TRUE} (default \code{4}). Each head
#'   learns its own bandwidth for a Gaussian phylogenetic-distance bias
#'   added to the attention scores. Distances are relative to the median
#'   distance, so the unit of the branch lengths does not matter.
#' @param ffn_mult integer. Feed-forward width multiplier inside each
#'   transformer block (default \code{4}, giving \code{hidden_dim * 4}).
#' @param use_trait_attention logical. Opt-in within-row cross-trait
#'   self-attention. When \code{TRUE} (default \code{FALSE}),
#'   the model builds per-trait tokens from each row's latent values
#'   (linear projection + learnable positional embedding), applies one
#'   multi-head self-attention block over the trait sequence, mean-pools
#'   to a \code{trait_embed_dim} feature, and concatenates it alongside
#'   \code{(x, coords, covs)} at the encoder input. Intended for trait
#'   sets with within-row functional coupling not represented by the selected
#'   baseline. Assess this opt-in architecture with held-out evaluation on the
#'   intended data. Default \code{FALSE} omits this cross-trait block.
#' @param n_trait_heads integer. Number of attention heads in the within-row
#'   self-attention block when \code{use_trait_attention = TRUE}. Default
#'   \code{2}. Ignored when \code{use_trait_attention = FALSE}.
#' @param trait_embed_dim integer. Embedding dim per trait token in the
#'   within-row self-attention block. Default \code{32}. Ignored when
#'   \code{use_trait_attention = FALSE}.
#' @param corruption_rate numeric. Final corruption fraction if
#'   \code{corruption_ramp > 0}; otherwise the fixed corruption rate per
#'   epoch (default \code{0.55}).
#' @param corruption_start numeric. Initial corruption fraction for the
#'   curriculum schedule (default \code{0.20}).  Ignored if
#'   \code{corruption_ramp = 0}.
#' @param corruption_ramp integer. Epochs over which corruption linearly
#'   ramps from \code{corruption_start} to \code{corruption_rate}
#'   (default \code{500}).  Set to \code{0} for fixed corruption.
#'   \code{network = "columns"} uses \code{corruption_rate} throughout, and in
#'   half of the rows hides one trait only.
#' @param refine_steps integer. Iterative refinement steps at inference
#'   (default \code{8}). Gate calibration and conformal scoring use the
#'   same number of steps so the calibrated surface matches predict.
#' @param lambda_shrink numeric. Weight on the shrinkage penalty
#'   \code{||delta - baseline||^2} that keeps the GNN correction close
#'   to the phylogenetic baseline (default \code{0.03}).
#' @param lambda_gate numeric. Weight on the gate regularisation penalty
#'   that pushes learnable gates toward zero.  Prevents gates from staying
#'   open when the GNN provides no useful correction (default \code{0.01}).
#' @param warmup_epochs integer. Linear learning-rate warmup over the first
#'   N epochs (default \code{200}).  After warmup, a cosine schedule decays
#'   the LR to \code{1e-5}.
#' @param edge_dropout numeric. Fraction of adjacency edges randomly zeroed
#'   each training epoch for graph regularisation (default \code{0.1}).
#'   Set to \code{0} to disable.
#' @param eval_every integer. Evaluate on val every N epochs (default
#'   \code{100}).
#' @param patience integer. Early-stopping patience in eval cycles (default
#'   \code{10}).
#' @param clip_norm numeric. Gradient clip norm (default \code{1.0}).
#' @param conformal_method character. How the conformal residual score is
#'   estimated from held-out validation cells. \code{"split"} (default,
#'   backward-compatible) takes the absolute error of rank
#'   \eqn{\lceil 0.95 (n + 1) \rceil}{ceiling(0.95 * (n + 1))} among the \eqn{n}
#'   validation cells, which is the largest error with 38 or fewer cells;
#'   \code{"bootstrap"} averages that error over \code{conformal_bootstrap_B}
#'   bootstrap resamples;
#'   and \code{"mondrian"} stratifies validation cells by phylogenetic
#'   sampling locality before estimating a score per stratum. These choices
#'   support nominal held-out diagnostics, not package-certified coverage.
#'   \code{"mondrian"} is single-observation only because its locality is
#'   species-level. If either stratum is too small, that trait uses the global
#'   \code{"split"} score instead.
#' @param conformal_bootstrap_B integer. Bootstrap resamples used when
#'   \code{conformal_method = "bootstrap"}; default \code{500}.  Ignored
#'   otherwise.
#' @param conformal_split_val logical. Default \code{FALSE}: gate selection
#'   and residual-score estimation share validation cells. When \code{TRUE},
#'   each eligible latent column separates those tasks into calibration and
#'   residual-estimation subsets. This separation does not certify package-wide coverage.
#'   Columns without enough validation cells retain the
#'   shared-data path. With either setting, use \code{cross_validate()} and
#'   report held-out diagnostics for the intended data.
#' @param gate_method character. How the per-trait calibrated gate is
#'   chosen.  \code{"single_split"} runs
#'   the grid search on a single random half-A / half-B split of the val
#'   rows; \code{"median_splits"} repeats the whole procedure for
#'   \code{gate_splits_B} random splits and takes the median
#'   \code{best_g}. \code{"cv_folds"} (default) partitions validation cells
#'   into \code{gate_cv_folds} (default 5) deterministic non-overlapping
#'   folds and runs the grid + half-B-verify procedure once per fold
#'   (training set = K-1 folds, held-out = remaining fold), taking the
#'   componentwise median of K winning weight vectors.  \code{"cv_folds"}
#'   uses larger training sets per split (K-1/K vs 1/2 in
#'   \code{median_splits}) and has a standard cross-validation
#'   interpretation. Validation calibration remains distinct from assessment
#'   on held-out test cells.
#'   \code{"median_splits"} repeats the split procedure before taking a
#'   componentwise median. Assess calibration settings on held-out data.
#' @param gate_splits_B integer. Random splits used when
#'   \code{gate_method = "median_splits"}; default \code{31} (odd so the
#'   median is well-defined).
#' @param gate_cv_folds integer. Number of CV folds when
#'   \code{gate_method = "cv_folds"}; default \code{5}, must be
#'   \code{>= 2}.  Capped at \code{n_val} per trait so each fold has at
#'   least 1 cell.  When effective K \code{< 2} (e.g. \code{n_val = 1}),
#'   the code falls back to a single split.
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
#' @param phylo_signal_gate logical. Default \code{FALSE}. When
#'   \code{TRUE}, estimate each trait's Pagel's lambda from training-observed
#'   cells, excluding validation and test cells. After model training and
#'   calibration, traits with \code{lambda < phylo_signal_threshold} use the
#'   mean corner when \code{safety_floor = TRUE}, or the Brownian baseline
#'   corner otherwise. This changes the calibrated blend; it does not skip
#'   GNN training. A trait with several latent columns (classes, a composition)
#'   counts by its column with the highest lambda. The gate needs validation
#'   cells: without them (in \code{splits$val_idx}) it is not used, with a warning. Requires
#'   \pkg{phytools}; without it, no signal-based override is applied. Evaluate the choice on held-out data.
#' @param discrete_lambda character, \code{"estimate"} (default) or
#'   \code{"fixed_1"}. Controls lambda for binary, ordinal, and zi_count gate
#'   liabilities in threshold-joint fits and for each categorical one-vs-rest
#'   fit. Exact joint predictions share \code{lambda_block}; categorical
#'   class-fit lambdas are not reported in \code{$lambda_per_trait}. See
#'   \code{\link{fit_baseline}} for route-specific behavior and the evaluated
#'   benefits and costs. Stored in the fitted model configuration.
#'   With a yes/no, class (ordered or not) or zero-inflated count trait, \code{"fixed_1"} selects
#'   the older model, which is deprecated (see \code{trait_model}).
#' @param phylo_signal_threshold numeric, default \code{0.2}. Traits
#'   with Pagel's \eqn{\lambda} below this value are routed to the mean
#'   corner when the safety floor is enabled, or to the Brownian baseline
#'   corner otherwise.
#' @param phylo_signal_method character, currently only \code{"lambda"}
#'   is fully implemented.  Reserved \code{"blomberg_k"} path returns
#'   Blomberg's K via \code{phytools::phylosig()} but uses the same
#'   threshold, which is NOT dimensionally comparable; users
#'   selecting K must supply a K-appropriate threshold.
#' @param min_val_cells integer. Warn at fit time if any trait has fewer
#'   than \code{min_val_cells} validation cells available for gate
#'   calibration and conformal-score estimation. For \code{network =
#'   "columns"} training cells used for the intervals count too.
#'   Default \code{20}: with
#'   fewer than 19 cells the split-conformal level \eqn{n/(n+1)} is below
#'   0.95; with 38 or fewer cells the conformal score is the largest
#'   validation residual; and with very few cells gate calibration becomes
#'   essentially a coin flip between \code{0} and \code{gate_cap}.
#'   Recommended operational target is \code{n_val >= 20-30} per trait;
#'   achieve this by increasing \code{missing_frac} or collecting more
#'   species.  See \strong{Calibration at small n} below.
#' @param lambda_mode character. A setting of the older model
#'   (\code{trait_model = "older"}): the joint model estimates the lambda of
#'   each trait, and a value other than the default selects the older model.
#'   Pagel-lambda mode for continuous-family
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
#'   (\code{trait_model = "older"}); in the joint model \code{"auto"} and
#'   \code{"exact"} mean the same, and \code{"per_column"} selects the older model. Prediction route for the in-house joint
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
#'   traits; discrete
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
#'   is recorded in \code{$model_config$predict_method_used}
#'   (\code{"exact"}, \code{"per_column"}, or \code{"auto"}) and, per
#'   trait, in \code{$model_config$predict_method_by_trait}. Under
#'   \code{"auto"} with real validation cells, \code{$model_config
#'   $route_val_n} / \code{$score_val_n} record, per trait, how many of
#'   its validation cells chose the route versus were reserved for gate
#'   calibration and conformal scoring (see \code{\link{fit_baseline}}'s
#'   \code{predict_method} docs); both are \code{NULL} under an explicit
#'   \code{"exact"}/\code{"per_column"} request.
#'   \code{"per_column"} selects the older model, which is deprecated
#'   (see \code{trait_model}).
#' @param joint_refine_iter integer, default \code{0L}. Maximum passes of
#'   optional cross-trait refinement of joint-baseline cell imputations
#'   using the estimated covariance matrix. \code{0L} disables this
#'   refinement. The covariance step must shrink each iteration; otherwise
#'   the last accepted iterate is restored and \code{$diverged} is set.
#'   This has no effect on traits predicted by the \code{"exact"} route,
#'   which returns the analytic conditional directly. Under
#'   \code{predict_method = "auto"}, it can therefore affect only traits
#'   routed to \code{"per_column"}. Evaluate this opt-in setting on held-out
#'   cells from the intended data.
#'   A value other than the default selects the older model, which is
#'   deprecated (see \code{trait_model}).
#' @param verbose logical. Print training progress (default \code{TRUE}).
#' @param calibrate_probabilities logical. If \code{TRUE}, rescale binary and
#'   categorical probabilities with one slope per trait fitted on the
#'   validation cells. Rescaling preserves the most probable class for a single
#'   prediction. Averaging several stochastic predictions can change the final
#'   class. Rescaling can improve probability calibration when the baseline
#'   probabilities are too close to uniform. It is rarely needed: in our
#'   simulations with one row per species it made the default probabilities
#'   slightly worse. Needs at least 10 validation cells for a trait, otherwise that trait
#'   is left as it is. Default \code{FALSE}. In \code{multi_impute()} it changes the
#'   (diagnostic-only) conformal draws; it does not make discrete-trait draws
#'   valid for downstream inference. Validation metrics are optimistic
#'   when this is on, because the slopes are fitted to those cells. Judge
#'   probability calibration on separate holdouts.
#' @param trait_model character. \code{"joint"}, \code{"older"} or \code{"auto"} (default); see
#'   \code{\link{impute}}. If you supply \code{baseline}, \code{"auto"} follows the model
#'   that made it.
#'   \strong{Deprecated:} asking for the older model. This choice will be removed in
#'   the next version. pigauto warns once in a session when
#'   \code{trait_model = "older"}, or a setting that selects that model, is asked for.
#'   For new work leave them out. pigauto still uses parts of the older model by itself
#'   for traits that the joint model cannot take, and when the joint model cannot be
#'   fitted.
#' @param interval_method character. Which rule makes the 95% intervals in
#'   \code{interval_lower} and \code{interval_upper} (the same numbers are also in
#'   \code{conformal_lower} and \code{conformal_upper}, their older names). \code{"se"}
#'   gives each gap its own interval: the filled value plus or minus 1.96 of its standard errors
#'   on the model scale (the log scale for a logged trait). The width grows
#'   for species with few measured relatives. It assumes that the evolutionary model is
#'   right. \code{"conformal"}, the rule up to version 0.13.0, gives every
#'   value of a trait the same width, set by errors on held-out values.
#'   \code{"auto"} (default) uses \code{"se"} where the standard error is valid
#'   and \code{"conformal"} elsewhere. With both \code{"auto"} and \code{"se"}, a trait that the
#'   neural network helps to fill gets, at each gap, the standard error times a factor taken from
#'   held-out errors (\code{"conformal_se"}), if there is one row per species and at least 20
#'   values were left out. See \strong{Intervals from the standard
#'   error} below.
#' @section Intervals from the standard error:
#'   Each gap can have its own interval. In the
#'   joint model for all traits (the default, see \code{\link{impute}}) this holds for
#'   continuous traits, counts, proportions, ordered classes and the size of a
#'   zero-heavy count, with one row or several rows per species, also with
#'   covariates. In the older model it holds only for continuous
#'   traits with one row per species and no covariates. One width for each trait
#'   remains with \code{network = "legacy"}, for other traits of the older model, for
#'   traits without a valid standard error, for traits whose calibrated prediction is
#'   not the baseline alone, and on request. For traits that the default network helps to
#'   fill, see \strong{Intervals with the neural network} below.
#'   A \code{conformal_method} other than \code{"split"} or \code{conformal_split_val = TRUE} selects that rule too, with
#'   a message. \code{$interval_method} of the prediction
#'   says which rule each trait got, and \code{print()} shows it. With one row per
#'   species a measured value has a standard error of 0, so its interval has no
#'   width. With several rows per species the interval of a measured value is
#'   that for a further row of the species with the same covariates; a row without a
#'   standard error gets the width of its trait. A gap has no interval when neither
#'   rule can be used: no standard error, and no values set aside to find a width
#'   (\code{missing_frac = 0} or too few of them).
#'
#'   In simulated tables of the joint model with 100 or 300 species and 30% gaps (scattered,
#'   dependent on another trait, or whole clades), the intervals held 95 to 96% of the
#'   hidden counts, 91 to 96% of the proportions, 93 to 96% of the sizes of
#'   zero-heavy counts and 97 to 99.8% of the ordered classes. One width for each
#'   trait held 78 to 96%, 68 to 98%, 73 to 94% and 93 to 99.9%. An
#'   interval of whole classes nearly always holds more than 95%. The interval of a
#'   zero-heavy count is for its size if it is not zero.
#'
#'   We compared the two rules, in the older model, on the bundled 300-species bird data (four
#'   continuous traits, 30% of values hidden, 200 sets of gaps of each kind).
#'   With scattered gaps, \code{"se"} covered 96% of the hidden values and
#'   \code{"conformal"} 98%, and the \code{"se"} intervals were about 40%
#'   narrower. When all traits were missing for whole groups of species,
#'   \code{"se"} covered 92% and \code{"conformal"} 69%.
#'
#'   The \code{"se"} intervals can still be too narrow. For species far from
#'   measured relatives they covered 82% in those whole-group gaps
#'   (\code{"conformal"}: 46%). In simulated data with a lambda of 1 and
#'   different groups missing for each trait, they covered 85% to 95% of the
#'   hidden values, depending on the number of species and the noise. When the
#'   missing groups had evolved twice as fast as the rest, they covered 81%
#'   (\code{"conformal"}: 59%). Use \code{\link{far_from_relatives}} to find such species.
#'
#'   The choice changes the bounds and any coverage calculated from them, in
#'   \code{cross_validate()} and \code{pigauto_report()}. Filled values,
#'   \code{$se}, conformal scores and the draws of \code{multi_impute()} stay the
#'   same. In \code{evaluate()}, \code{interval_coverage_95} describes the
#'   intervals that you get, and \code{conformal_coverage_95} always the conformal
#'   score. In \code{cross_validate()} the
#'   \code{coverage} column of the \code{$conformal_coverage} table is the
#'   share of hidden values inside the bounds, and the
#'   \code{interval_method} column says which rule each trait used. The intervals of both
#'   rules are centred on the model's prediction before
#'   \code{clamp_outliers} or \code{match_observed} change it.
#' @section Intervals with the neural network:
#'   With \code{gnn = TRUE} on the joint model, a trait to which the network gives no
#'   weight has the fills of \code{gnn = FALSE}, and with the default settings the same intervals
#'   where these come from the standard error. (Not with several rows per species and a yes/no, ordered, unordered or zero-heavy trait: there
#'   the model under the network has one value per species.) For a trait with weight, the
#'   half-width at a gap is the standard error of the joint model for that gap, times one factor for the
#'   trait: the conformal quantile of error divided by standard error over the
#'   values left out. This needs 20 such values and one row per
#'   species; otherwise the trait has one width for all its gaps.
#'   With several rows per species, rows of a species without any measured value of the trait get at least the width that
#'   the joint model gives them (in 36 simulated tables the one width alone held only 84% of their values). This is
#'   cautious: in 76 tables with weight these intervals held about 98%.
#'   Without held-out values (\code{missing_frac = 0}) the training cells left out in turn set the width.
#'   The errors at the values left out can be slightly too small: the networks learn from
#'   baselines that were fitted to some of these values, and with yes/no, ordered or class
#'   traits the covariances are not estimated anew without them.
#'
#'   In simulated tables (28 settings, 200 tables each, 100 to 1,000 species) the intervals held 91.7% to 97.5% of the hidden
#'   values in the tables with a curved relation, 94.5% to 95.9% in those with straight or no relations, and for the
#'   birds 95.5% with scattered gaps, 91.2% with gaps that depend on another trait and 93.3%
#'   when whole groups of species were missing. Without the network the birds had 95.5%, 91.1% and 93.4%.
#'   The lowest value, 91.7%, is for 100 species, a curved relation and gaps that depend on the other trait
#'   (78.9% without the network). In a quarter of those tables the network got no weight, and the
#'   intervals were then as much too narrow as without it. In the same setting with 1,000 species they held 92.7%.
#'
#'   Limits of this evidence: at most 1,000 species, one row per species, no covariates and one
#'   network fit (\code{gnn_fits = 1}). Traits with weight were rare without a curved relation, so
#'   their intervals are known mainly for one kind of curve. The rule set before that study
#'   chose neither of two ways to set the width; the one used here was a judgement. With 100 species, a
#'   curved relation and scattered gaps its intervals are slightly too wide (97.5%).
#' @param gnn_fits positive integer: how many networks to train and average
#'   when \code{gnn = TRUE}. Default \code{1L}. See the section
#'   \strong{Averaging several networks}.
#' @param network character. Which network is trained when \code{gnn = TRUE}.
#'   \code{"columns"} (default) reads the measured columns of a row, traits and
#'   covariates alike, together with a flag that says which traits are measured.
#'   The value being predicted is always hidden. The measured values are divided
#'   into five folds, and for each fold one baseline and one network are fitted
#'   without it. The output of a network is added to the baseline mean, and the
#'   mean of the five networks fills the gaps. The gate compares network and
#'   baseline on the values left out, and opens only when the gain exceeds one
#'   standard error. At a gap the networks may move a fill away from the baseline
#'   by at most 1.5 times the largest move seen at the values left out, because
#'   they can go badly wrong where a predictor lies outside its measured range.
#'   \code{predict()} marks such gaps (\code{beyond_range}) and widens their
#'   intervals if the network has weight for the trait.
#'   Prediction intervals use the validation cells, and for traits
#'   with fewer than 100 of these also the training cells left out in turn.
#'   Final fills use the baseline refitted to all measured values. In
#'   \code{impute()} the test cells train the networks too, because they help to
#'   fill the gaps, and each is scored with the one network that was not trained on
#'   it, while all other held-out cells are hidden. In \code{\link{cross_validate}} and in a direct call with \code{splits},
#'   no network and no internal baseline sees any test cell.
#'   \code{refine_steps}, \code{patience}, \code{use_attention},
#'   \code{use_transformer_blocks}, \code{use_trait_attention},
#'   \code{edge_dropout}, \code{corruption_start}, \code{corruption_ramp} and
#'   \code{lambda_gate} have no effect on it.
#'   \code{"legacy"} is the network of version 0.13.0 and earlier, whose
#'   training inputs contain the target value through the baseline mean.
#'   With \code{gnn = TRUE} and \code{trait_model = "auto"}, \code{"legacy"} starts from
#'   the older model, which is deprecated (see \code{trait_model}).
#' @param multi_obs_aggregation,em_iterations,em_tol,em_offdiag Settings of the
#'   baseline, see \code{\link{fit_baseline}}. They apply to every baseline fitted
#'   here, so give the values that a supplied \code{baseline} was fitted with.
#'   \code{em_iterations} above 0, or \code{multi_obs_aggregation = "soft"} with
#'   several rows per species, selects the older model, which is deprecated
#'   (see \code{trait_model}).
#' @section Averaging several networks:
#'   Two networks trained on the same data with different seeds can differ
#'   clearly in single predictions. With \code{gnn_fits = 3L} pigauto trains three
#'   networks on the same data, with the same held-out cells and the same
#'   baseline, and averages their predictions on the model scale (for classes, the
#'   log-odds or the logarithms of the probabilities). The time grows with the
#'   number of networks. The first network uses \code{seed}, the others seeds
#'   derived from it.
#'
#'   The conformal scores, and the slopes of \code{calibrate_probabilities}, come
#'   from the averaged predictions of the validation cells. \code{$se} adds the
#'   variance of the average between the networks to that of the baseline. With
#'   \code{n_imputations} above 1, each draw comes from one of the networks in
#'   turn, so use at least as many draws as networks. The gates and losses in the
#'   fit are means over the networks, and \code{$history} is that of the first.
#'
#'   Averaging removes only the part of the seed effect that comes from the
#'   networks. In \code{impute()} the seed also chooses the held-out cells, which
#'   all the networks share, and in our simulations that part was the larger one.
#'   To average over it as well, average the filled values of several
#'   \code{impute()} runs yourself. Such an average has no intervals: those of a
#'   run belong to the filled values of that run, and the average of several runs
#'   is another set of filled values with other errors.
#' @param seed optional integer. When supplied, makes stochastic training and
#'   calibration reproducible; the default \code{NULL} uses the current RNG
#'   stream. On a graphics processor the network can still differ a little between
#'   runs, from rounding; \code{options(pigauto.device = "cpu")} avoids that.
#' @section Calibration at small n:
#'
#' Conformal bounds use the \eqn{|y - \hat y|} of rank
#' \eqn{\lceil (1 - \alpha)(n + 1) \rceil}{ceiling((1 - alpha) * (n + 1))} among
#' the \eqn{n} held-out validation cells. They are nominal
#' held-out diagnostics and do not certify package-wide coverage.
#'
#' Small validation sets make both the residual quantile and gate selection
#' unstable. The \code{min_val_cells} warning identifies traits where this is
#' especially relevant. \code{conformal_split_val = TRUE} can separate gate
#' selection from residual estimation for eligible columns, but it does not
#' remove the small-sample limitation. Use \code{cross_validate()} on the
#' intended data and report the resulting held-out diagnostics rather than
#' treating an interval target as certified.
#'
#' @return An object of class \code{"pigauto_fit"}. Its elements
#'   \code{val_rmse} and \code{test_rmse} sum up the errors on the validation
#'   and test cells of \code{splits} in one number. With \code{gnn = FALSE} this
#'   is a root mean squared error in which every hidden latent cell counts once.
#'   Numeric traits are compared on the standardised latent scale. The yes/no
#'   column of a binary or \code{zi_count} trait and the class columns of a
#'   categorical trait are compared as probabilities with 0 and 1. In a table
#'   of mixed types the number therefore combines two scales; use it to compare
#'   fits of the same table and splits, and \code{\link{evaluate}()} for the
#'   errors of each trait. With \code{gnn = TRUE} the two elements hold the loss
#'   used in training instead, averaged over traits: the mean squared error of
#'   numeric traits and the log loss of binary and categorical traits.
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                      c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' data <- preprocess_traits(traits, tree)
#' splits <- make_missing_splits(data$X_scaled, trait_map = data$trait_map,
#'                               seed = 1)
#' fit <- fit_pigauto(data, tree, splits = splits, epochs = 5L,
#'                    verbose = FALSE, seed = 1)
#' }
#' @export
fit_pigauto <- function(
    data,
    tree,
    splits            = NULL,
    graph             = NULL,
    baseline          = NULL,
    gnn               = FALSE,
    baseline_full     = NULL,
    hidden_dim        = 64L,
    k_eigen           = "auto",
    n_gnn_layers      = NULL,
    gate_cap          = 0.8,
    use_attention     = TRUE,
    use_transformer_blocks = TRUE,
    n_heads           = 4L,
    ffn_mult          = 4L,
    use_trait_attention = FALSE,
    n_trait_heads     = 2L,
    trait_embed_dim   = 32L,
    dropout           = NULL,
    lr                = 0.003,
    weight_decay      = 1e-4,
    epochs            = NULL,
    corruption_rate   = 0.55,
    corruption_start  = 0.20,
    corruption_ramp   = 500L,
    refine_steps      = 8L,
    lambda_shrink     = 0.03,
    lambda_gate       = 0.01,
    warmup_epochs     = 200L,
    edge_dropout      = 0.1,
    eval_every        = 100L,
    patience          = 10L,
    clip_norm         = 1.0,
    conformal_method  = c("split", "bootstrap", "mondrian"),
    conformal_bootstrap_B = 500L,
    conformal_split_val = FALSE,
    gate_method       = c("cv_folds", "median_splits", "single_split"),
    gate_splits_B     = 31L,
    gate_cv_folds     = 5L,
    safety_floor      = FALSE,
    phylo_signal_gate = FALSE,
    phylo_signal_threshold = 0.2,
    phylo_signal_method = c("lambda", "blomberg_k"),
    min_val_cells     = 20L,
    lambda_mode       = c("estimate", "fixed_1", "cv", "bayes"),
    discrete_lambda   = c("estimate", "fixed_1"),
    joint_solver      = c("inhouse", "rphylopars"),
    predict_method    = c("auto", "exact", "per_column"),
    joint_refine_iter = 0L,
    verbose           = TRUE,
    seed = NULL,
    calibrate_probabilities = FALSE,
    interval_method   = c("auto", "se", "conformal"),
    gnn_fits          = 1L,
    trait_model       = c("auto", "joint", "older"),
    network           = c("columns", "legacy"),
    multi_obs_aggregation = c("hard", "soft"),
    em_iterations     = 0L,
    em_tol            = 1e-3,
    em_offdiag        = FALSE, threads = NULL
) {
  force(data)
  .local_threads(threads)
  # S3 default flip: capture BEFORE match.arg() reassigns predict_method
  # (see fit_baseline()'s identical comment for why order matters here but
  # reassignment afterwards does not).
  predict_method_explicit <- !missing(predict_method)
  if (!is.null(seed)) withr::local_preserve_seed()

  conformal_method    <- match.arg(conformal_method)
  interval_method     <- match.arg(interval_method)
  network             <- match.arg(network)
  epochs              <- epochs %||% .default_epochs(network, legacy = 3000L)
  multi_obs_aggregation <- match.arg(multi_obs_aggregation)
  # "columns": with repeated rows a graph layer carries what the other rows of a
  # species show, and needs more dropout; with one row per species it only
  # overfitted.
  dropout             <- dropout %||%
    (if (network == "columns" && isTRUE(data$multi_obs)) 0.3 else 0.1)
  n_gnn_layers        <- n_gnn_layers %||%
    (if (network == "legacy") 2L else as.integer(isTRUE(data$multi_obs)))
  trait_model         <- match.arg(trait_model)
  # With a baseline of the joint model the older model does not run, and
  # .pick_model() says that trait_model is not used.
  if (identical(trait_model, "older") && is.null(baseline$joint_model)) {
    .warn_older('trait_model = "older"')
  }
  .hold_model(.pick_model(trait_model, gnn, baseline, network))
  # (where this choice selects the older model, .pick_model() has warned already)
  if (isTRUE(gnn) && identical(network, "legacy") && identical(.pigauto_shift_opt("model"), "two_part")) {
    .warn_deprecated_once("network_legacy", "network = \"legacy\" is deprecated and will be removed in the next version. ",
                          "Leave it out to use the present network.")
  }
  lambda_mode         <- match.arg(lambda_mode)
  discrete_lambda     <- match.arg(discrete_lambda)
  joint_solver        <- match.arg(joint_solver)
  predict_method      <- match.arg(predict_method)
  gate_method         <- match.arg(gate_method)
  phylo_signal_method <- match.arg(phylo_signal_method)
  .check_no_decimals(list(
    hidden_dim = hidden_dim, k_eigen = k_eigen, n_gnn_layers = n_gnn_layers,
    n_heads = n_heads, ffn_mult = ffn_mult, n_trait_heads = n_trait_heads,
    trait_embed_dim = trait_embed_dim, epochs = epochs,
    corruption_ramp = corruption_ramp, refine_steps = refine_steps,
    warmup_epochs = warmup_epochs, eval_every = eval_every, patience = patience,
    conformal_bootstrap_B = conformal_bootstrap_B, gate_splits_B = gate_splits_B,
    min_val_cells = min_val_cells, seed = seed))
  if (!is.numeric(joint_refine_iter) || length(joint_refine_iter) != 1L ||
      !is.finite(joint_refine_iter) ||
      joint_refine_iter != as.integer(joint_refine_iter) ||
      joint_refine_iter < 0L) {
    stop("'joint_refine_iter' must be a non-negative integer scalar.",
         call. = FALSE)
  }
  joint_refine_iter <- as.integer(joint_refine_iter)
  flags <- list(safety_floor = safety_floor, phylo_signal_gate = phylo_signal_gate,
                conformal_split_val = conformal_split_val)
  for (nm in names(flags)) {
    if (!isTRUE(flags[[nm]]) && !isFALSE(flags[[nm]])) {
      stop("'", nm, "' must be TRUE or FALSE.", call. = FALSE)
    }
  }
  gnn_fits <- .check_gnn_fits(gnn_fits, gnn, conformal_split_val)
  if (!inherits(data, "pigauto_data")) {
    stop("'data' must be a pigauto_data object.")
  }
  if (isTRUE(gnn)) .stop_row_spec(data)
  # (as in impute(): several rows per species are fitted by the model for rows)
  if (inherits(data, "pigauto_data") && !(isTRUE(gnn) && .cl_has(data))) data <- .rt_same(data)
  if (isTRUE(gnn) && .cl_has(data) && any(isTRUE(baseline$by_row), isTRUE(baseline_full$by_row))) {
    stop("With gnn = TRUE and classes or zero-heavy counts, several rows per species are fitted by another model than in `baseline`. ",
         "Leave `baseline` out: fit_pigauto() then makes its own.", call. = FALSE)
  }
  # The cap has to be above the values at which the gates of these traits start.
  start <- if (identical(network, "columns")) 0 else max(.gate_start(data$trait_map, ncol(data$X_scaled)))
  if (!isFALSE(gnn) && (!is.numeric(gate_cap) || length(gate_cap) != 1L ||
                        !is.finite(gate_cap) || gate_cap <= start || gate_cap > 1)) {
    stop("'gate_cap' must be one number above ", start, if (start > 0) " (where the gates of these traits start)", " ",
         "and at most 1.", call. = FALSE)
  }
  baseline <- .match_baseline(baseline, data$species_names, data$latent_names, "baseline",
                              cells_per_column = nrow(data$X_scaled),
                              several_rows = isTRUE(data$multi_obs),
                              rows = .row_key(data$X_scaled, data$covariates))
  baseline_full <- .match_baseline(baseline_full, data$species_names, data$latent_names,
                                   "baseline_full", cells_per_column = nrow(data$X_scaled),
                                   several_rows = isTRUE(data$multi_obs),
                                   rows = .row_key(data$X_scaled, data$covariates))
  .check_splits(splits, cells = length(data$X_scaled))
  # A supplied joint baseline and a setting of the older model would give two
  # models: one for the scores and one for the filled values.
  if (identical(baseline$joint_model, "two_part") && is.null(baseline_full)) {
    set <- .older_model_args(
      data, lambda_mode = lambda_mode, lambda_fixed = NULL, discrete_lambda = discrete_lambda,
      em_iterations = em_iterations, joint_solver = joint_solver, predict_method = predict_method,
      joint_refine_iter = joint_refine_iter, multi_obs_aggregation = multi_obs_aggregation,
      predict_route = NULL)
    if (length(set)) {
      stop("The supplied 'baseline' comes from the joint model, but ", paste(set, collapse = ", "),
           " belongs to the older model. Leave it out, or fit the baseline with it too.",
           call. = FALSE)
    }
  }
  for (part in c("val_idx", "test_idx")) {
    .check_whole_traits(splits[[part]], data$X_scaled, data$trait_map,
                        paste0("splits$", part))
  }

  if (!is.null(seed)) set.seed(seed)

  # ---- Phylogenetic-signal gate -----------------------------------------------
  # Compute per-trait Pagel's lambda on training-observed cells. Traits with
  # lambda < phylo_signal_threshold are routed to the grand-mean corner (0,0,1)
  # of the safety-floor simplex after calibration. Pure R (no torch calls) --
  # computed before the gnn = FALSE branch below so both paths share it.
  if (phylo_signal_gate) {
    phylo_signal_per_trait <- compute_phylo_signal_per_trait(
      data = data, tree = tree,
      method = phylo_signal_method, min_tips = 20L, splits = splits)
  } else {
    phylo_signal_per_trait <- rep(NA_real_, length(data$trait_map))
    names(phylo_signal_per_trait) <- vapply(data$trait_map,
                                              function(tm) tm$name,
                                              character(1L))
  }
  phylo_gate_triggered <- phylo_signal_gate &
    !is.na(phylo_signal_per_trait) &
    (phylo_signal_per_trait < phylo_signal_threshold)
  names(phylo_gate_triggered) <- names(phylo_signal_per_trait)
  # ---- Graph ----------------------------------------------------------------
  # Pure R (no torch calls) -- computed before the gnn = FALSE branch below
  # so both paths share it.
  # Only what the network reads is built: nothing without a network, nor for the
  # column network without graph layers.
  # `tables`: what the baselines read of a supplied graph, and what they share.
  tables <- .with_shared(graph[intersect(names(graph), c("D", "R_phy", "shared"))])
  k_eigen <- .resolve_k_eigen(if (is.null(graph$coords)) k_eigen else ncol(graph$coords),
                              length(tree$tip.label))
  # The model indexes the graph by position, in the species order of `data`.
  graph <- if (!isFALSE(gnn)) {
    .network_graph(graph, tree, data$species_names, need = .graph_needs(
      network, n_gnn_layers, conformal_method, use_transformer_blocks, edge_dropout), k_eigen = k_eigen)
  }

  # ---- Baseline -------------------------------------------------------------
  # Pure R (no torch calls) -- computed before the gnn = FALSE branch below
  # so both paths share it.
  if (is.null(baseline)) {
    if (verbose) message("Fitting baseline...")
    baseline <- .note_trained(data, splits, .fit_baseline_dispatch(data, tree, splits = splits, graph = tables,
                              lambda_mode = lambda_mode,
                              discrete_lambda = discrete_lambda,
                              joint_solver = joint_solver, predict_method = predict_method,
                              joint_refine_iter = joint_refine_iter,
                              predict_method_explicit = predict_method_explicit,
                              multi_obs_aggregation = multi_obs_aggregation,
                              em_iterations = em_iterations, em_tol = em_tol,
                              em_offdiag = em_offdiag,
                              seed = seed,
                              # (else the fit to all values, below, fills the table and gives the messages)
                              final = !isFALSE(gnn) && network == "legacy"))
  } else if (.baseline_saw_holdout(baseline, data, splits)) {
    warning("The supplied 'baseline' ",
            if (is.null(attr(baseline, "trained_cells") %||% attr(baseline, "hidden_cells"))) "seems to have been " else "was ",
            "fitted to the values that 'splits' hides, so the errors and intervals of this fit are too small. ",
            "Fit it with fit_baseline(data, tree, splits = splits).",
            call. = FALSE)
  }

  # ---- Which traits the signal gate closes -----------------------------------
  # The gate changes the weights that the validation cells set, so it needs cells
  # that are left for that after the choice of the baseline.
  if (phylo_signal_gate) {
    cells <- .pigauto_calibration_val_idx(splits, baseline, predict_method)
    cells <- cells[!is.na(data$X_scaled[cells])]
    has <- vapply(data$trait_map, function(tm) {
      any(((cells - 1L) %/% nrow(data$X_scaled) + 1L) %in% tm$latent_cols)
    }, TRUE)
    out <- phylo_gate_triggered & !has
    if (!any(has)) {
      warning("phylo_signal_gate = TRUE is not used: it needs validation cells, and this fit has none.",
              call. = FALSE)
    } else if (any(out)) {
      warning("phylo_signal_gate is not used for ", paste(names(phylo_gate_triggered)[out], collapse = ", "),
              ": no validation cells.", call. = FALSE)
    }
    phylo_gate_triggered[out] <- FALSE
  }
  # Build a latent-column-level index vector for downstream overrides.
  gated_latent_cols <- integer(0L)
  if (any(phylo_gate_triggered)) {
    gated_trait_names <- names(phylo_gate_triggered)[phylo_gate_triggered]
    for (tm in data$trait_map) {
      if (tm$name %in% gated_trait_names) {
        gated_latent_cols <- c(gated_latent_cols, tm$latent_cols)
      }
    }
  }

  # ---- Trait map ------------------------------------------------------------
  trait_map <- data$trait_map
  has_trait_map <- !is.null(trait_map)

  # ---- Multi-obs handling --------------------------------------------------
  multi_obs  <- isTRUE(data$multi_obs)
  n_obs      <- nrow(data$X_scaled)
  n_species  <- data$n_species %||% n_obs
  obs_to_sp  <- data$obs_to_species  # NULL when single-obs

  # conformal_method = "mondrian" is single-obs only: locality is defined
  # at species level via graph$D_sq, and multi-obs' per-observation val
  # cells don't map onto species distances cleanly (B2, 2026-08-16). Fail
  # fast, before spending a full training run.
  if (multi_obs && identical(conformal_method, "mondrian")) {
    stop(
      "conformal_method = \"mondrian\" is not supported for multi-",
      "observation data. Locality is defined at species level via ",
      "graph$D_sq, and multi-obs validation cells are per-observation, ",
      "not per-species. Use conformal_method = \"split\" or ",
      "\"bootstrap\" instead.",
      call. = FALSE
    )
  }
  # "mondrian"'s locality statistic conditions on the calibrated GNN
  # prediction surface, which does not exist under gnn = FALSE (see
  # "Semantics of gnn = FALSE" in the gnn-off contract). Fail fast rather
  # than relying on compute_conformal_scores() to notice.
  if (!is.logical(gnn) || length(gnn) != 1L || is.na(gnn)) {
    stop("'gnn' must be TRUE or FALSE.", call. = FALSE)
  }
  if (isFALSE(gnn) && identical(conformal_method, "mondrian")) {
    stop(
      "conformal_method = \"mondrian\" is not supported when gnn = FALSE: ",
      "its locality statistic conditions on the calibrated GNN prediction ",
      "surface, which does not exist without a trained GNN. Use ",
      "conformal_method = \"split\" or \"bootstrap\", or set gnn = TRUE.",
      call. = FALSE
    )
  }

  # Intervals from the SE of each gap need gnn = FALSE. The joint model for all
  # traits gives a valid SE with covariates and with several rows per species;
  # the older model only without both. "auto" takes the SE where it can, and a
  # setting that only the conformal rule has selects that rule. (`joint_model`
  # is "fallback" where the joint model was tried and failed: with few values left
  # after the check values are hidden, that fit can fail where the one that fills
  # the table does not. Each trait is checked by .se_interval_traits().)
  interval_requested <- interval_method
  joint_tried <- !is.null(baseline$joint_model %||% baseline_full$joint_model)
  # With the column network on the joint model the same holds for the traits to
  # which the network gives no weight.
  se_ok <- (isTRUE(gnn) && network == "columns" && joint_tried) ||
    isFALSE(gnn) && (joint_tried || (!multi_obs && !.has_covariates(data$covariates)))
  if (identical(interval_method, "auto")) {
    conformal_only <- c(
      if (!identical(conformal_method, "split")) "conformal_method",
      if (isTRUE(conformal_split_val)) "conformal_split_val")
    if (length(conformal_only) && se_ok) {
      .warn_deprecated_once("conformal_args",
              paste0("`", conformal_only, "`", collapse = ", "), " belongs to the older conformal ",
              "intervals (one width for all gaps of a trait), so those are used. This choice is ",
              "deprecated and will be removed in the next version. Leave it out to give each gap ",
              "its own interval.")
    }
    interval_method <- if (se_ok && !length(conformal_only)) "se" else "conformal"
  } else if (identical(interval_method, "se") && !se_ok) {
    warning(
      "interval_method = \"se\" needs the joint model for all traits (trait_model = \"joint\") with the ",
      "neural network, covariates or several rows per species, and does not work with network = \"legacy\". ",
      "The conformal intervals are used for this fit.",
      call. = FALSE
    )
    interval_method <- "conformal"
  } else if (identical(interval_method, "conformal") && se_ok) {
    .warn_deprecated_once("conformal", "interval_method = \"conformal\" gives all gaps of a trait the same width, ",
              "which was too narrow for groups of species without measured relatives. Where a standard ",
              "error is valid, this choice is deprecated and will be removed in the next version. ",
              "Leave it out to give each gap its own interval.")
  }

  # ---- Data preparation ----------------------------------------------------
  # Pure R (no torch calls) -- MU and X_truth are needed by both paths, so
  # they are computed here, before the gnn = FALSE branch below.
  n <- n_obs                           # n = n_obs (rows in X)
  p <- ncol(data$X_scaled)

  X_truth <- data$X_scaled             # n_obs x p_latent

  # Baseline mu is at species level (n_species x p).
  # For multi-obs, expand to observation level.
  MU_species <- baseline$mu            # n_species x p_latent
  if (multi_obs) {
    MU <- MU_species[obs_to_sp, , drop = FALSE]
    rownames(MU) <- NULL
    # Within-species covariate slopes (issue 379, version B).
    if (!is.null(baseline$row_shift)) MU <- MU + baseline$row_shift
  } else {
    MU <- MU_species
  }
  has_val <- !is.null(splits)

  # Production baseline: final fills use every measured cell. The held-out
  # `baseline` above stays the one that trains, calibrates and scores.
  columns <- isTRUE(gnn) && identical(network, "columns")
  if ((isFALSE(gnn) || columns) && is.null(baseline_full)) {
    if (verbose) message("Fitting production baseline (splits = NULL)...")
    # S5b: a splits = NULL refit has no validation cells of its own, so
    # "auto" can't re-decide anything here -- reuse the per-trait route
    # `baseline` (above, fit WITH splits) already chose on real held-out
    # evidence, via `predict_route` (which takes precedence over
    # `predict_method` inside fit_baseline()). Falls back to
    # `predict_method` unchanged when `baseline` predates this field.
    baseline_full <- .note_trained(data, NULL, .fit_baseline_dispatch(data, tree, splits = NULL, graph = tables,
                                   lambda_mode = lambda_mode,
                                   discrete_lambda = discrete_lambda,
                                   joint_solver = joint_solver,
                                   predict_method = predict_method,
                                   joint_refine_iter = joint_refine_iter,
                                   predict_method_explicit = predict_method_explicit,
                                   multi_obs_aggregation = multi_obs_aggregation,
                                   em_iterations = em_iterations, em_tol = em_tol,
                                   em_offdiag = em_offdiag,
                                   predict_route = baseline$predict_method_by_trait,
                                   earlier = baseline,
                                   curve_note = isFALSE(gnn) || network == "legacy"))
    # A forced predict_route always reports predict_method_used = "auto"
    # (fit_baseline() has no way to tell a genuine "auto" request from a
    # uniform forced route from here); relabel with `baseline`'s own
    # verdict (its splits-based fit, which actually ran "auto" / "exact" /
    # "per_column" per the top-level request) so an explicit
    # predict_method = "exact"/"per_column" request is not misreported as
    # "auto" once replayed onto baseline_full.
    if (!is.null(baseline$predict_method_used)) {
      baseline_full$predict_method_used <- baseline$predict_method_used
    }
  }

  # The warning about few check cells is about the conformal intervals.
  # These traits do not use them: every gap has a standard error.
  own_interval <- function(r_bm, r_mean) {
    full <- baseline_full %||% baseline
    own <- .se_interval_traits(
      list(interval_method = interval_method, interval_requested = interval_requested,
           baseline = baseline, baseline_full = full, r_cal_bm = r_bm, r_cal_mean = r_mean,
           covariates = data$covariates, multi_obs = multi_obs), trait_map)
    if (!multi_obs) return(own)
    Filter(function(nm) {
      j <- trait_map[[which(vapply(trait_map, `[[`, "", "name") == nm)]]$latent_cols[1L]
      !anyNA(full$row_se[is.na(data$X_scaled[, j]), j])
    }, own)
  }

  # ===========================================================================
  # gnn = FALSE: pure phylogenetic-baseline path (S1,
  # docs/dev-log/arc/2026-09-18-gnn-off-contract.md). No GNN is constructed
  # or trained. This branch sits ABOVE `device <- get_device()` and
  # `torch::torch_manual_seed()` below and makes ZERO torch:: calls -- gate
  # calibration and conformal scoring reuse the SAME plain-R
  # `calibrate_gates()` / `compute_conformal_scores()` machinery the GNN
  # path uses, just with delta_cal = mu_cal (the GNN corner degenerates to
  # the baseline) and fixed_cal = NULL.
  # ===========================================================================
  if (isFALSE(gnn)) {
    # No GNN uses covariates on this branch. Baseline covariate use is
    # route-dependent: per-column numeric BM may use them; joint routes omit
    # them and emit a separate baseline warning; one-versus-rest categorical
    # also omits them but does not itself trigger that baseline warning.
    if (!is.null(data$covariates) && ncol(data$covariates) > 0L &&
        !identical(baseline$joint_model, "two_part")) {
      warning(.covariate_route_warning(
        "gnn = FALSE: the GNN is off. A selected per-column numeric BM ",
        "baseline may still use supplied covariates. Joint MVN and ",
        "threshold-joint baselines omit them and emit a separate baseline ",
        "warning. One-versus-rest categorical baselines also omit them but ",
        "do not themselves trigger that baseline warning. See fit_baseline() ",
        "help for route details."
      ))
    }
    .drop_shared(tables)

    calibrated_gates      <- NULL
    calibrated_gates_list <- NULL
    mean_baseline_per_col <- NULL
    conformal_scores      <- NULL
    conformal_mondrian    <- NULL
    val_rmse  <- NA_real_
    test_rmse <- NA_real_

    if (has_val && has_trait_map) {
      if (verbose) {
        message("Checking the baseline on the validation set...")
      }

      # The GNN corner degenerates to the baseline: no trained delta
      # exists, so delta_cal = mu_cal and fixed_cal = NULL, exactly as
      # the contract specifies.
      mu_cal    <- MU
      delta_cal <- MU
      fixed_cal <- NULL

      X_truth_r    <- X_truth
      val_mask_mat <- matrix(FALSE, n, p)
      val_mask_mat[splits$val_idx] <- TRUE

      # S5c required change 1: calibrate_gates()/compute_conformal_scores()
      # must not see the cells that (under "auto") chose the per-trait
      # route -- restrict THEIR OWN input mask to the SCORE half. The
      # safety-floor mean and val_rmse reporting below still use the FULL
      # `val_mask_mat` (every held-out cell stays excluded from the
      # training mean regardless of which half scored it).
      val_mask_score <- matrix(FALSE, n, p)
      val_mask_score[.pigauto_calibration_val_idx(splits, baseline, predict_method)] <- TRUE

      split_res     <- split_val_cal_conf(val_mask_score, conformal_split_val,
                                           min_val_cells, seed, trait_map)
      val_mask_cal  <- split_res$val_mask_cal
      val_mask_conf <- split_res$val_mask_conf

      mean_baseline_per_col <- compute_safety_floor_means(
        data, val_mask_mat, splits, safety_floor
      )

      calibrated_gates_list <- calibrate_gates(
        trait_map             = trait_map,
        mu_cal                = mu_cal,
        delta_cal             = delta_cal,
        X_truth_r             = X_truth_r,
        val_mask_mat          = val_mask_cal,
        val_mask_conf         = val_mask_conf,
        gate_grid             = seq(0, gate_cap, length.out = 9L),
        gate_cap              = gate_cap,
        gate_method           = gate_method,
        gate_splits_B         = gate_splits_B,
        gate_cv_folds         = gate_cv_folds,
        safety_floor          = safety_floor,
        mean_baseline_per_col = mean_baseline_per_col,
        simplex_step          = 0.05,
        min_val_cells         = min_val_cells,
        fixed_cal             = fixed_cal,
        gnn_trained           = FALSE,
        seed                  = seed,
        latent_names          = data$latent_names,
        verbose               = verbose,
        own_interval          = own_interval
      )
      calibrated_gates <- calibrated_gates_list$r_cal_gnn   # legacy scalar slot

      # B2: phylo-signal override, identical to the GNN path.
      if (length(gated_latent_cols) > 0L && !is.null(calibrated_gates_list)) {
        if (isTRUE(safety_floor) && !is.null(mean_baseline_per_col)) {
          calibrated_gates_list$r_cal_bm[gated_latent_cols]   <- 0
          calibrated_gates_list$r_cal_gnn[gated_latent_cols]  <- 0
          calibrated_gates_list$r_cal_mean[gated_latent_cols] <- 1
        } else {
          warning(
            "phylo_signal_gate triggered for ",
            length(gated_latent_cols),
            " latent column(s) but safety_floor = FALSE (or mean baseline ",
            "unavailable); falling back to BM (r_cal_bm = 1) instead of the ",
            "mean corner, which would become latent 0 at predict time.",
            call. = FALSE
          )
          calibrated_gates_list$r_cal_bm[gated_latent_cols]   <- 1
          calibrated_gates_list$r_cal_gnn[gated_latent_cols]  <- 0
          calibrated_gates_list$r_cal_mean[gated_latent_cols] <- 0
        }
        calibrated_gates <- calibrated_gates_list$r_cal_gnn
      }

      # Fold r_cal_gnn into r_cal_bm (contract "Semantics of gnn = FALSE"):
      # under gnn = FALSE the GNN corner IS the baseline, so any weight
      # calibrate_gates() assigned to it is baseline weight in disguise.
      # There is no separate refined delivered-surface to re-check
      # afterwards the way the GNN path's "Post-refine delivered-surface
      # floor" block does a few hundred lines up -- that block exists only
      # to correct for refine_steps moving delta away from the
      # calibration-time surface, which cannot happen here since mu_cal
      # == delta_cal everywhere.
      calibrated_gates_list$r_cal_bm <-
        calibrated_gates_list$r_cal_bm + calibrated_gates_list$r_cal_gnn
      calibrated_gates_list$r_cal_gnn[] <- 0
      calibrated_gates <- calibrated_gates_list$r_cal_gnn

      conformal_scores <- compute_conformal_scores(
        trait_map        = trait_map,
        calibrated_gates = calibrated_gates,
        mu_cal           = mu_cal,
        delta_cal        = delta_cal,
        r_cal_bm         = calibrated_gates_list$r_cal_bm,
        r_cal_gnn        = calibrated_gates_list$r_cal_gnn,
        r_cal_mean       = calibrated_gates_list$r_cal_mean,
        mean_baseline_per_col = mean_baseline_per_col,
        fixed_cal        = fixed_cal,
        X_truth_r        = X_truth_r,
        val_mask_mat     = val_mask_conf,
        method           = conformal_method,
        bootstrap_B      = conformal_bootstrap_B,
        verbose          = verbose
      )
      conformal_scores <- .drop_few(conformal_scores, data$X_scaled, trait_map, splits)
      # GNN-off Mondrian requests are rejected before this branch.
      conformal_mondrian <- NULL

      # ---- val / test RMSE: plain-R blend, r_gnn is always 0 ------------
      mean_vec <- if (!is.null(mean_baseline_per_col)) {
        as.numeric(mean_baseline_per_col)
      } else {
        rep(0, p)
      }
      pred_mat <- sweep(MU, 2, calibrated_gates_list$r_cal_bm, `*`) +
        matrix(calibrated_gates_list$r_cal_mean * mean_vec,
               nrow = n, ncol = p, byrow = TRUE)
      val_rmse  <- .pigauto_split_rmse(pred_mat, X_truth, trait_map, splits$val_idx, splits)
      test_rmse <- .pigauto_split_rmse(pred_mat, X_truth, trait_map, splits$test_idx, splits)
    }

    # No validation split (missing_frac = 0, splits = NULL) or no trait_map:
    # calibration cannot run, so the fit is pure baseline (r_bm = 1). The
    # GNN path reaches predict() with calibrated_gates = NULL and falls back
    # to the learned gate; there is no learned gate here, so make the
    # weights explicit instead of leaving predict() to reject the object.
    if (is.null(calibrated_gates_list)) {
      latent_nm <- colnames(data$X_scaled)
      one  <- stats::setNames(rep(1, p), latent_nm)
      zero <- stats::setNames(rep(0, p), latent_nm)
      calibrated_gates_list <- list(r_cal_bm = one, r_cal_gnn = zero,
                                    r_cal_mean = zero)
      calibrated_gates <- zero
      mean_baseline_per_col <- NULL
    }

    history <- data.frame(
      epoch = integer(0), loss_rec = double(0),
      loss_shrink = double(0), loss_gate = double(0),
      val_loss = double(0), lr = double(0)
    )

    n_cov_cols_off <- if (!is.null(data$covariates)) ncol(data$covariates) else 0L
    model_config <- list(
      hidden_dim             = hidden_dim,
      k_eigen                = k_eigen,
      n_gnn_layers           = n_gnn_layers,
      gate_cap               = gate_cap,
      use_attention          = use_attention,
      use_transformer_blocks = use_transformer_blocks,
      n_heads                = as.integer(n_heads),
      ffn_mult               = as.integer(ffn_mult),
      use_trait_attention    = isTRUE(use_trait_attention),
      n_trait_heads          = as.integer(n_trait_heads),
      trait_embed_dim        = as.integer(trait_embed_dim),
      lambda_mode            = lambda_mode,
      discrete_lambda      = discrete_lambda,
      # gnn = FALSE production predictions use baseline_full (splits = NULL);
      # fall back to baseline if baseline_full wasn't computed for some
      # reason. NULL only for baselines built before this field existed.
      lambda_per_trait       = baseline_full$lambda_per_trait %||%
        baseline$lambda_per_trait %||% NULL,
      lambda_block           = baseline_full$lambda_block %||%
        baseline$lambda_block %||% NULL,
      # S3 default flip: the route actually used by the joint baseline
      # fit(s), aggregated by fit_baseline() -- "exact" or "per_column".
      # Same baseline_full-over-baseline precedence as lambda_block above.
      predict_method_used    = baseline_full$predict_method_used %||%
        baseline$predict_method_used %||% NULL,
      predict_method_by_trait = baseline_full$predict_method_by_trait %||%
        baseline$predict_method_by_trait %||% NULL,
      # S5c required change 1: per-trait validation-cell counts recording
      # which cells chose the route ("auto" only; NULL under an explicit
      # "exact"/"per_column" request, or a baseline built before this
      # field existed). Always read from `baseline` (the splits-based fit
      # that actually did the route choice); `baseline_full` has no
      # validation cells of its own.
      route_val_n            = baseline$route_val_n %||% NULL,
      score_val_n            = baseline$score_val_n %||% NULL,
      joint_solver           = joint_solver,
      joint_refine_iter      = joint_refine_iter,
      dropout                = dropout,
      refine_steps           = refine_steps,
      cal_refine_steps       = as.integer(refine_steps),
      train_mask_heldout     = TRUE,
      cov_dim                = p + 1L + n_cov_cols_off,
      input_dim              = p,
      per_column_rs          = TRUE,
      n_user_cov             = n_cov_cols_off,
      seed                   = if (is.null(seed)) NULL else as.integer(seed),
      gnn                    = FALSE
    )

    return(.pigauto_add_probability_calibration(build_pigauto_fit(
      model_state    = list(),
      model_config   = model_config,
      graph          = graph,
      baseline       = baseline,
      baseline_full  = baseline_full,
      norm           = list(
        means         = data$means,
        sds           = data$sds,
        log_transform = data$log_transform
      ),
      species_names  = data$species_names,
      obs_species    = data$obs_species,
      obs_to_species = data$obs_to_species,
      X_scaled       = data$X_scaled,
      n_species      = n_species,
      n_obs          = n_obs,
      multi_obs      = multi_obs,
      trait_names    = data$trait_names,
      latent_names   = data$latent_names,
      trait_map      = trait_map,
      splits         = splits,
      history        = history,
      val_rmse       = val_rmse,
      test_rmse      = test_rmse,
      calibrated_gates = calibrated_gates,
      r_cal      = calibrated_gates_list$r_cal_gnn,
      r_cal_bm   = calibrated_gates_list$r_cal_bm,
      r_cal_gnn  = calibrated_gates_list$r_cal_gnn,
      r_cal_mean = calibrated_gates_list$r_cal_mean,
      mean_baseline_per_col  = mean_baseline_per_col,
      safety_floor           = safety_floor,
      phylo_signal_per_trait = phylo_signal_per_trait,
      phylo_gate_triggered   = phylo_gate_triggered,
      phylo_signal_method    = phylo_signal_method,
      phylo_signal_threshold = phylo_signal_threshold,
      conformal_scores   = conformal_scores,
      conformal_method   = conformal_method,
      conformal_mondrian = conformal_mondrian,
      interval_method    = interval_method,
      interval_requested = interval_requested,
      covariates       = data$covariates,
      cov_means        = data$cov_means,
      cov_sds          = data$cov_sds,
      cov_names        = data$cov_names
    ), calibrate_probabilities))
  }

  if (gnn_fits > 1L) {
    .drop_shared(tables)
    args <- mget(names(formals(fit_pigauto)))
    if (identical(interval_method, "se")) args$interval_method <- interval_requested
    # (each fit has to know whether "se" was asked for or chosen here, because predict()
    # treats rows without a standard error differently)
    return(.fit_gnn_average(args, gnn_fits))
  }

  if (!is.null(seed)) torch::torch_manual_seed(seed)

  device <- get_device()
  if (verbose) message("Using device: ", as.character(device))

  # Fill missing cells with baseline predictions
  X_fill <- X_truth
  X_fill[is.na(X_fill)] <- MU[is.na(X_fill)]

  DELTA_tgt <- X_fill - MU            # observed - baseline (legacy
                                       # tensor t_DELTA below; kept for
                                       # backward compatibility, not
                                       # used as a training target)

  # Observed mask (TRUE = actually observed, not just filled)
  M_obs_mat <- !is.na(X_truth)
  if (!is.null(splits)) M_obs_mat[c(splits$val_idx, splits$test_idx)] <- FALSE

  # Held-out-masked input: like X_fill but with val/test cells replaced
  # with the baseline prediction.  Used for TRAINING, val eval, and gate
  # calibration so held-out truth never appears as DAE context (B1).
  hold_idx <- if (!is.null(splits)) {
    c(splits$val_idx, splits$test_idx)
  } else {
    integer(0L)
  }
  X_fill_heldout <- mask_heldout_with_baseline(X_fill, MU, hold_idx)

  # ---- Trait-level corruption mask expansion --------------------------------
  # For categorical traits: corrupt all K latent columns together
  if (has_trait_map) {
    # Build mapping from latent column -> trait index (for grouped corruption)
    latent_to_trait <- integer(p)
    for (i in seq_along(trait_map)) {
      latent_to_trait[trait_map[[i]]$latent_cols] <- i
    }
    n_orig_traits <- length(trait_map)
  }

  # ---- Tensors ---------------------------------------------------------------
  t_X      <- torch::torch_tensor(X_fill,    dtype = torch::torch_float(),
                                  device = device)
  t_X_eval <- torch::torch_tensor(X_fill_heldout, dtype = torch::torch_float(),
                                  device = device)
  # Loss targets: a zi_count magnitude is undefined (NA) where the observed
  # count is zero. X_fill gave those cells the baseline value, so mark them
  # non-finite again and compute_mixed_loss() skips them.
  X_loss <- X_fill
  if (has_trait_map) {
    for (tm_i in trait_map) {
      if (identical(tm_i$type, "zi_count")) {
        mag_j <- tm_i$latent_cols[2L]
        X_loss[is.na(X_truth[, mag_j]), mag_j] <- NaN
      }
    }
  }
  t_X_loss <- torch::torch_tensor(X_loss, dtype = torch::torch_float(),
                                  device = device)
  # Same idea for the validation truth below: NaN -> 0 must not
  # turn an undefined zi_count magnitude into a finite target of 0.
  zi_mag_cols <- integer(0)
  if (has_trait_map) {
    for (tm_i in trait_map) {
      if (identical(tm_i$type, "zi_count")) {
        zi_mag_cols <- c(zi_mag_cols, tm_i$latent_cols[2L])
      }
    }
  }
  t_MU     <- torch::torch_tensor(MU,        dtype = torch::torch_float(),
                                  device = device)
  # Training sees out-of-fold means; calibration and prediction read held-out
  # or missing cells, where t_MU is already honest.
  t_MU_train <- t_MU
  # Test cells train the networks in impute() only, where they help to fill gaps.
  train_on_test <- isTRUE(attr(splits, "train_on_test"))
  if (columns) {
    if (verbose) message("Fitting out-of-fold baselines for training...")
    MU_train <- .crossfit_baseline_mu(
      data, tree, baseline, splits, seed = seed, train_on_test = train_on_test, graph = tables,
      lambda_mode = lambda_mode, discrete_lambda = discrete_lambda,
      joint_solver = joint_solver, predict_method = predict_method,
      joint_refine_iter = joint_refine_iter,
      predict_method_explicit = predict_method_explicit,
      multi_obs_aggregation = multi_obs_aggregation,
      em_iterations = em_iterations, em_tol = em_tol, em_offdiag = em_offdiag)
    SE_train <- attr(MU_train, "se")
    attr(MU_train, "se") <- NULL
    t_MU_train <- torch::torch_tensor(MU_train, dtype = torch::torch_float(),
                                      device = device)
  }
  t_DELTA  <- torch::torch_tensor(DELTA_tgt, dtype = torch::torch_float(),
                                  device = device)
  t_M_obs  <- torch::torch_tensor(M_obs_mat, dtype = torch::torch_bool(),
                                  device = device)
  .drop_shared(tables)                    # (no fit of a baseline follows)
  # The parts of the graph that this network does not read are NULL.
  as_float <- function(x) {
    if (!is.null(x)) torch::torch_tensor(x, dtype = torch::torch_float(), device = device)
  }
  t_adj    <- as_float(graph$adj)
  t_coords <- as_float(graph$coords)

  # Squared cophenetic distances for B2 rate-aware attention.
  # NULL if the graph was built before B2.1 (old cache).
  t_D_sq <- NULL
  if (.net_uses_graph(network, n_gnn_layers)) {
    graph$attention_unit <- .attention_unit(graph$D_sq)
    t_D_sq <- as_float(if (!is.null(graph$D_sq)) graph$D_sq / graph$attention_unit^2)
  }

  # The fit keeps what predict() reads. With the distances the transformer blocks
  # do not read the adjacency.
  if (!is.null(graph$D_sq) && isTRUE(use_transformer_blocks)) graph$adj <- NULL

  # Observation-to-species mapping for multi-obs (1-indexed for torch-R)
  if (multi_obs) {
    t_obs_to_sp <- torch::torch_tensor(
      as.integer(obs_to_sp),
      dtype = torch::torch_long(), device = device
    )
  } else {
    t_obs_to_sp <- NULL
  }

  # Val / test masks (has_val is already set in the shared block above)
  if (has_val) {
    val_mat <- matrix(FALSE, n, p); val_mat[splits$val_idx]  <- TRUE
    t_val   <- torch::torch_tensor(val_mat, dtype = torch::torch_bool(),
                                   device = device)
    t_truth <- torch::torch_tensor(X_truth, dtype = torch::torch_float(),
                                   device = device)
    # Replace NaN in truth with 0 (won't affect masked evaluation)
    t_truth_safe <- t_truth$clone()
    t_truth_safe[t_truth$isnan()] <- 0
    # Keep the zi_count magnitude undefined (NaN) at observed zero counts so
    # composite_val_loss() skips those cells.
    for (mag_j in zi_mag_cols) {
      t_truth_safe[, mag_j] <- t_truth[, mag_j]
    }
  }

  # ---- Covariates (environmental conditioners) ------------------------------
  has_covariates <- !is.null(data$covariates)
  n_cov_cols     <- if (has_covariates) ncol(data$covariates) else 0L
  t_covariates   <- NULL
  if (has_covariates) {
    t_covariates <- torch::torch_tensor(
      data$covariates, dtype = torch::torch_float(), device = device
    )
  }

  # ---- Model ----------------------------------------------------------------
  cov_dim <- p + 1L + n_cov_cols
  # n_user_cov tells the model how many user covariates exist (the last
  # n_cov_cols columns of the covs tensor). The model's obs_refine MLP
  # re-injects these covariates after species-level GNN message passing
  # via a residual connection so the GNN's delta is conditioned on the
  # raw covariates rather than only on the species-level hidden state
  # (which has been propagated through phylogeny-only graph layers).
  #
  # Historical note (pre-2026-04-25): n_user_cov was forced to 0 in
  # single-obs mode, which meant user covariates entered the model only
  # via the input encoder and were diluted through the GNN layers. The
  # GNN had no path to extract nonlinear covariate-effect signal beyond
  # what a single linear projection could carry. Fixed by feeding the
  # raw user covariates back into the obs_refine MLP in single-obs mode
  # too, so single-obs imputation can finally exploit nonlinear
  # covariate structure.
  n_user_cov <- n_cov_cols
  new_column_net <- function() ColumnGraphNet(
    input_dim    = p,
    hidden_dim   = as.integer(hidden_dim),
    n_user_cov   = as.integer(n_user_cov),
    n_gnn_layers = as.integer(n_gnn_layers),
    n_heads      = as.integer(n_heads),
    ffn_mult     = as.integer(ffn_mult),
    dropout      = dropout
  )$to(device = device)
  if (columns) {
    val_cells <- matrix(FALSE, n, p)
    val_cells[splits$val_idx] <- TRUE
    sorted <- .traits_by_name(if (has_trait_map) trait_map else {
      lapply(seq_len(p), function(j) list(type = "continuous", latent_cols = j))
    })
    column_order <- sorted$latent
    covariate_order <- if (has_covariates) {
      order(colnames(data$covariates) %||% rep("", n_cov_cols), method = "radix")
    }
    by_name <- function(x) {
      torch::torch_tensor(x[, column_order, drop = FALSE],
                          dtype = torch::torch_float(), device = device)
    }
    test_cells <- matrix(FALSE, n, p)
    if (train_on_test) test_cells[splits$test_idx] <- TRUE
    MU_held <- MU_train
    MU_held[val_cells | test_cells] <- MU[val_cells | test_cells]
    column_fit <- .fit_column_nets(
      new_column_net,
      t_mu_held = by_name(MU_held), test = test_cells[, column_order, drop = FALSE],
      t_X = by_name(X_fill), t_loss = by_name(X_loss), t_mu = by_name(MU_train),
      fold = attr(MU_train, "fold")[, column_order, drop = FALSE],
      val = val_cells[, column_order, drop = FALSE],
      measured = !is.na(X_truth[, column_order, drop = FALSE]),
      trait_map = sorted$trait_map,
      t_coords = t_coords, t_adj = t_adj,
      t_obs_to_sp = t_obs_to_sp, t_D_sq = t_D_sq,
      t_covariates = if (has_covariates) {
        t_covariates[, covariate_order, drop = FALSE]
      },
      epochs = epochs, lr = lr, weight_decay = weight_decay,
      warmup_epochs = warmup_epochs, corruption_rate = corruption_rate,
      lambda_shrink = lambda_shrink, clip_norm = clip_norm,
      eval_every = eval_every, device = device, verbose = verbose
    )
    column_fit$delta[, column_order] <- column_fit$delta
    column_fit$scored[, column_order] <- column_fit$scored
  }
  model <- if (columns) ColumnNetEnsemble(
    n_nets       = length(column_fit$nets),
    column_order    = column_order,
    covariate_order = covariate_order,
    input_dim    = p,
    hidden_dim   = as.integer(hidden_dim),
    n_user_cov   = as.integer(n_user_cov),
    n_gnn_layers = as.integer(n_gnn_layers),
    n_heads      = as.integer(n_heads),
    ffn_mult     = as.integer(ffn_mult),
    dropout      = dropout,
    gate_cap     = gate_cap
  ) else ResidualPhyloDAE(
    input_dim              = p,
    hidden_dim             = as.integer(hidden_dim),
    coord_dim              = as.integer(k_eigen),
    cov_dim                = as.integer(cov_dim),
    per_column_rs          = TRUE,
    n_gnn_layers           = as.integer(n_gnn_layers),
    gate_cap               = gate_cap,
    use_attention          = use_attention,
    n_user_cov             = as.integer(n_user_cov),
    dropout                = dropout,
    use_transformer_blocks = use_transformer_blocks,
    n_heads                = as.integer(n_heads),
    ffn_mult               = as.integer(ffn_mult),
    use_trait_attention    = use_trait_attention,
    n_trait_heads          = as.integer(n_trait_heads),
    trait_embed_dim        = as.integer(trait_embed_dim)
  )

  # Type-aware gate init: set res_raw so effective gate starts at a
  # non-trivial value for all trait types.  Discrete traits previously
  # started near 0 (disc_target = 0.001), which killed gradient flow
  # through the sigmoid and prevented the GNN from learning discrete
  # corrections.  Starting at 0.10 gives a healthy gradient in both
  # directions.  logit(target / gate_cap) gives the correct res_raw.
  # (The gates of the column networks are set after the training, so their cap may
  # be below these values.)
  target    <- .gate_start(trait_map, p)
  if (columns) target <- pmin(target, gate_cap / 2)
  init_vals <- log(target / gate_cap / (1 - target / gate_cap))
  torch::with_no_grad({
    model$res_raw$copy_(
      torch::torch_tensor(init_vals, dtype = torch::torch_float())
    )
  })

  if (columns) for (i in seq_along(column_fit$nets)) {
    model$nets[[i]]$load_state_dict(column_fit$nets[[i]]$state_dict())
  }
  model$to(device = device)
  opt <- torch::optim_adamw(model$parameters, lr = lr,
                             weight_decay = weight_decay)

  gpu_mem_checkpoint("after model$to(device) + optimizer")

  # ---- Training loop --------------------------------------------------------
  best_val      <- Inf
  best_state    <- NULL
  patience_left <- patience
  history       <- data.frame(
    epoch = integer(0), loss_rec = double(0),
    loss_shrink = double(0), loss_gate = double(0),
    val_loss = double(0), lr = double(0)
  )

  if (columns) {
    history <- data.frame(column_fit$history[c("epoch", "loss_rec", "loss_shrink")],
                          loss_gate = rep(NA_real_, nrow(column_fit$history)),
                          val_loss = rep(NA_real_, nrow(column_fit$history)),
                          lr = column_fit$history$lr)
  }

  for (epoch in if (columns) integer(0) else seq_len(epochs)) {
    model$train()
    opt$zero_grad()

    # ---- Learning rate schedule (warmup + cosine decay) --------------------
    scheduled_lr <- cosine_lr(epoch, warmup_epochs, epochs, lr)
    opt$param_groups[[1]]$lr <- scheduled_lr

    # ---- Adaptive corruption rate ------------------------------------------
    if (corruption_ramp > 0L) {
      eff_corruption <- corruption_start +
        (corruption_rate - corruption_start) *
        min(epoch / corruption_ramp, 1.0)
    } else {
      eff_corruption <- corruption_rate
    }

    # ---- Edge dropout (graph regularisation) --------------------------------
    if (edge_dropout > 0 && model$training) {
      edge_mask <- .torch_random(torch::torch_rand, t_adj$shape, device) > edge_dropout
      t_adj_train <- t_adj * edge_mask$to(dtype = torch::torch_float())
      # Renormalise rows to maintain expected message scale
      row_sums <- t_adj_train$sum(dim = 2L, keepdim = TRUE)$clamp(min = 1e-8)
      orig_sums <- t_adj$sum(dim = 2L, keepdim = TRUE)$clamp(min = 1e-8)
      t_adj_train <- t_adj_train * (orig_sums / row_sums)
    } else {
      t_adj_train <- t_adj
    }

    # ---- Corruption masking -------------------------------------------------
    if (has_trait_map) {
      # Corrupt at trait level, then expand to latent columns
      u_trait <- matrix(stats::runif(n * n_orig_traits), n, n_orig_traits)
      corrupt_trait <- u_trait < eff_corruption
      # Only corrupt where observed
      obs_trait <- matrix(FALSE, n, n_orig_traits)
      for (i in seq_along(trait_map)) {
        lc <- trait_map[[i]]$latent_cols
        obs_trait[, i] <- as.logical(M_obs_mat[, lc[1]])
      }
      corrupt_trait <- corrupt_trait & obs_trait
      # Expand to latent columns
      corrupt_latent <- matrix(FALSE, n, p)
      for (i in seq_along(trait_map)) {
        for (lc in trait_map[[i]]$latent_cols) {
          corrupt_latent[, lc] <- corrupt_trait[, i]
        }
      }
      masked_bool <- torch::torch_tensor(corrupt_latent, dtype = torch::torch_bool(),
                                          device = device)
    } else {
      u           <- .torch_random(torch::torch_rand, t_X$shape, device)
      masked_bool <- (u < eff_corruption) & t_M_obs
    }

    if (as.numeric(masked_bool$sum()$cpu()$item()) == 0L) next

    Mask_t  <- masked_bool$to(dtype = torch::torch_float())
    mask_ind <- Mask_t$any(dim = 2L, keepdim = TRUE)$to(
      dtype = torch::torch_float()
    )

    covs_t <- make_covs_tensor(t_MU, mask_ind, t_covariates)

    # B1: visible context is t_X_eval (holdouts → BM), not t_X (holdout truth).
    # Corruption still replaces train-observed cells with the mask token;
    # loss targets remain t_X on those corrupted cells only.
    X_in  <- torch::torch_where(masked_bool, model$mask_token$expand(c(n, p)),
                                t_X_eval)

    out   <- model(X_in, t_coords, covs_t, t_adj_train, t_obs_to_sp,
                   D_sq = t_D_sq, visible = t_M_obs & !masked_bool)
    delta <- out$delta
    rs    <- out$rs
    fixed <- out$fixed_effects
    delta_pred <- if (!is.null(fixed)) delta + fixed else delta

    # Direct prediction loss: train delta to predict the truth directly.
    # This gives delta a full-strength gradient signal on every corrupted
    # cell, unlike the earlier blend formulation where the effective
    # gradient on delta was scaled by rs (approx 0.1 to 0.2), causing
    # delta to stay close to the baseline and calibration to fall back
    # to gate = 0.
    if (has_trait_map) {
      loss_rec <- compute_mixed_loss(delta_pred, t_X_loss, masked_bool, trait_map)
    } else {
      loss_rec <- torch::nnf_mse_loss(
        delta_pred[masked_bool], t_X[masked_bool]
      )
    }

    # Auxiliary blend loss: (1-rs)*mu + rs*delta against the truth.
    # This gives rs a gradient signal so that the model can learn which
    # columns benefit from the GNN, but with a small weight so it doesn't
    # dominate the direct supervision on delta.  Post-hoc calibration on
    # the validation set still has the final say over the gate.
    pred_blend <- (1 - rs) * t_MU + rs * delta
    if (!is.null(fixed)) pred_blend <- pred_blend + fixed
    if (has_trait_map) {
      loss_blend <- compute_mixed_loss(pred_blend, t_X_loss, masked_bool, trait_map)
    } else {
      loss_blend <- torch::nnf_mse_loss(
        pred_blend[masked_bool], t_X[masked_bool]
      )
    }

    # Shrinkage: keep delta from drifting to extreme values on cells with
    # very weak supervision.  Lighter than before because direct
    # supervision handles most of the regularisation.
    deviation <- (delta - t_MU)[masked_bool]
    loss_shrink <- torch::torch_mean(deviation$pow(2))

    # Gate regularisation pushes rs toward zero by default, so the model
    # only opens a gate when the direct delta signal is clearly helpful.
    loss_gate <- torch::torch_mean(rs$pow(2))

    loss <- loss_rec + 0.1 * loss_blend +
            lambda_shrink * loss_shrink + lambda_gate * loss_gate
    loss$backward()

    if (!all_grads_finite(model$parameters)) {
      opt$zero_grad(); next
    }
    torch::nn_utils_clip_grad_norm_(model$parameters, max_norm = clip_norm)
    opt$step()

    # ---- Evaluation ---------------------------------------------------------
    if (epoch %% eval_every == 0L) {
      val_loss_val <- NA_real_
      if (has_val) {
        model$eval()
        torch::with_no_grad({
          mask_ind0 <- torch::torch_zeros(c(n, 1L), device = device)
          covs0     <- make_covs_tensor(t_MU, mask_ind0, t_covariates)
          # Use t_X_eval (val/test cells replaced with baseline) so
          # that held-out truth does not leak into the model input.
          out0      <- model(t_X_eval, t_coords, covs0, t_adj, t_obs_to_sp,
                             D_sq = t_D_sq, visible = t_M_obs)
          pred0     <- (1 - out0$rs) * t_MU + out0$rs * out0$delta
          if (!is.null(out0$fixed_effects)) {
            pred0 <- pred0 + out0$fixed_effects
          }
        })
        if (has_trait_map) {
          val_loss_val <- composite_val_loss(pred0, t_truth_safe, t_val,
                                             trait_map)
        } else {
          val_loss_val <- as.numeric(
            rmse_torch(pred0, t_truth_safe, t_val)$cpu()$item()
          )
        }
      }

      history <- rbind(history, data.frame(
        epoch       = epoch,
        loss_rec    = as.numeric(loss_rec$item()),
        loss_shrink = as.numeric(loss_shrink$item()),
        loss_gate   = as.numeric(loss_gate$item()),
        val_loss    = if (is.na(val_loss_val)) NA_real_ else val_loss_val,
        lr          = scheduled_lr
      ))

      if (verbose) {
        msg <- sprintf(
          "epoch %4d | rec %.4f | shrink %.4f | gate %.4f | lr %.1e",
          epoch, as.numeric(loss_rec$item()),
          as.numeric(loss_shrink$item()),
          as.numeric(loss_gate$item()),
          scheduled_lr
        )
        if (!is.na(val_loss_val)) {
          msg <- paste0(msg, sprintf(" | val %.4f | best %.4f | pat %d",
                                     val_loss_val, best_val, patience_left))
        }
        message(msg)
      }

      if (!is.na(val_loss_val)) {
        if (val_loss_val + 1e-6 < best_val) {
          best_val      <- val_loss_val
          # Snapshot tensors: state_dict() references change on later optimizer steps.
          best_state    <- lapply(model$state_dict(), function(x) x$detach()$clone())
          patience_left <- patience
        } else {
          patience_left <- patience_left - 1L
        }
        if (patience_left <= 0L) {
          if (verbose) message("Early stopping at epoch ", epoch)
          break
        }
      }
    }
  }

  gpu_mem_checkpoint("end of training loop (before restoring best state)")
  if (!is.null(best_state)) model$load_state_dict(best_state)
  gpu_mem_checkpoint("after model$load_state_dict(best_state)")

  # Validation fits already run this refinement during calibration. Fits
  # without validation still need to check their configured prediction path.
  if (!has_val || !has_trait_map) {
    model$eval()
    checked_refinement <- pigauto_refine_forward(
      model = model, X_init = t_X_eval, t_coords = t_coords, t_adj = t_adj,
      t_obs_to_sp = t_obs_to_sp, t_D_sq = t_D_sq, t_MU = t_MU,
      t_covariates = t_covariates, pin_mask = t_M_obs,
      refine_steps = refine_steps, device = device, blend = "learned_rs"
    )
    rm(checked_refinement)
  }

  # ---- Post-training gate calibration (validation set) --------------------
  calibrated_gates <- NULL
  calibrated_gates_list <- NULL
  mean_baseline_per_col <- NULL
  if ((has_val || columns) && has_trait_map) {
    if (verbose) message("Calibrating gates on validation set...")
    gpu_mem_checkpoint("entering gate calibration")
    model$eval()

    cal_cells <- matrix(FALSE, n, p)
    if (columns) {
      # Baseline and networks, each predicting as at a real gap. Training cells
      # join the validation cells for the gate; intervals use validation cells.
      mu_cal          <- MU_train
      delta_cal       <- column_fit$delta
      delta_cal_gates <- delta_cal
      fixed_cal       <- NULL
      fixed_cal_gates <- NULL
      cal_cells       <- !is.na(delta_cal) & !val_cells
      cal_cells[splits$test_idx] <- FALSE
      limits <- .adjust_limits(delta_cal, MU_train)
      torch::with_no_grad({
        model$adjust_low$copy_(
          torch::torch_tensor(limits[1L, ], dtype = torch::torch_float()))
        model$adjust_high$copy_(
          torch::torch_tensor(limits[2L, ], dtype = torch::torch_float()))
      })
      # What the network that never saw it adds at each test cell, with the
      # other held-out cells hidden as well.
      cells <- if (train_on_test) splits$test_idx
      col <- (cells - 1L) %/% n + 1L
      test_adjust <- pmin(pmax((column_fit$scored - MU)[cells], limits[1L, col]),
                          limits[2L, col])
      bad <- !is.na(attr(MU_train, "fold")) & !is.finite(delta_cal)
      if (any(bad)) {
        stop_nonfinite_output(
          device,
          "GNN training produced non-finite output; try a lower learning rate (`lr`).")
      }
    } else {
      # B3: refine with the same refine_steps predict() will use. Pin
      # training-observed cells; holdouts start at BM via t_X_eval.
      # Blend uses learned rs here (gates not yet calibrated).
      refined_cal <- pigauto_refine_forward(
        model          = model,
        X_init         = t_X_eval,
        t_coords       = t_coords,
        t_adj          = t_adj,
        t_obs_to_sp    = t_obs_to_sp,
        t_D_sq         = t_D_sq,
        t_MU           = t_MU,
        t_covariates   = t_covariates,
        pin_mask       = t_M_obs,
        refine_steps   = refine_steps,
        device         = device,
        blend          = "learned_rs"
      )
      delta_cal_gates <- refined_cal$delta_mat
      fixed_cal_gates <- refined_cal$fixed_mat
      mu_cal          <- as.matrix(t_MU$cpu())
      delta_cal       <- delta_cal_gates
      fixed_cal       <- fixed_cal_gates
    }

    X_truth_r    <- X_truth
    val_mask_mat <- matrix(FALSE, n, p)
    val_mask_mat[splits$val_idx] <- TRUE

    # S5c required change 1: calibrate_gates()/compute_conformal_scores()
    # must not see the cells that (under "auto") chose the per-trait route
    # -- restrict THEIR OWN input mask to the SCORE half via
    # `val_mask_score` below. The safety-floor mean still uses the FULL
    # `val_mask_mat` (every held-out cell stays excluded from the training
    # mean regardless of which half scored it).
    val_mask_score <- matrix(FALSE, n, p)
    val_mask_score[.pigauto_calibration_val_idx(splits, baseline, predict_method)] <- TRUE

    # Fix C.3 (Opus 2026-04-28): split val into a CALIBRATION half (used by
    # `calibrate_gates()` to pick per-trait blend weights) and a CONFORMAL
    # half (used by `compute_conformal_scores()` to estimate residual
    # quantiles). Reusing the same val cells for both breaks split-conformal
    # exchangeability — the gate is selected to minimise val residual MSE,
    # which post-selects the very residuals that drive the conformal
    # quantile, producing systematic undercoverage. The split is per
    # latent column to avoid wasting cells on traits with already-tiny
    # val sets.
    #
    # Min-val safeguard: only split a column when its val set has at
    # least `2 * min_val_cells` cells.  Below that threshold the half-A /
    # half-B cross-check inside `calibrate_gates()` (which itself halves
    # the input) becomes too noisy and the calibrated gate degrades in
    # ways that show up as a +2-25% RMSE regression on benches like the
    # AVONET300 safety-floor smoke test.  Columns under the threshold
    # silently fall back to the legacy single-set behaviour for that
    # column (calibration uses the full val cells; conformal also uses
    # them but accepts the modest undercoverage risk).  Set
    # `conformal_split_val = FALSE` to disable splitting everywhere.
    # Factored into split_val_cal_conf() (S1) so the gnn = FALSE path
    # shares the identical halving logic.
    split_res     <- split_val_cal_conf(val_mask_score, conformal_split_val,
                                         min_val_cells, seed, trait_map)
    val_mask_cal  <- split_res$val_mask_cal
    val_mask_conf <- split_res$val_mask_conf
    if (columns && !isTRUE(conformal_split_val) &&
        !identical(conformal_method, "mondrian")) {
      # The 95% quantile of a few residuals is little more than their maximum.
      # Traits with few validation cells also use the training cells: their
      # errors are out of fold too, each from one network, so slightly wide.
      few <- colSums(val_mask_conf & !is.na(X_truth_r)) < 100L
      for (tm in trait_map) few[tm$latent_cols] <- any(few[tm$latent_cols])
      val_mask_conf[, few] <- val_mask_conf[, few] | cal_cells[, few]
    }
    val_mask_cal  <- val_mask_cal | cal_cells

    # Safety-floor: per-latent-column grand mean on training-observed cells
    # only (excludes val + test hold-out). Factored into
    # compute_safety_floor_means() (S1) so the gnn = FALSE path shares it.
    mean_baseline_per_col <- compute_safety_floor_means(
      data, val_mask_mat, splits, safety_floor
    )

    calibrated_gates_list <- calibrate_gates(
      trait_map             = trait_map,
      mu_cal                = mu_cal,
      delta_cal             = delta_cal_gates,
      X_truth_r             = X_truth_r,
      val_mask_mat          = val_mask_cal,
      val_mask_conf         = val_mask_conf,
      # The gain over the baseline must exceed one standard error.
      bound_se              = if (columns) 1 else 0,
      cluster               = obs_to_sp,
      gate_grid             = seq(0, gate_cap, length.out = 9L),
      gate_cap              = gate_cap,
      gate_method           = gate_method,
      gate_splits_B         = gate_splits_B,
      gate_cv_folds         = gate_cv_folds,
      safety_floor          = safety_floor,
      mean_baseline_per_col = mean_baseline_per_col,
      simplex_step          = 0.05,
      min_val_cells         = min_val_cells,
      fixed_cal             = fixed_cal_gates,
      seed                  = seed,
      latent_names          = data$latent_names,
      verbose               = verbose,
      own_interval          = if (columns) own_interval
    )
    calibrated_gates <- calibrated_gates_list$r_cal_gnn   # legacy scalar slot

    # B2: phylo-signal override. Mean corner (0,0,1) is only valid when
    # safety_floor computed a real mean_baseline_per_col. Otherwise the
    # predict fallback is latent 0 — force BM (1,0,0) instead.
    if (length(gated_latent_cols) > 0L && !is.null(calibrated_gates_list)) {
      if (isTRUE(safety_floor) && !is.null(mean_baseline_per_col)) {
        calibrated_gates_list$r_cal_bm[gated_latent_cols]   <- 0
        calibrated_gates_list$r_cal_gnn[gated_latent_cols]  <- 0
        calibrated_gates_list$r_cal_mean[gated_latent_cols] <- 1
      } else {
        warning(
          "phylo_signal_gate triggered for ",
          length(gated_latent_cols),
          " latent column(s) but safety_floor = FALSE (or mean baseline ",
          "unavailable); falling back to BM (r_cal_bm = 1) instead of the ",
          "mean corner, which would become latent 0 at predict time.",
          call. = FALSE
        )
        calibrated_gates_list$r_cal_bm[gated_latent_cols]   <- 1
        calibrated_gates_list$r_cal_gnn[gated_latent_cols]  <- 0
        calibrated_gates_list$r_cal_mean[gated_latent_cols] <- 0
      }
      calibrated_gates <- calibrated_gates_list$r_cal_gnn
    }

    # B3 (conformal): re-refine with the calibrated blend so residual
    # quantiles match the surface predict() delivers.
    mean_vec_cal <- if (!is.null(mean_baseline_per_col)) {
      as.numeric(mean_baseline_per_col)
    } else {
      rep(0, p)
    }
    t_w_bm_cal <- torch::torch_tensor(
      as.numeric(calibrated_gates_list$r_cal_bm),
      dtype = torch::torch_float(), device = device
    )$unsqueeze(1L)
    t_w_gnn_cal <- torch::torch_tensor(
      as.numeric(calibrated_gates_list$r_cal_gnn),
      dtype = torch::torch_float(), device = device
    )$unsqueeze(1L)
    t_w_mean_cal <- torch::torch_tensor(
      as.numeric(calibrated_gates_list$r_cal_mean),
      dtype = torch::torch_float(), device = device
    )$unsqueeze(1L)
    t_mean_cal <- torch::torch_tensor(
      mean_vec_cal, dtype = torch::torch_float(), device = device
    )$unsqueeze(1L)
    if (!columns) {
      refined_conf <- pigauto_refine_forward(
        model            = model,
        X_init           = t_X_eval,
        t_coords         = t_coords,
        t_adj            = t_adj,
        t_obs_to_sp      = t_obs_to_sp,
        t_D_sq           = t_D_sq,
        t_MU             = t_MU,
        t_covariates     = t_covariates,
        pin_mask         = t_M_obs,
        refine_steps     = refine_steps,
        device           = device,
        blend            = "calibrated",
        t_w_bm           = t_w_bm_cal,
        t_w_gnn          = t_w_gnn_cal,
        t_w_mean         = t_w_mean_cal,
        t_mean_baseline  = t_mean_cal
      )
      delta_cal <- refined_conf$delta_mat
      fixed_cal <- refined_conf$fixed_mat
    }

    # ---- Post-refine delivered-surface floor (issue #157) -----------------
    # calibrate_gates() enforces its floor on the PRE-refine calibration
    # surface (single learned-rs forward).  The refined delta above is the
    # surface predict() actually delivers (calibrated blend, refine_steps,
    # val/test hidden).  A gate that legitimately won on the pre-refine
    # surface can lose to pure BM here — measured +2.0% on the #157
    # fixture — so the same margin-based floor runs once more on the
    # refined surface.  Same family policy as calibrate_gates(): the
    # continuous-family BM comparison uses a relative margin (near-ties
    # survive, per the 2026-04-29 AVONET Mass case); discrete is strict.
    # Traits forced by the B2 phylo-signal override are skipped — that
    # gate already made its own decision.  No extra forward pass is
    # needed: a closed gate multiplies delta by zero downstream.
    # With safety_floor = TRUE the check first compares the baseline/GNN part
    # with pure BM, then average_weight() sets the weight of the average again.
    post_refine_bm_margin <- 0.01  # = calibrate_gates() cal_min_rel_gain / 2
    add_average <- safety_floor && use_average_weight()
    for (tm in trait_map) {
      lc <- tm$latent_cols
      if (length(gated_latent_cols) > 0L && any(lc %in% gated_latent_cols)) next
      is_cont <- tm$type %in% c("continuous", "count", "ordinal", "proportion")
      is_disc <- tm$type %in% c("binary", "categorical", "zi_count")
      if (!is_cont && !is_disc) next  # multi_proportion: skipped by design
      rows <- which(val_mask_cal[, lc[1]] & !is.na(X_truth_r[, lc[1]]))
      if (length(rows) == 0L) next
      w_tm <- c(calibrated_gates_list$r_cal_bm[lc[1]],
                calibrated_gates_list$r_cal_gnn[lc[1]],
                calibrated_gates_list$r_cal_mean[lc[1]])
      if (w_tm[2] == 0) next  # gate already closed; corners are refine-invariant
      cell_loss <- function(g, cells = TRUE) {
        compute_corner_loss(
          g, rows, tm, mu_cal, delta_cal, X_truth_r,
          safety_floor = safety_floor,
          mean_baseline_per_col = mean_baseline_per_col,
          fixed_cal = fixed_cal, cells = cells
        )
      }
      corner_loss <- function(g) {
        out <- cell_loss(g, cells = FALSE)
        if (is.finite(out)) out else Inf
      }
      w_old <- w_tm
      if (add_average) w_tm <- c(w_tm[1:2] / sum(w_tm[1:2]), 0)
      lb    <- corner_loss(w_tm)
      lm_bm <- corner_loss(if (safety_floor) c(1, 0, 0) else 0)
      lm_mn <- if (safety_floor && !add_average) corner_loss(c(0, 0, 1)) else Inf
      bm_threshold <- if (is_cont) lm_bm * (1 + post_refine_bm_margin) else lm_bm + 1e-12
      lost <- lb > bm_threshold || lb > lm_mn + 1e-12 * min(1, lm_bm)
      # On ties, BM wins via `<=` (same rule as calibrate_gates()).
      w_new <- if (!lost) w_tm else if (lm_bm <= lm_mn) c(1, 0, 0) else c(0, 0, 1)
      if (add_average) {
        m <- average_weight(tm$type, w_new[1:2], cell_loss)
        w_new <- c((1 - m) * w_new[1:2], m)
      }
      if (lost || !identical(w_new, w_old)) {
        calibrated_gates_list$r_cal_bm[lc]   <- w_new[1]
        calibrated_gates_list$r_cal_gnn[lc]  <- w_new[2]
        calibrated_gates_list$r_cal_mean[lc] <- w_new[3]
        calibrated_gates[lc] <- w_new[2]
        if (verbose && lost) {
          message(sprintf(
            "Post-refine floor (#157): trait %s blend lost to %s on the refined val surface (%.4g > %.4g); gate closed.",
            tm$name, if (lm_bm <= lm_mn) "pure BM" else "pure MEAN", lb,
            min(lm_bm, lm_mn)))
        }
      }
    }
  }

  # The networks have no gate of their own; show the calibrated one.
  network_error <- NULL
  held_out <- NULL
  conformal_per_se <- NULL
  if (columns && !is.null(calibrated_gates)) {
    torch::with_no_grad({
      model$res_raw$copy_(torch::torch_tensor(
        stats::qlogis(pmin(calibrated_gates / gate_cap, 1)),
        dtype = torch::torch_float(), device = device))
    })
    w <- function(x) matrix(x, n, p, byrow = TRUE)
    blend <- w(calibrated_gates_list$r_cal_bm) * mu_cal +
      w(calibrated_gates_list$r_cal_gnn) * delta_cal +
      w(calibrated_gates_list$r_cal_mean * mean_vec_cal)
    # Error of the blend at cells the networks never saw. Random draws use it
    # where the gate is open: the baseline SD says nothing about it.
    e2 <- (X_truth_r - blend)^2
    e2[!val_mask_conf] <- NA
    network_error <- sqrt(colMeans(e2, na.rm = TRUE))
    has_logit <- unlist(lapply(trait_map, function(tm) {
      if (tm$type %in% c("binary", "categorical")) tm$latent_cols else
        if (identical(tm$type, "zi_count")) tm$latent_cols[1L]
    }))
    network_error[has_logit] <- NA
    network_error[calibrated_gates == 0 | !is.finite(network_error)] <- NA
    # (for the intervals of an average of several fits, see .fit_gnn_average())
    held_out <- list(pred = blend, cells = val_mask_conf, se = SE_train)
    if (!multi_obs) {
      conformal_per_se <- .conformal_per_se(trait_map, X_truth_r - blend, SE_train, val_mask_conf,
                                            baseline_full$path)
    }
    if (has_val) {
      blend[!val_cells] <- 0
      best_val <- composite_val_loss(
        torch::torch_tensor(blend, dtype = torch::torch_float(), device = device),
        t_truth_safe, t_val, trait_map)
    }
  }

  # ---- Conformal prediction scores (validation set) -----------------------
  conformal_scores <- NULL
  # (With network = "columns" the training cells left out in turn serve too, so
  # missing_frac = 0 also gives intervals.)
  if ((has_val || columns) && has_trait_map && !is.null(calibrated_gates)) {
    gpu_mem_checkpoint("entering compute_conformal_scores")
    conformal_scores <- compute_conformal_scores(
      trait_map        = trait_map,
      calibrated_gates = calibrated_gates,
      mu_cal           = mu_cal,
      delta_cal        = delta_cal,
      r_cal_bm         = calibrated_gates_list$r_cal_bm,
      r_cal_gnn        = calibrated_gates_list$r_cal_gnn,
      r_cal_mean       = calibrated_gates_list$r_cal_mean,
      mean_baseline_per_col = mean_baseline_per_col,
      fixed_cal        = fixed_cal,
      X_truth_r        = X_truth_r,
      val_mask_mat     = val_mask_conf,
      method           = conformal_method,
      bootstrap_B      = conformal_bootstrap_B,
      # Mondrian-only; ignored by compute_conformal_scores() for other
      # methods. D_sq is species-level and multi_obs is blocked above, so
      # M_obs_mat (also species-level here) lines up with it directly.
      D_sq             = graph$D_sq,
      obs_mask_mat     = M_obs_mat,
      verbose          = verbose
    )
  }
  if (!is.null(conformal_scores)) {
    conformal_scores <- .drop_few(conformal_scores, data$X_scaled, trait_map, splits)
  }
  conformal_mondrian <- if (identical(conformal_method, "mondrian")) {
    attr(conformal_scores, "mondrian")
  } else {
    NULL
  }

  # ---- Final test predictions ------------------------------------------------
  # Refined and blended as in predict(), with the held-out cells hidden. The
  # test loss is computed from them once probabilities have been rescaled.
  test_pred <- NULL
  if (!is.null(splits) && length(splits$test_idx) > 0L) {
    model$eval()
    weights <- if (!is.null(calibrated_gates_list)) {
      lapply(list(bm = calibrated_gates_list$r_cal_bm,
                  gnn = calibrated_gates_list$r_cal_gnn,
                  mean = calibrated_gates_list$r_cal_mean,
                  mean_baseline = mean_vec_cal),
             function(w) torch::torch_tensor(as.numeric(w),
                                             dtype = torch::torch_float(),
                                             device = device)$unsqueeze(1L))
    }
    refined_test <- pigauto_refine_forward(
      model = model, X_init = t_X_eval, t_coords = t_coords, t_adj = t_adj,
      t_obs_to_sp = t_obs_to_sp, t_D_sq = t_D_sq, t_MU = t_MU,
      t_covariates = t_covariates, pin_mask = t_M_obs,
      refine_steps = refine_steps, device = device,
      blend = if (is.null(weights)) "learned_rs" else "calibrated",
      t_w_bm = weights$bm, t_w_gnn = weights$gnn, t_w_mean = weights$mean,
      t_mean_baseline = weights$mean_baseline
    )
    test_pred <- as.matrix(refined_test$pred$cpu())
    if (columns && length(test_adjust) && !is.null(weights)) {
      # Each test cell with the network that never saw it.
      w_gnn <- calibrated_gates_list$r_cal_gnn[(cells - 1L) %/% n + 1L]
      test_pred[cells] <- test_pred[cells] +
        ifelse(w_gnn == 0, 0, w_gnn * (MU[cells] + test_adjust - refined_test$delta_mat[cells]))
    }
    rm(refined_test, weights)
  }

  # ---- Build result object ---------------------------------------------------
  model_config <- list(
    hidden_dim             = hidden_dim,
    k_eigen                = k_eigen,
    n_gnn_layers           = n_gnn_layers,
    gate_cap               = gate_cap,
    use_attention          = use_attention,
    use_transformer_blocks = use_transformer_blocks,
    n_heads                = as.integer(n_heads),
    ffn_mult               = as.integer(ffn_mult),
    use_trait_attention    = isTRUE(use_trait_attention),
    n_trait_heads          = as.integer(n_trait_heads),
    trait_embed_dim        = as.integer(trait_embed_dim),
    lambda_mode            = lambda_mode,
    discrete_lambda      = discrete_lambda,
    # fit_baseline() returns these (NULL only for baselines built before the
    # lambda fields existed). They come from the baseline that fills the table:
    # `baseline_full` with network = "columns", else `baseline` (see
    # predict.pigauto_fit).
    lambda_per_trait       = (if (columns) baseline_full$lambda_per_trait) %||%
      baseline$lambda_per_trait %||% NULL,
    lambda_block           = (if (columns) baseline_full$lambda_block) %||%
      baseline$lambda_block %||% NULL,
    predict_method_used    = baseline$predict_method_used %||% NULL,
    predict_method_by_trait = baseline$predict_method_by_trait %||% NULL,
    # S5c required change 1: per-trait validation-cell counts recording
    # which cells chose the route ("auto" only).
    route_val_n            = baseline$route_val_n %||% NULL,
    score_val_n            = baseline$score_val_n %||% NULL,
    joint_solver           = joint_solver,
    joint_refine_iter      = joint_refine_iter,
    dropout                = dropout,
    refine_steps           = refine_steps,
    cal_refine_steps       = as.integer(refine_steps),
    train_mask_heldout     = TRUE,
    cov_dim                = cov_dim,
    input_dim              = p,
    per_column_rs          = TRUE,
    n_user_cov             = n_user_cov,
    seed                   = if (is.null(seed)) NULL else as.integer(seed),
    gnn                    = TRUE,
    network                = network,
    n_nets                 = if (columns) length(column_fit$nets) else NULL,
    column_order           = if (columns) column_order else NULL,
    covariate_order        = if (columns) covariate_order else NULL,
    test_adjust            = if (columns && length(test_adjust) && has_trait_map) test_adjust else NULL,
    network_error          = if (columns) network_error else NULL,
    held_out               = held_out
  )

  # Move model state to CPU before returning. Otherwise the returned
  # fit object holds GPU tensor references and the training-time
  # activations / optimizer state cannot be released by torch's CUDA
  # caching allocator. At n >= 5000 this keeps ~40 GB live on GPU, and
  # the downstream predict() path then OOMs on any card < 80 GB. See
  # GPU bundle jobs 4741993/4741994/4742888/4742889 on 2026-04-21 for
  # the Vulcan L40S reproducer.
  gpu_mem_checkpoint("before state_dict CPU move")
  model_state_cpu <- lapply(model$state_dict(),
                             function(t) t$detach()$cpu())
  gpu_mem_checkpoint("after state_dict CPU move (before rm + empty_cache)")

  # Drop all local GPU tensor refs, then force torch's caching
  # allocator to reclaim by calling cuda_empty_cache().  R's `rm`
  # removes the bindings; the underlying tensors become unreachable
  # and torch can release them at the next empty_cache() call.
  local_gpu_tensors <- grep("^t_", ls(), value = TRUE)
  if (length(local_gpu_tensors)) rm(list = local_gpu_tensors)
  rm(model)
  invisible(gc(full = TRUE, verbose = FALSE))
  if (torch::cuda_is_available()) {
    try(torch::cuda_empty_cache(), silent = TRUE)
  }
  gpu_mem_checkpoint("end of fit_pigauto (after rm + gc + empty_cache)")

  # Backward-compat: store val_rmse and test_rmse names
  if (columns && !is.null(calibrated_gates)) {
    .warn_curved(data, tree, baseline_full$joint_latent$lambda, calibrated_gates_list$r_cal_gnn)
  }
  fit <- .pigauto_add_probability_calibration(build_pigauto_fit(
    model_state    = model_state_cpu,
    model_config   = model_config,
    graph          = graph,
    baseline       = baseline,
    baseline_full  = baseline_full,
    norm           = list(
      means         = data$means,
      sds           = data$sds,
      log_transform = data$log_transform
    ),
    species_names  = data$species_names,
    obs_species    = data$obs_species,
    obs_to_species = data$obs_to_species,
    # Phase G' (2026-05-01): retain X_scaled so predict.pigauto_fit
    # can recover original-units observed values for PMM
    # (match_observed = "pmm").  The matrix is n_obs x p_latent with
    # NA at originally-missing cells; PMM uses non-NA cells as the
    # donor pool.  Adds ~8 * n_obs * p_latent bytes to the fit object;
    # at AVONET full (n=10k, p~7) that's ~600 KB -- negligible.
    X_scaled       = data$X_scaled,
    n_species      = n_species,
    n_obs          = n_obs,
    multi_obs      = multi_obs,
    trait_names    = data$trait_names,
    latent_names   = data$latent_names,
    trait_map      = trait_map,
    splits         = splits,
    history        = history,
    val_rmse         = if (is.finite(best_val)) best_val else NA_real_,
    test_rmse        = NA_real_,
    calibrated_gates = calibrated_gates,
    r_cal      = if (!is.null(calibrated_gates_list))
                   calibrated_gates_list$r_cal_gnn else NULL,
    r_cal_bm   = if (!is.null(calibrated_gates_list))
                   calibrated_gates_list$r_cal_bm  else NULL,
    r_cal_gnn  = if (!is.null(calibrated_gates_list))
                   calibrated_gates_list$r_cal_gnn else NULL,
    r_cal_mean = if (!is.null(calibrated_gates_list))
                   calibrated_gates_list$r_cal_mean else NULL,
    mean_baseline_per_col  = mean_baseline_per_col,
    safety_floor           = safety_floor,
    phylo_signal_per_trait = phylo_signal_per_trait,
    phylo_gate_triggered   = phylo_gate_triggered,
    phylo_signal_method    = phylo_signal_method,
    phylo_signal_threshold = phylo_signal_threshold,
    conformal_scores   = conformal_scores,
    conformal_method   = conformal_method,
    conformal_mondrian = conformal_mondrian,
    interval_method    = interval_method,
    interval_requested = interval_requested,
    conformal_per_se   = conformal_per_se,
    covariates       = data$covariates,
    cov_means        = data$cov_means,
    cov_sds          = data$cov_sds,
    cov_names        = data$cov_names
  ), calibrate_probabilities)
  if (!is.null(test_pred)) fit$test_rmse <- .pigauto_test_loss(test_pred, fit)
  fit
}

# TRUE when a baseline was fitted to values that `splits` hides: by its own record or,
# without one, when it returns every hidden value of a numeric trait exactly.
.baseline_saw_holdout <- function(baseline, data, splits) {
  X <- data$X_scaled
  hidden <- c(splits$val_idx, splits$test_idx)
  if (!length(hidden)) return(FALSE)
  trained <- attr(baseline, "trained_cells")
  # (a baseline saved by an earlier development version names the hidden cells)
  if (is.null(trained) && !is.null(attr(baseline, "hidden_cells"))) {
    trained <- setdiff(which(!is.na(X)), attr(baseline, "hidden_cells"))
  }
  if (!is.null(trained)) return(any(hidden %in% trained))
  if (!identical(dim(baseline$mu), dim(X))) return(FALSE)
  for (tm in data$trait_map) {
    if (!tm$type %in% c("continuous", "count", "proportion")) next
    i <- hidden[(hidden - 1L) %/% nrow(X) + 1L == tm$latent_cols]
    if (length(unique(X[i])) > 1L &&
        isTRUE(all(abs(baseline$mu[i] - X[i]) < 1e-8 * stats::sd(X[i])))) return(TRUE)
  }
  FALSE
}

# A supplied baseline in the order of the data: species and latent columns are
# matched by name where its matrices have names, else they keep their position.
# `several_rows`: the data have several rows per species, `cells_per_column` in all.
.match_baseline <- function(baseline, species, latent, label,
                            cells_per_column = length(species), several_rows = FALSE,
                            rows = NULL) {
  mu <- baseline$mu
  if (!is.matrix(mu)) return(baseline)
  ord <- function(have, want, part, what) {
    if (is.null(have) || is.null(want) || identical(have, want)) return(NULL)
    if (length(have) != length(want) || anyDuplicated(have) || !setequal(have, want)) {
      some <- function(x) if (length(x)) paste(utils::head(x, 5L), collapse = ", ") else "none"
      stop("The ", what, " names of `", label, "$", part, "` do not match the data. Missing: ",
           some(setdiff(want, have)), ". Not in the data: ", some(setdiff(have, want)), ".",
           call. = FALSE)
    }
    match(want, have)
  }
  sp <- rownames(mu); lat <- colnames(mu)
  if (several_rows && !is.null(ord(sp, species, "mu", "species")) &&
      (any(startsWith(names(baseline), "row_") & lengths(baseline) > 0L) ||
       length(baseline$score_val_idx) || !is.null(attr(baseline, "trained_cells")) ||
       !is.null(attr(baseline, "hidden_cells")))) {
    stop("`", label, "` has the species in another order than the data. With several rows per species, ",
         "its values for single rows cannot be matched by name. Fit it with this data object: ",
         "fit_baseline(data, tree).", call. = FALSE)
  }
  # (`rows` is NULL when the fit does not keep its table)
  from <- attr(baseline, "cell_order")
  if (!is.null(from) && (!several_rows || !is.null(rows)) &&
      (several_rows == is.null(from$rows) || (several_rows && !.same_rows(from$rows, rows)))) {
    stop("`", label, "` was fitted to a table with other rows, or with the rows in another order. ",
         "Fit it with this data object: fit_baseline(data, tree).", call. = FALSE)
  }
  for (part in c("mu", "se", "se_model", "class_shift", "row_shift", "row_se", "row_se_model", "row_class_shift")) {
    m <- baseline[[part]]
    if (!is.matrix(m)) next
    # `mu` and `se` go by their own names only. The other parts come from
    # fit_baseline(); it leaves some without names, in the order of `mu`.
    own <- part %in% c("mu", "se")
    j <- ord(colnames(m) %||% if (!own) lat, latent, part, "column")
    if (!is.null(j)) m <- m[, j, drop = FALSE]
    # (the last three have one row for each row of the data)
    i <- if (!startsWith(part, "row_")) ord(rownames(m) %||% if (!own) sp, species, part, "species")
    if (!is.null(i)) m <- m[i, , drop = FALSE]
    baseline[[part]] <- m
  }
  for (part in c("lambda_per_trait", "covariates_used")) {
    v <- baseline[[part]]
    if (length(v) != length(latent)) next
    nm <- names(v)
    j <- if (setequal(nm, latent)) match(latent, nm) else ord(lat, latent, "mu", "column")
    if (is.null(j)) next
    v[] <- v[j]
    names(v) <- nm[j]
    baseline[[part]] <- v
  }
  # Positions of cells, stored for the order in which the baseline was fitted.
  fitted <- attr(baseline, "cell_order") %||% list(species = sp, latent = lat)
  i <- ord(fitted$species, species, "mu", "species")
  j <- ord(fitted$latent, latent, "mu", "column")
  if (is.null(i) && is.null(j)) return(baseline)
  attr(baseline, "cell_order") <- list(species = species, latent = latent, rows = fitted$rows)
  cells <- function(at) {
    if (is.null(at)) return(at)
    n <- cells_per_column
    row <- (at - 1L) %% n + 1L; col <- (at - 1L) %/% n + 1L
    # (with several rows per species, `i` is NULL when there are cells)
    if (!is.null(i)) row <- match(row, i)
    if (!is.null(j)) col <- match(col, j)
    as.integer((col - 1L) * n + row)
  }
  baseline$score_val_idx <- cells(baseline$score_val_idx)
  for (a in c("trained_cells", "hidden_cells")) attr(baseline, a) <- cells(attr(baseline, a))
  baseline
}

# The value at which the gate of every latent column starts.
.gate_start <- function(trait_map, p) {
  start <- rep(0.135, p)
  for (tm in trait_map) {
    if (tm$type %in% c("binary", "categorical", "ordinal")) start[tm$latent_cols] <- 0.10
    # (the size of a zero-inflated count starts like a count)
    if (tm$type == "zi_count") start[tm$latent_cols[1L]] <- 0.10
  }
  start
}

.check_gnn_fits <- function(gnn_fits, gnn, conformal_split_val) {
  gnn_fits <- .check_positive_integer(gnn_fits, "gnn_fits")
  if (gnn_fits > 1L && isFALSE(gnn)) {
    message("`gnn_fits` is the number of neural networks to average, so it has no ",
            "effect with gnn = FALSE.")
    gnn_fits <- 1L
  }
  if (gnn_fits > 1L && isTRUE(conformal_split_val)) {
    stop("'gnn_fits' above 1 cannot be combined with conformal_split_val = TRUE: ",
         "each network would split the validation cells in its own way.", call. = FALSE)
  }
  gnn_fits
}

# The networks were trained on the test cells. When test cells are scored, the
# adjustment by the network that never saw the cell replaces theirs.
.use_test_adjust <- function(delta, MU, test_idx, adjust) {
  if (!length(test_idx)) return(delta)
  own <- matrix(FALSE, nrow(MU), ncol(MU))
  own[test_idx] <- TRUE
  honest <- MU
  honest[test_idx] <- MU[test_idx] + adjust
  torch::torch_where(
    torch::torch_tensor(own, dtype = torch::torch_bool(), device = delta$device),
    torch::torch_tensor(honest, dtype = torch::torch_float(),
                        device = delta$device),
    delta)
}

# Epochs when the caller gives none. The column network overfits past 500.
.default_epochs <- function(network, legacy) {
  if (identical(network, "legacy")) legacy else 500L
}

.has_covariates <- function(covariates) {
  !is.null(covariates) && NCOL(covariates) > 0L
}

# ---------------------------------------------------------------------------
# build_pigauto_fit()
# ---------------------------------------------------------------------------
#
# Assembles the pigauto_fit S3 object. Factored out of fit_pigauto() (S1,
# docs/dev-log/arc/2026-09-18-gnn-off-contract.md) so the GNN-on training
# path and the gnn = FALSE pure-baseline path build the SAME slot list and
# cannot drift apart. Not exported; a thin, side-effect-free `structure()`
# wrapper -- see fit_pigauto()'s roxygen for what each slot means.
build_pigauto_fit <- function(
    model_state, model_config, graph, baseline, baseline_full,
    norm, species_names, obs_species, obs_to_species, X_scaled,
    n_species, n_obs, multi_obs, trait_names, latent_names, trait_map,
    splits, history, val_rmse, test_rmse,
    calibrated_gates, r_cal, r_cal_bm, r_cal_gnn, r_cal_mean,
    mean_baseline_per_col, safety_floor,
    phylo_signal_per_trait, phylo_gate_triggered, phylo_signal_method,
    phylo_signal_threshold,
    conformal_scores, conformal_method, conformal_mondrian, interval_method,
    interval_requested, covariates, cov_means, cov_sds, cov_names,
    conformal_per_se = NULL
) {
  structure(
    list(
      model_state    = model_state,
      model_config   = model_config,
      graph          = graph,
      baseline       = baseline,
      baseline_full  = baseline_full,
      norm           = norm,
      species_names  = species_names,
      obs_species    = obs_species,
      obs_to_species = obs_to_species,
      X_scaled       = X_scaled,
      n_species      = n_species,
      n_obs          = n_obs,
      multi_obs      = multi_obs,
      trait_names    = trait_names,
      latent_names   = latent_names,
      trait_map      = trait_map,
      splits         = splits,
      history        = history,
      val_rmse         = val_rmse,
      test_rmse        = test_rmse,
      calibrated_gates = calibrated_gates,
      r_cal      = r_cal,
      r_cal_bm   = r_cal_bm,
      r_cal_gnn  = r_cal_gnn,
      r_cal_mean = r_cal_mean,
      mean_baseline_per_col  = mean_baseline_per_col,
      safety_floor           = safety_floor,
      phylo_signal_per_trait = phylo_signal_per_trait,
      phylo_gate_triggered   = phylo_gate_triggered,
      phylo_signal_method    = phylo_signal_method,
      phylo_signal_threshold = phylo_signal_threshold,
      conformal_scores   = conformal_scores,
      conformal_method   = conformal_method,
      conformal_mondrian = conformal_mondrian,
      interval_method    = interval_method,
      interval_requested = interval_requested,
      conformal_per_se   = conformal_per_se,
      covariates       = covariates,
      cov_means        = cov_means,
      cov_sds          = cov_sds,
      cov_names        = cov_names
    ),
    class = "pigauto_fit"
  )
}

# ---------------------------------------------------------------------------
# .pigauto_calibration_val_idx()
# ---------------------------------------------------------------------------
#
# S5c (rose-review.md required change 1): under predict_method = "auto"
# with real validation cells, `baseline` (fit_baseline()'s "auto" fit) has
# already split each trait's validation cells into a ROUTE half (used only
# to choose that trait's route) and a SCORE half
# (`baseline$score_val_idx`). Gate calibration and conformal scoring must
# use the SCORE half, not the full validation set -- otherwise the same
# cells that picked the route also calibrate the gate and score the
# conformal residuals, making those residuals optimistic (the mechanism
# the review's finding 1 measured as undercoverage at lambda = 1, small
# n). Under an explicit "exact"/"per_column" request (no routing decision
# was made) this returns the full validation set unchanged, matching
# pre-S5c behaviour exactly.
#
# @param splits list (output of make_missing_splits()) or NULL.
# @param baseline list, fit_baseline()'s return value.
# @param predict_method character, the top-level resolved request ("auto",
#   "exact", or "per_column").
# @return integer vector of linear indices into the n_obs x p_latent
#   matrix (same format as `splits$val_idx`).
.pigauto_calibration_val_idx <- function(splits, baseline, predict_method) {
  if (identical(predict_method, "auto") && !is.null(baseline$score_val_idx) &&
      all(baseline$score_val_idx %in% splits$val_idx)) {
    return(baseline$score_val_idx)
  }
  splits$val_idx
}

# ---------------------------------------------------------------------------
# split_val_cal_conf()
# ---------------------------------------------------------------------------
#
# Splits val-set cells into a CALIBRATION half (used by calibrate_gates() to
# pick per-trait blend weights) and a CONFORMAL half (used by
# compute_conformal_scores() to estimate residual quantiles) -- C.3
# (Opus 2026-04-28); the rationale is at the call site in fit_pigauto().
# Factored out (S1,
# docs/dev-log/arc/2026-09-18-gnn-off-contract.md) so the GNN-on and
# gnn = FALSE paths share the identical halving logic. Not exported.
#
# @param val_mask_mat logical n x p matrix, TRUE = val cell.
# @param conformal_split_val logical; FALSE returns both halves equal to
#   val_mask_mat (legacy shared-data behaviour).
# @param min_val_cells integer; a column is only split when it has at least
#   `2 * min_val_cells` val cells -- below that, both halves get the full
#   val set for that column (see fit_pigauto()'s roxygen for why).
# @param seed optional integer; seeds the random half-A/half-B assignment
#   (via `seed + 23L`), matching fit_pigauto()'s prior inline behaviour.
# @param trait_map optional trait map; zi_count's magnitude column reuses the
#   gate column's split so calibration and conformal rows stay disjoint.
# @return list(val_mask_cal, val_mask_conf), each an n x p logical matrix.
split_val_cal_conf <- function(val_mask_mat, conformal_split_val,
                                min_val_cells, seed, trait_map = NULL) {
  n <- nrow(val_mask_mat)
  p <- ncol(val_mask_mat)
  if (!isTRUE(conformal_split_val)) {
    return(list(val_mask_cal = val_mask_mat, val_mask_conf = val_mask_mat))
  }
  if (!is.null(seed)) set.seed(.offset_seed(seed, 23L))
  val_mask_cal    <- matrix(FALSE, n, p)
  val_mask_conf   <- matrix(FALSE, n, p)
  split_threshold <- max(2L, 2L * as.integer(min_val_cells))   # (one cell cannot be split)
  for (jcol in seq_len(p)) {
    idx_j <- which(val_mask_mat[, jcol])
    n_j   <- length(idx_j)
    if (n_j == 0L) next
    if (n_j < split_threshold) {
      # Below threshold: do not split -- both halves get the full val
      # cells.  Documented downside: conformal scores for this column
      # are post-selected on the gate calibration cells, undercovering
      # by an amount bounded by the size of the gate-grid search
      # (small in practice).
      val_mask_cal[idx_j, jcol]  <- TRUE
      val_mask_conf[idx_j, jcol] <- TRUE
      next
    }
    cal_n   <- ceiling(n_j / 2)
    cal_idx <- .pick(idx_j, cal_n)
    val_mask_cal[cal_idx, jcol]                  <- TRUE
    val_mask_conf[setdiff(idx_j, cal_idx), jcol] <- TRUE
  }
  # zi_count: calibrate_gates() reads the gate column and
  # compute_conformal_scores() reads the magnitude column. Give both the
  # gate column's split so the two halves stay disjoint.
  for (tm in trait_map) {
    if (identical(tm$type, "zi_count")) {
      val_mask_cal[, tm$latent_cols[2L]]  <- val_mask_cal[, tm$latent_cols[1L]]
      val_mask_conf[, tm$latent_cols[2L]] <- val_mask_conf[, tm$latent_cols[1L]]
    }
  }
  list(val_mask_cal = val_mask_cal, val_mask_conf = val_mask_conf)
}

# ---------------------------------------------------------------------------
# compute_safety_floor_means()
# ---------------------------------------------------------------------------
#
# Per-latent-column grand mean on training-observed cells only (excludes
# val + test hold-out), used as the safety-floor MEAN corner in
# calibrate_gates(). Works in both single-obs and multi-obs mode
# (data$X_scaled is obs-level either way). Factored out (S1,
# docs/dev-log/arc/2026-09-18-gnn-off-contract.md) so the GNN-on and
# gnn = FALSE paths share the identical computation. Not exported.
#
# @param data pigauto_data object (for X_scaled and trait_map).
# @param val_mask_mat logical n x p matrix, TRUE = val cell.
# @param splits list (output of make_missing_splits()) or NULL.
# @param safety_floor logical; FALSE returns NULL (no MEAN corner).
# @return numeric vector length p (names = latent column names), or NULL.
compute_safety_floor_means <- function(data, val_mask_mat, splits,
                                        safety_floor) {
  if (!safety_floor) return(NULL)
  p         <- ncol(data$X_scaled)
  mb        <- numeric(p)
  latent_nm <- colnames(data$X_scaled)
  if (!is.null(latent_nm)) names(mb) <- latent_nm

  # Build per-column trait-type lookup by walking trait_map.
  # multi_proportion CLR columns are treated as "continuous" on the latent
  # scale (each component is a z-scored CLR value).
  col_type <- character(p)
  for (tm_entry in data$trait_map) {
    for (idx in seq_along(tm_entry$latent_cols)) {
      lc <- tm_entry$latent_cols[idx]
      col_type[lc] <- if (tm_entry$type == "zi_count") {
        if (idx == 1L) "binary" else "zi_mag"
      } else if (tm_entry$type == "multi_proportion") {
        "continuous"
      } else {
        tm_entry$type
      }
    }
  }

  # Build test mask to exclude test cells (val already in val_mask_mat).
  n <- nrow(data$X_scaled)
  test_mask_mat_sf <- matrix(FALSE, n, p)
  if (!is.null(splits) && length(splits$test_idx) > 0L) {
    test_mask_mat_sf[splits$test_idx] <- TRUE
  }
  # Training-observed = not val, not test, not NA.
  train_mask_mat <- !val_mask_mat & !test_mask_mat_sf & !is.na(data$X_scaled)

  for (j in seq_len(p)) {
    mb[j] <- mean_baseline_scalar(
      x_col      = data$X_scaled[, j],
      train_mask = train_mask_mat[, j],
      trait_type = col_type[j]
    )
  }
  # Guard: replace any NA that slipped through with 0 (e.g. columns with
  # no training observations at all -- degenerate but possible).
  mb[is.na(mb)] <- 0
  mb
}


# Put the position-indexed parts of a phylogenetic graph (adj, coords, D_sq)
# in the species order of the preprocessed data. They follow tree$tip.label,
# which differs when the tree passed to fit_pigauto() lists the same tips in
# another order than the tree given to preprocess_traits(). The distance
# matrices carry the graph's own tip names, so a supplied or cached graph is
# read in its own order. Only a graph without any names is taken to follow
# `tree`. D and R_phy are used by name elsewhere.
.align_graph_to_species <- function(graph, tree, species_names) {
  tips <- rownames(graph$adj) %||% rownames(graph$D_sq) %||%
    rownames(graph$D) %||% rownames(graph$R_phy) %||% tree$tip.label
  if (is.null(species_names) || identical(tips, species_names) ||
      length(tips) != length(species_names)) {
    return(graph)
  }
  ord <- match(species_names, tips)
  if (anyNA(ord)) return(graph)
  graph$adj    <- graph$adj[ord, ord, drop = FALSE]
  graph$coords <- graph$coords[ord, , drop = FALSE]
  if (!is.null(graph$D_sq)) graph$D_sq <- graph$D_sq[ord, ord, drop = FALSE]
  graph
}
