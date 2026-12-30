#' Fit a pigauto model (a step of impute())
#'
#' `fit_pigauto()` fits the model that fills gaps, from data that [preprocess_traits()] prepared. Most users do not
#' need it: [impute()] runs all steps in one call. Use it to hide cells of your own choice, supply a baseline, or
#' set the network. Then fill the gaps with [predict()][predict.pigauto_fit].
#'
#' By default the fit is the baseline alone (`gnn = FALSE`): one joint model of all traits (see "One joint model
#' for all traits" in [impute()]; [fit_baseline()] says which traits it cannot take). `gnn = TRUE` adds a neural
#' network.
#'
#' @param data object of class `"pigauto_data"`, from [preprocess_traits()].
#' @param tree object of class `"phylo"`, the tree used in `data`.
#' @param splits list from [make_missing_splits()], or `NULL` (default). The held-out cells that score and
#'   calibrate the fit. In splits of your own, hold out all latent columns of a categorical, `zi_count` or
#'   `multi_proportion` trait together, or the split is refused.
#' @param graph `NULL` (default): only the parts that the network reads are made (none for `network = "columns"`
#'   without graph layers), and the fit keeps only those. Or the output of the deprecated [build_phylo_graph()].
#' @param baseline output of [fit_baseline()], or `NULL` (default). Its species and latent columns are matched
#'   to `data` by name when its matrices have names (names that do not match are an error), else by position. With
#'   several rows per species it must have the species and rows in the order of `data`: fit it to the same table.
#' @param baseline_full output of [fit_baseline()] with `splits = NULL`, or `NULL` (default: made here). The
#'   baseline fitted to all measured cells, which [predict()][predict.pigauto_fit] uses for ordinary
#'   predictions. Every score uses the held-out `baseline`. It is never used for training, and not used with
#'   `gnn = TRUE` and `network = "legacy"`.
#' @param gnn logical. `FALSE` (default): no network is built or trained, and there are no `torch::` calls; the
#'   fit is the baseline, optionally re-weighted against the trait mean (`safety_floor`, `phylo_signal_gate`; the
#'   network's weight goes to the baseline; with both `FALSE` it is the pure statistical model).
#'   `conformal_method = "mondrian"` is then an error. Without `splits` the fit is pure baseline and has no
#'   conformal scores. `TRUE` trains the network. The joint model and the network both use `covariates`
#'   (`network = "legacy"` also in an additive fixed-effect term).
#' @param gate_cap numeric (default `0.8`): upper limit of the weight of the network. With `gnn = TRUE` above 0
#'   and at most 1; with `network = "legacy"` also above the starting weights (0.10 for yes/no, class and ordered
#'   traits and the zero part of zero-inflated counts, 0.135 for others).
#' @param network character: which network is trained. `"columns"` (default), see "The network". `"legacy"` is the
#'   network of version 0.13.0 and earlier, whose inputs contain the target through the baseline mean;
#'   **deprecated**: it warns with `gnn = TRUE` and will be removed. With `trait_model = "auto"` it also starts
#'   from the older model.
#' @param gnn_fits positive integer (default `1L`): how many networks to train and average with `gnn = TRUE`. See
#'   "Averaging several networks".
#' @param hidden_dim integer (default `64`): width of the hidden layers; with graph layers a multiple of
#'   `n_heads`.
#' @param n_gnn_layers integer or `NULL` (default): graph layers. `NULL` is 2 with `network = "legacy"`;
#'   with `"columns"`, 1 with several rows per species and 0 otherwise (the network reads the row itself and
#'   relatives enter through the baseline). With 300 species, one row each, a layer made the error slightly
#'   larger; with 1000 one layer made it 2 to 7% smaller and took 9 times as long, so `1` may be worth trying on
#'   large trees. Legacy layers are transformer blocks, or attention layers with their own gate if
#'   `use_transformer_blocks = FALSE`.
#' @param n_heads,ffn_mult integers (default `4`): attention heads and feed-forward width multiplier of each graph
#'   layer; no effect without one. Each head learns the width of a Gaussian distance bias (distances relative to
#'   the median, so branch length units do not matter). Legacy `n_heads` needs `use_transformer_blocks = TRUE`.
#' @param dropout numeric, or `NULL` (default): 0.1, or 0.3 for `"columns"` with several rows per species.
#' @param lr,weight_decay numeric: AdamW learning rate (`0.003`) and weight decay (`1e-4`).
#' @param epochs integer, or `NULL` (default): most training epochs, 500, or 3000 with `network = "legacy"`.
#' @param warmup_epochs integer (default `200`): linear warm-up of the learning rate, then a cosine decay to
#'   `1e-5`.
#' @param corruption_rate numeric (default `0.55`): share of values hidden in each epoch (the final share with a
#'   legacy ramp). `"columns"` hides one trait only in half of the rows.
#' @param lambda_shrink numeric (default `0.03`): penalty on the squared difference between the network output and
#'   the baseline.
#' @param eval_every integer (default `100`): record the training losses every N epochs; the legacy network also
#'   checks the validation cells then.
#' @param clip_norm numeric (default `1.0`): gradient clip norm.
#' @param gate_method character: how the weight of the network is chosen per trait (no effect with `gnn = FALSE`).
#'   `"cv_folds"` (default): `gate_cv_folds` fixed folds of the validation cells, median of the winners.
#'   `"median_splits"`: median over `gate_splits_B` random halves. `"single_split"`: one random half A / half B.
#' @param gate_splits_B integer (default `31`, odd) for `"median_splits"`.
#' @param gate_cv_folds integer (default `5`, at least 2) for `"cv_folds"`, at most the number of validation
#'   cells of a trait; with fewer than 2 a single split is used.
#' @param interval_method character: the rule for the 95% limits `interval_lower` and `interval_upper`.
#'   `"auto"` (default): the standard error where it is valid, else conformal. `"se"`: each gap gets the fill
#'   plus or minus 1.96 of its own SE on the model scale (log scale for a logged trait); wider with few measured
#'   relatives, and it assumes the evolutionary model is right. `"conformal"`: one width for all gaps of a trait,
#'   from held-out errors. See "Intervals from the standard error".
#' @param min_val_cells integer (default `20`): warn when a trait has fewer validation cells (for `"columns"`,
#'   training cells used for intervals count too). Aim for 20 to 30 per trait, by a higher `missing_frac` or
#'   more species. See "Calibration at small n".
#' @param calibrate_probabilities logical (default `FALSE`): rescale yes/no and class probabilities with one slope
#'   per trait fitted on the validation cells (at least 10, else unchanged). One prediction keeps its most likely
#'   class; averaging stochastic predictions can change it. It can help probabilities that are too close to
#'   uniform, but in simulations with one row per species it made the default ones slightly worse. Validation
#'   scores become optimistic, so judge calibration on separate holdouts. In [multi_impute()] it changes only the
#'   conformal diagnostic draws.
#' @param trait_model character: `"auto"` (default), `"joint"` or `"older"`; see [impute()]. With a `baseline`,
#'   `"auto"` follows the model that made it. **Deprecated:** asking for the older model; it warns once per
#'   session and will be removed.
#' @param seed optional integer that makes training and calibration repeatable; default `NULL` uses the current
#'   random numbers. On a graphics processor the network can differ a little between runs;
#'   `options(pigauto.device = "cpu")` avoids that.
#' @param verbose logical (default `TRUE`): print training progress.
#' @param threads The most threads the call asks for, or `NULL` (default); see [impute()].
#' @param multi_obs_aggregation,em_iterations,em_tol,em_offdiag Settings of the baseline, see [fit_baseline()].
#'   They apply to every baseline fitted here, so give those of a supplied `baseline`. The `em_` ones are for the
#'   older model; `em_iterations` above 0, or `"soft"` with several rows per species, selects it (deprecated).
#' @param lambda_mode,joint_solver,predict_method,joint_refine_iter Settings of the older model (deprecated).
#'   Leave them at their defaults; see [fit_baseline()].
#' @param safety_floor,phylo_signal_gate,phylo_signal_threshold,phylo_signal_method,discrete_lambda
#'   \[Deprecated\] As in [impute()]; leave them out. With `safety_floor = TRUE`, the average of a trait gets
#'   weight only if its loss on the validation cells is smaller than that of the model (see "Safety floor" in
#'   [impute()]); compositions are excluded and it does not promise anything for future data.
#' @param conformal_method,conformal_bootstrap_B,conformal_split_val \[Deprecated\] where each gap can have its
#'   own interval: then any value other than the default warns. `conformal_method = "split"` (default) takes the
#'   absolute error of rank \eqn{\lceil 0.95 (n + 1) \rceil}{ceiling(0.95 * (n + 1))} among the `n` validation
#'   cells (the largest with 38 or fewer); `"bootstrap"` averages it over `conformal_bootstrap_B` (`500`)
#'   resamples; `"mondrian"` scores near and far species separately (one row per species only; a small group
#'   uses `"split"`). `conformal_split_val = TRUE` (default `FALSE`) chooses the gate and estimates residuals on
#'   separate validation cells where there are enough. None of these certifies coverage.
#' @param k_eigen,use_attention,use_transformer_blocks,use_trait_attention,n_trait_heads,trait_embed_dim,corruption_start,corruption_ramp,refine_steps,lambda_gate,edge_dropout,patience
#'   \[Deprecated\] For `network = "legacy"` only; the default network ignores them. `k_eigen`: spectral features
#'   of the tree (`"auto"` scales with its size). `use_transformer_blocks` (`TRUE`): transformer blocks instead
#'   of attention layers. `use_attention` (`TRUE`): attention in the latter. `use_trait_attention` (`FALSE`):
#'   attention between the traits of a row, with `n_trait_heads` (`2`) heads and `trait_embed_dim` (`32`).
#'   `corruption_start` (`0.20`) and `corruption_ramp` (`500` epochs, `0` for fixed) raise the hidden share to
#'   `corruption_rate`. `refine_steps` (`8`): refinement steps, also used for calibration. `lambda_gate`
#'   (`0.01`): penalty that pushes gates to zero. `edge_dropout` (`0.1`): share of species links dropped per
#'   epoch with attention layers (with transformer blocks it only changes the random numbers). `patience`
#'   (`10`): early stopping.
#'
#' @details
#' A fill is \eqn{(1-r)\mu + r\delta}: \eqn{\mu} the baseline, \eqn{\delta} the baseline plus what the network
#' adds, and \eqn{r} a weight (gate) per latent column between 0 and `gate_cap`. With \eqn{r = 0} the fill is the
#' baseline. Losses: mean squared error for continuous, count, ordinal, proportion (and in centred log-ratio
#' space for compositions), binary cross-entropy for yes/no and the zero part of zero-inflated counts,
#' cross-entropy for classes. See
#' [The neural network](https://itchyshin.github.io/pigauto/articles/gnn-architecture.html).
#'
#' @section The network:
#' `network = "columns"` reads the measured columns of a row, traits and covariates alike, with a flag for which
#' traits are measured; the value being predicted is always hidden. The measured values are split into five folds,
#' and for each one baseline and one network are fitted without it. The mean of the five networks, added to the
#' baseline mean, fills the gaps. The gate is chosen on values the predicting network never saw and opens only if
#' the gain is more than one standard error. At a gap the networks may move a fill from the baseline by at most
#' 1.5 times the largest move seen at the left-out values, because they can go badly wrong outside the measured
#' range; [predict()][predict.pigauto_fit] marks such gaps (`beyond_range`) and widens their intervals if the
#' network has weight. Intervals use the validation cells, and for traits with fewer than 100 also the left-out
#' training cells. Final fills use the baseline refitted to all measured values. In [impute()] the test cells
#' train the networks too, and each is scored with the one network that did not see it, with all other held-out
#' cells hidden. In [cross_validate()] and in a direct call with `splits`, no network and no internal baseline
#' sees any test cell. The arguments listed as "legacy only" have no effect here.
#'
#' @section Intervals from the standard error:
#' In the joint model each gap can have its own interval for continuous traits, counts, proportions, ordered
#' classes and the size of a zero-heavy count, with one or several rows per species, also with covariates. In the
#' older model only for continuous traits with one row per species and no covariates. One width per trait remains
#' for `network = "legacy"`, other traits of the older model, traits without a valid SE, traits whose calibrated
#' prediction is not the baseline alone, and on request (also via `conformal_method` or `conformal_split_val`;
#' deprecated where each gap can have its own). `$interval_method` of the prediction, shown by `print()`, gives the
#' rule per trait. With one row per species a measured value has SE 0, so its interval has no width; with several
#' rows it is that of a further row with the same covariates (a row without SE gets the width of its trait). A gap
#' has no interval when neither rule works: no SE and too few held-out values (e.g., `missing_frac = 0`).
#'
#' In simulated tables of the joint model (100 or 300 species, 30% gaps) the SE intervals held 95 to 96% of hidden
#' counts, 91 to 96% of proportions, 93 to 96% of sizes of zero-heavy counts and 97 to 99.8% of ordered classes,
#' against 78 to 96%, 68 to 98%, 73 to 94% and 93 to 99.9% with one width. A whole-class interval nearly always
#' holds more than 95%. In the older model on the 300-bird data (four continuous traits, 30% hidden, 200 sets of
#' gaps of each kind), with scattered gaps `"se"` covered 96% and `"conformal"` 98%, with `"se"` about 40%
#' narrower; with whole groups missing, 92% against 69%.
#'
#' **SE intervals can still be too narrow.** For species far from measured relatives in those whole-group gaps
#' they covered 82% (`"conformal"` 46%); with lambda 1 and other groups missing per trait, 85% to 95%; when the
#' missing groups had evolved twice as fast, 81% (`"conformal"` 59%). Use [far_from_relatives()] to find such
#' species. The rule changes only the limits (and coverage in [cross_validate()] and [pigauto_report()]), not
#' fills, `$se`, conformal scores or the draws of [multi_impute()]. In [evaluate()], `interval_coverage_95` is for
#' the limits you get and `conformal_coverage_95` for the conformal score. The `coverage` column of
#' `cross_validate()$interval_coverage` is the share inside the limits, and `interval_method` the rule. Both rules
#' are centred on the prediction before `clamp_outliers` or `match_observed` change it.
#'
#' @section Intervals with the neural network:
#' With `gnn = TRUE` on the joint model, a trait without network weight has the fills of `gnn = FALSE` and, with
#' default settings and SE intervals, the same intervals (not with several rows per species and a yes/no,
#' ordered, unordered or zero-heavy trait: the model under the network has one value per species there). A trait
#' with weight gets at each gap the SE of the joint model times one conformal factor of error divided by SE over
#' the left-out values (`"conformal_se"`). This needs 20 such values and one row per species; otherwise one width
#' per trait. With several rows per species, rows of a species without any measured value of the trait get at
#' least the joint model's width (in 36 simulated tables the one width held only 84% of them; cautious: in 76
#' tables with weight these held about 98%). With `missing_frac = 0` the left-out training cells set the width.
#' Errors at the left-out values can be slightly too small (baselines were fitted to some of them; with yes/no,
#' ordered or class traits the covariances are not re-estimated).
#'
#' In simulated tables (28 settings, 200 tables each, 100 to 1,000 species) these intervals held 91.7% to 97.5%
#' with a curved relation, 94.5% to 95.9% with straight or none, and for the birds 95.5%, 91.2% and 93.3%
#' (scattered, gaps depending on a trait, whole groups; without the network 95.5%, 91.1%, 93.4%). The lowest,
#' 91.7%, is for 100 species, a curve and dependent gaps (78.9% without the network); in a quarter of those the
#' network got no weight and the intervals were as much too narrow as without it; with 1,000 species 92.7%.
#' Limits of this evidence: at most 1,000 species, one row per species, no covariates, one network. Traits with
#' weight were rare without a curve, so their intervals are known mainly for one kind of curve; the way to set the
#' width was a judgement. With 100 species, a curve and scattered gaps they are slightly too wide (97.5%). See
#' [The neural network](https://itchyshin.github.io/pigauto/articles/gnn-architecture.html).
#'
#' @section Averaging several networks:
#' Networks with different seeds can differ clearly in single predictions. With `gnn_fits = 3L`, three networks
#' are trained on the same data, held-out cells and baseline, and averaged on the model scale (log-odds or log
#' probabilities for classes); time grows with the number. The first uses `seed`, the others seeds made from it.
#' Conformal scores and probability slopes come from the averaged validation predictions; `$se` adds the variance
#' between networks to that of the baseline; with `n_imputations > 1` each draw comes from one network in turn, so
#' use at least as many draws as networks. Gates and losses in the fit are means over networks; `$history` is that
#' of the first. Averaging removes only the seed effect of the networks: in [impute()] the seed also chooses the
#' held-out cells, which all networks share, and that was the larger part in our simulations. To average it too,
#' average the fills of several [impute()] runs yourself; that average has no intervals.
#'
#' @section Calibration at small n:
#' Conformal limits use the absolute held-out error of rank
#' \eqn{\lceil (1 - \alpha)(n + 1) \rceil}{ceiling((1 - alpha) * (n + 1))} of `n` validation cells. They are a
#' nominal held-out diagnostic and the package does not certify package-wide coverage. With fewer than 19 cells
#' the level \eqn{n/(n+1)} is below 0.95; with 38 or fewer the score is the largest residual; with very few the
#' gate is nearly a coin flip between 0 and `gate_cap`. `conformal_split_val = TRUE` separates gate choice from
#' residual estimation but does not remove this limit. Use [cross_validate()] on your data and report its held-out
#' results.
#'
#' @return A `"pigauto_fit"` with:
#'   \describe{
#'     \item{val_rmse, test_rmse}{One error number for the validation and test cells of `splits`. With
#'       `gnn = FALSE`, a root mean squared error over hidden latent cells: numbers on the standardised scale,
#'       yes/no, `zi_count` zero part and classes as probabilities against 0 and 1, so compare only fits of the
#'       same table and splits. With `gnn = TRUE`, the training loss averaged over traits (mean squared error for
#'       numbers, log loss for yes/no and classes). See [evaluate()] for each trait.}
#'     \item{r_cal_gnn, r_cal_bm, r_cal_mean, calibrated_gates}{The weights of the network, the baseline and the
#'       trait mean.}
#'     \item{baseline, baseline_full}{Fitted without the held-out cells, and to all measured values.}
#'     \item{conformal_scores, interval_method, history, splits, trait_map, model_config}{Scores and rule of the
#'       intervals, training losses, held-out cells, trait descriptions and settings.}
#'   }
#' @seealso [predict.pigauto_fit()] to fill the gaps; [summary.pigauto_fit()], [plot.pigauto_fit()] and
#'   [evaluate()] to check the fit; [save_pigauto()].
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                      c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' traits$Mass[1:3] <- NA
#' data <- preprocess_traits(traits, tree)
#' splits <- make_missing_splits(data$X_scaled, trait_map = data$trait_map,
#'                               seed = 1)
#' fit <- fit_pigauto(data, tree, splits = splits,
#'                    verbose = FALSE, seed = 1)
#' pred <- predict(fit)
#' head(pred$imputed)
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
    .warn_deprecated_once("network_legacy", "`network = \"legacy\"`", "the default network (leave it out)")
  }
  if (isTRUE(gnn) && identical(network, "columns")) {
    # (`k_eigen` is left out: impute() turns "auto" into a number)
    own <- c("use_attention", "use_transformer_blocks", "use_trait_attention", "n_trait_heads",
             "trait_embed_dim", "corruption_start", "corruption_ramp", "refine_steps",
             "lambda_gate", "edge_dropout", "patience")
    here <- environment()
    idle <- Filter(function(a) !isTRUE(all.equal(get(a, envir = here), eval(formals(fit_pigauto)[[a]]))), own)
    if (length(idle)) {
      .warn_deprecated_once("network_settings",
        paste0(if (length(idle) > 1L) "Each of " else "", paste0("`", idle, "`", collapse = ", ")),
        paste0("the default network (leave ", if (length(idle) > 1L) "them" else "it", " out)"),
        " ", if (length(idle) > 1L) "They have" else "It has",
        " no effect: only the older network (network = \"legacy\") uses ",
        if (length(idle) > 1L) "these settings." else "this setting.")
    }
  }
  if (!isTRUE(em_iterations > 0) && (isTRUE(em_offdiag) || !isTRUE(all.equal(em_tol, 1e-3)))) {
    .warn_deprecated_once("em_settings", "`em_tol` or `em_offdiag` without `em_iterations`",
                          "the default (leave them out)", " They have no effect.")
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
  .warn_old_settings(safety_floor = safety_floor, phylo_signal_gate = phylo_signal_gate,
                     phylo_signal_threshold = phylo_signal_threshold,
                     phylo_signal_method = phylo_signal_method)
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
      for (nm in conformal_only) .warn_deprecated_once(paste0("arg_", nm), paste0("`", nm, "`"),
              "the default (leave it out), which gives each gap its own interval",
              " It belongs to the older conformal intervals (one width for all gaps of a trait), so ",
              "those are used here.")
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
    .warn_deprecated_once("conformal", "`interval_method = \"conformal\"` where a standard error is valid",
              "the default (leave it out), which gives each gap its own interval",
              " The older intervals give all gaps of a trait the same width, which was too narrow ",
              "for groups of species without measured relatives.")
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
        "do not themselves trigger that baseline warning. ",
        "trait_model = \"joint\" uses covariates for all traits."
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
