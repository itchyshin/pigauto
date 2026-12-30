# Pick the reference tree used to train the GNN when `share_gnn = TRUE`.
#
# - `reference_tree` non-NULL: return it unchanged.
# - `reference_tree` NULL + phangorn installed: compute MCC via
#   `phangorn::maxCladeCred(trees)`.
# - phangorn missing: warn and fall back to `trees[[1]]`.
resolve_reference_tree <- function(trees, reference_tree = NULL) {
  if (!is.null(reference_tree)) {
    if (!inherits(reference_tree, "phylo")) {
      stop("`reference_tree` must be a 'phylo' object. Got ",
           class(reference_tree)[1], ".", call. = FALSE)
    }
    return(reference_tree)
  }
  if (requireNamespace("phangorn", quietly = TRUE)) {
    tr_multi <- trees
    if (!inherits(tr_multi, "multiPhylo")) class(tr_multi) <- "multiPhylo"
    return(phangorn::maxCladeCred(tr_multi))
  }
  warning("phangorn required for MCC tree selection; falling back to ",
          "trees[[1]]. Install with install.packages('phangorn') for ",
          "MCC-based selection.", call. = FALSE)
  trees[[1]]
}

#' Multiple imputation over a set of trees
#'
#' A phylogeny is never known exactly. Give this function a sample of plausible trees (for example from the
#' posterior of a Bayesian tree analysis). It runs [multi_impute()] on each tree, so that every completed data set
#' belongs to one tree. The data sets then differ because the gaps are uncertain and because the tree is, and a
#' regression pooled over them with [with_imputations()] and [pool_mi()] carries both.
#'
#' @param threads The most threads the call asks for, or `NULL` (default).
#'   See [impute()] for what it limits and how the default is chosen.
#'
#'   With the default draws and a number above 1 (here or in `options(pigauto.threads = )`), several trees are
#'   fitted side by side, each in its own forked R process with 1 thread. No more processes run at once than
#'   `threads`, the number of trees or what this R process may use. With `NULL` and no option the trees run one
#'   after the other, because each process holds its own fit: plan for memory to grow with the number of processes.
#'
#'   Trees also run one after the other on Windows, in RStudio, with `options(parallelly.fork.enable = FALSE)`,
#'   with Apple's matrix library, inside a forked process, and once torch has been loaded in the session (for
#'   example after a fit with `gnn = TRUE`). Restart R to run trees side by side again.
#'
#'   With the same `seed`, trees side by side give the same results as `threads = 1`, apart from the recorded run
#'   times. With `seed = NULL`, side by side draws one seed from the current random-number stream and uses it as
#'   above, so the data sets then differ from those of a run with 1 thread.
#' @param profile_precision `"default"` or `"fast"`, for the default draws only: how the variances and covariances are drawn in tables
#'   with yes/no, ordered, unordered or zero-heavy traits. `"default"` takes as many points of the likelihood as
#'   accurate draws need (about 1,000 for 11 traits). `"fast"` takes 100 to 250, for a first look: in our tests with 11 traits it
#'   was about 4 times as quick. Against those of the default, its pooled standard errors were on average 7% smaller with 150 species, within 2% with
#'   1,000 and 3,000, and 11% larger with 10,000, so it does not get safer with more species. A single pooled
#'   slope was typically 0.2 standard errors away. Tables of numbers only always get accurate draws.
#' @section The default draws:
#' With `draws_method = "joint"` each tree gets the joint model of [multi_impute()], with its own fit: all types of
#' traits, covariates, compositions and several rows per species work as they do there. The time is that of one
#' [multi_impute()] call for each tree.
#'
#' A tree is treated as a missing value, as in Nakagawa and de Villemereuil (2019): each data set is one draw of the tree and
#' of the gaps given that tree, and Rubin's rules combine them. They recommend 50 trees or more, so the default is 50 trees with
#' one data set each. Of a longer sample, 50 trees spread evenly over it are used (`n_trees` sets the number). With fewer
#' trees, all are used and each gets several data sets, so that there are at least `n_trees`. [pool_mi()] treats all data
#' sets as independent, so with few trees standard errors can be too small.
#'
#' **Analyse each data set with its own tree.** [with_imputations()] passes the tree to your function when that
#' has an argument called `tree`; `mi$trees[[mi$tree_index[i]]]` is the tree of data set `i`.
#'
#' The trees are taken as given: traits do not change how likely each tree is.
#'
#' @section Point predictions on each tree:
#' To see only how far a prediction depends on the tree, run [impute()] on each tree, for example
#' `lapply(trees, function(tree) impute(traits, tree, seed = 1)$completed)`. Each gap then gets one prediction
#' per tree. These tables leave out the uncertainty of the gaps, so do not pool them. See
#' `vignette("tree-uncertainty")`. `draws_method = "mc_dropout"` did this; it is deprecated and will be removed
#' in the next version, as are `draws_method = "conformal"` and the arguments that only these two use
#' (`share_gnn`, `reference_tree`, `gnn`, `epochs`, `missing_frac`).
#'
#' @importFrom utils head
#'
#' @param traits data.frame. Same format as [multi_impute()] and [impute()].
#' @param trees list of `phylo` objects (class `multiPhylo` or plain list).
#'   With `"mc_dropout"` or `"conformal"` and `share_gnn = TRUE`, supply trees with a common
#'   tip set, including the reference tree if supplied. Otherwise
#'   tip sets may differ. Input species absent from the modeled tree, or from
#'   the reference tree in the shared workflow, remain in returned datasets
#'   but are not imputed there. Modeled tree tips without trait rows are
#'   represented internally as all-missing rows. Posterior samples from BirdTree.org
#'   (Jetz et al. 2012) are an example; the bundled
#'   [trees300] dataset provides 50 posterior trees for [avonet300].
#' @param n_trees The number of trees to use with the default draws (default 50). See "The default draws".
#' @param m_per_tree Number of completed data sets returned per
#'   tree. The default `NULL` is one when there are `n_trees` trees or more, and otherwise as many as give at
#'   least `n_trees` data sets in all. With the other `draws_method`s the default is one, and all trees are used.
#'   With `draws_method = "mc_dropout"` and the default of one, the
#'   prediction is deterministic conditional on each fitted model; this
#'   setting does not estimate within-tree variation.
#' @param species_col character or `NULL`. See [impute()].
#' @param trait_types named character vector overriding auto-detected
#'   trait types. Required for `"proportion"` and `"zi_count"`. See
#'   [impute()] / [preprocess_traits()]. Default `NULL` (auto-detect).
#' @param ordinal_levels named list giving the scientific order of ordinal
#'   levels, coerced to ordered factors before fitting. See [impute()] /
#'   [read_traits()]. Default `NULL`.
#' @param multi_proportion_groups named list declaring compositional
#'   trait groups (rows summing to 1), forwarded to [impute()] /
#'   [preprocess_traits()]. Default `NULL`.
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
#' @param missing_frac numeric. \[Deprecated\] with any value but the default. Fraction held out for validation/test
#'   during training (default `0.25`). Only for `"mc_dropout"` and `"conformal"`; the default draws do not use it.
#' @param covariates data.frame or matrix of environmental covariates
#'   (fully observed), passed through to [impute()]. Numeric and integer
#'   columns are standardized; factor and ordered columns are one-hot
#'   encoded. Follow the row-alignment rules in [impute()] and provide
#'   covariates for modeled species or observations, including tree tips
#'   without trait rows. Default `NULL` (no covariates).
#' @param epochs integer. \[Deprecated\] Maximum GNN training epochs per tree. The default
#'   `NULL` uses 500, or 2000 with `network = "legacy"` (deprecated). It needs `gnn = TRUE`.
#'   Only for `"mc_dropout"` and `"conformal"`; the default draws do not use it.
#' @param verbose logical. Print progress (default `TRUE`). With the default draws this is a bar with the number of trees
#'   done and the time left; outside an interactive session it is a line after each tenth of the trees.
#' @param seed optional integer. Base random seed. How it is used depends on
#'   `share_gnn` and `draws_method`; see the "Reproducibility" section.
#'   The default `NULL` uses the current RNG stream.
#' @param share_gnn \[Deprecated\] logical. Only for \code{"mc_dropout"} and
#'   \code{"conformal"}. \code{TRUE} (default) needs the same tips in all trees
#'   and, with \code{gnn = TRUE}, trains one network on a reference tree and
#'   reuses it. \code{FALSE} fits each tree separately.
#' @param reference_tree \[Deprecated\] optional \code{phylo}. Only with \code{share_gnn}. The
#'   tree for the reference fit. \code{NULL} uses the maximum clade credibility
#'   tree (\pkg{phangorn}), or \code{trees[[1]]}.
#' @param draws_method character. How missing cells are completed: `"joint"` (default; draws that can be pooled),
#'   `"mc_dropout"` (one prediction per tree) or `"conformal"`. The last two are deprecated; they differ in
#'   whether they add stochastic variation; see the section below. A single
#'   `mc_dropout` completion is a deterministic prediction, while
#'   `"conformal"` runs its sampling step even when `m_per_tree = 1`.
#'   `"conformal"` can stop for a trait with fewer than 5 measured values.
#' @param gnn logical. \[Deprecated\] with `TRUE`. If \code{TRUE}, a network is trained. The default
#'   \code{FALSE} uses none. Only for \code{"mc_dropout"} and
#'   \code{"conformal"}.
#' @param ... Further arguments. With the default draws they go to [multi_impute()] on each
#'   tree, so `species_slopes`, `slope_x` and `row_group` work there. Settings of the fit such
#'   as `clamp_outliers` or `safety_floor` are not used then, and a message names them. With
#'   `"mc_dropout"` and `"conformal"` they go to [impute()]; `clamp_outliers`,
#'   `clamp_factor`, `match_observed` and `pmm_K` then need `share_gnn = FALSE`.
#'
#' @return An object of class `"pigauto_mi_trees"`, inheriting from
#'   `"pigauto_mi"`, with components:
#'   \describe{
#'     \item{`datasets`}{List of `T * m_per_tree` data.frames, with T the number of trees used. Observed
#'       cells are preserved. Missing cells are filled with draws (the default) or
#'       predictions given the tree. A cell marked for imputation
#'       can remain `NA` if no prediction is available, for example when its species is not in that tree.}
#'     \item{`m`}{Total number of datasets (`T * m_per_tree`).}
#'     \item{`n_trees`}{Number of trees used.}
#'     \item{`m_per_tree`}{Number of prediction or completion datasets per tree.}
#'     \item{`tree_index`}{Integer vector of length `m`; element `i` gives
#'       the place in `trees` (below, not in the sample you gave) of the tree of dataset `i`.}
#'     \item{`pooled_point`}{One filled data.frame, for reporting and not for inference. With the default draws a gap in a number
#'       holds the mean over the data sets that fill it, and a gap in a class the most frequent class. With the other
#'       `draws_method`s numbers are averages over all data sets (`NA` if one of them is `NA`), and classes come from the first data set.}
#'     \item{`se`}{On the shared-GNN path, the arithmetic average of the
#'       per-tree prediction uncertainty summaries (see [predict.pigauto_fit()]).
#'       Descriptive reporting only, not a pooled inferential SE. `NULL`
#'       when unavailable, including the separate-fit path.}
#'     \item{`imputed_mask`}{Logical matrix aligned to the input rows and
#'       trait columns; `TRUE` marks an originally missing target in a row
#'       included in the fit, not necessarily a successful fill. A marked
#'       cell can remain `NA` if no prediction was available. When
#'       `species_col` is supplied, its column is excluded. With trees that have different tips, the default draws
#'       mark a cell when at least one tree has its species. With `share_gnn = FALSE` and the other `draws_method`s
#'       the mask describes the first tree only, so use `is.na(traits)` to
#'       find the originally missing cells.}
#'     \item{`share_gnn`}{Logical; `TRUE` if the shared-GNN path was used.}
#'     \item{`draws_method`}{The argument this call used.}
#'     \item{`mi_workflow`}{`"pigauto_posterior_mi_v1"` with the default draws, which
#'       [with_imputations()] and [pool_mi()] take. With the other `draws_method`s
#'       `"pigauto_tree_sensitivity_diagnostic"`: these data sets cannot be pooled.}
#'     \item{`posterior`}{With `draws_method = "joint"`: `converged` (`TRUE` when the fits on all trees converged), `not_converged` (the trees where the fit did not), `bad_trees` (the trees whose
#'       draws are not reliable), `sampling$ok` (`TRUE` when the draws are reliable on all trees), `row_model` (with several rows
#'       per species, the slopes and group variances from the first tree with gaps) and `by_tree` (for each tree what [multi_impute()] returns there, without the values per cell).}
#'     \item{`fit`}{Single \code{pigauto_fit} fitted on the reference
#'       tree when `share_gnn = TRUE`; `NULL` otherwise.}
#'     \item{`fits`}{List of `T` \code{pigauto_fit} objects (one per tree)
#'       when `share_gnn = FALSE` with `"mc_dropout"` or `"conformal"`; `NULL` otherwise.}
#'     \item{`reference_tree`}{The reference `phylo` used for the shared fit
#'       when `share_gnn = TRUE`; `NULL` otherwise.}
#'     \item{`trees`}{The trees used, in the order of `tree_index`. From a longer sample these are the `n_trees` picked trees.}
#'     \item{`species_col`}{Passed-through species column name.}
#'     \item{`lambda_per_trait_by_tree`}{Returned only when
#'       `share_gnn = TRUE`. A list indexed in the same order as `trees`;
#'       element `i` is the named `lambda_per_trait` vector returned by
#'       [fit_baseline()] for `trees[[i]]`. Values can be fixed rather than
#'       estimated. In the joint model (the default) categorical columns have
#'       estimated values too. In the older model they do not: a value of 1
#'       for a categorical column is then not an estimate.}
#'   }
#'
#' @section Reproducibility:
#'
#' With the default draws, the first tree used gets `seed`, the second `seed + 1`, and so on.
#'
#' With the other `draws_method`s, pigauto routes the base seed separately to tree fits and sampling steps,
#' so the offset depends on the fitting mode. Here, \eqn{t} is a tree's
#' position in the supplied list. With `share_gnn = FALSE`, the separate fit
#' for tree \eqn{t} receives
#' `seed + t - 1`. With `share_gnn = TRUE`, the reference-tree fit receives
#' `seed`, and each tree's baseline refit receives `seed + t`.
#'
#' No two tree and draw combinations share random numbers. With
#' `draws_method = "conformal"`, draw \eqn{k} of tree \eqn{t} uses
#' `seed + (t - 1) * m_per_tree + k`. With `draws_method = "mc_dropout"` and
#' `m_per_tree > 1`, each tree has its own random-number stream, set from the
#' seed of its separate fit (`share_gnn = FALSE`) or from
#' `seed + (t - 1) * m_per_tree` (`share_gnn = TRUE`). Single-pass
#' predictions do not set a new seed. Use a seed well below
#' `.Machine$integer.max`, because pigauto adds small numbers to it. With `seed = NULL`, these steps use the current
#' random-number stream.
#'
#' @section Share-GNN (tree-sharing) mode:
#'
#' When `gnn = TRUE, share_gnn = TRUE`, neural weights, the reference
#' graph, spectral features, and calibrated blend weights are reused from
#' the reference fit (MCC by default). The baseline is recomputed for each
#' posterior tree. The default network adds its correction to that baseline and does not
#' read it. The older network (\code{network = "legacy"}) also reads the baseline, so its
#' correction changes from tree to tree. No direction or magnitude of tree-variance bias
#' has been established for this approximation.
#'
#' Set `share_gnn = FALSE` with `gnn = TRUE` to fit a separate GNN for each
#' tree. With the default `gnn = FALSE`, there is no GNN channel.
#'
#' @details
#' By default each tree gets its own \code{\link{multi_impute}} fit and draws.
#' The rest of this section is about \code{"mc_dropout"} and \code{"conformal"}.
#'
#' The returned datasets may be compared descriptively to assess sensitivity
#' of point imputations to the tree sample. This holds for `"mc_dropout"` and `"conformal"`, which cannot be pooled.
#'
#' @section The other completion methods:
#' With `draws_method = "mc_dropout"`, one completion per
#' tree is a deterministic prediction conditional on that tree's fitted
#' model. When `m_per_tree > 1`, pigauto adds independent Gaussian
#' perturbations to latent cells, scaled by their baseline standard
#' deviations. If `gnn = TRUE`, dropout can add further variation. These
#' perturbations are not joint Brownian-motion posterior draws. A yes/no trait,
#' an unordered trait and the zero or not-zero part of a zero-heavy count get
#' no perturbation, so with `gnn = FALSE` all completions from one tree have
#' the same class there. The default draws do draw classes. For other traits, variation can also be zero
#' when a source has no uncertainty.
#'
#' With `draws_method = "conformal"`, missing-value sampling occurs even
#' when `m_per_tree = 1`. For continuous, count, ordinal and proportion
#' traits, the fallback uses the latent-scale standard error
#' (`pred$se_latent`) when no finite conformal score is available.
#' These tree-based conformal
#' completions use global trait scores; they do not carry
#' per-cell near/far Mondrian scores into the draws, even when prediction
#' intervals use Mondrian calibration. Binary
#' and categorical traits are sampled from predicted probabilities;
#' zero-inflated counts combine a Bernoulli gate with a magnitude draw;
#' compositions use latent standard deviations. A fixed seed makes the
#' draws reproducible. Neither method validates downstream inference.
#'
#' When `share_gnn = TRUE`, conformal scores and calibrated blend weights
#' come from the reference fit and are reused across trees. With
#' `share_gnn = FALSE`, each tree uses scores and weights from its own fit.
#'
#' @references
#' Nakagawa S, de Villemereuil P (2019). "A general method for
#' simultaneously accounting for phylogenetic and species sampling
#' uncertainty via Rubin's rules in comparative analysis."
#' \emph{Systematic Biology} 68(4): 632-641.
#'
#' Jetz W, Thomas GH, Joy JB, Hartmann K, Mooers AO (2012). "The
#' global diversity of birds in space and time." \emph{Nature}
#' 491(7424): 444-448.
#'
#' @section Safety floor with a shared fit:
#'   This is for \code{"mc_dropout"} and \code{"conformal"} only; the default draws do not use it.
#'   When \code{share_gnn = TRUE} with \code{safety_floor = TRUE}, the
#'   grand-mean baseline \code{mean_baseline_per_col} and the three
#'   calibrated weights (\code{r_cal_bm}, \code{r_cal_gnn},
#'   \code{r_cal_mean}) are computed ONCE on the reference tree and
#'   reused across all posterior trees.  They are properties of the
#'   reference fit and are not recalibrated for each topology. Each posterior
#'   tree recomputes the baseline. The three weights stay fixed, while the
#'   GNN delta can change with its per-tree baseline inputs. This preserves
#'   prediction sensitivity to the
#'   per-tree baseline without re-calibrating the safety floor; it does not
#'   establish downstream inferential validity.
#'
#' @seealso [multi_impute()] for several completed data sets on one tree, whose default draws may be
#'   pooled; and [trees300]
#'
#' @examples
#' \donttest{
#' # Would the mass prediction change if we used a different tree?
#' data(avonet300, trees300)
#' tree_sample <- trees300[1:3]
#' species <- Reduce(intersect, lapply(tree_sample, function(tree) tree$tip.label))
#' bird <- intersect("Nothoprocta_pentlandii", species)
#' species <- c(bird, head(setdiff(species, bird), 59L))
#' tree_sample <- lapply(tree_sample, ape::keep.tip, tip = species)
#' traits <- avonet300[match(species, avonet300$Species_Key), "Mass", drop = FALSE]
#' rownames(traits) <- species
#' measured_g <- traits[bird, "Mass"]
#' traits[bird, "Mass"] <- NA_real_
#'
#' # One point prediction per tree: impute() on each tree.
#' predicted_g <- vapply(tree_sample, function(tree) {
#'   impute(traits, tree, seed = 7L, verbose = FALSE)$completed[bird, "Mass"]
#' }, numeric(1))
#' data.frame(tree = seq_along(tree_sample), predicted_g = round(predicted_g, 1),
#'            measured_g = measured_g)
#' # The range describes sensitivity to these three trees.
#' range(predicted_g)
#'
#' # A regression that carries the uncertainty of the gaps and of the tree.
#' # (three trees keep the example short; use 50 or more)
#' birds <- avonet300[match(species, avonet300$Species_Key), c("Mass", "Wing.Length")]
#' rownames(birds) <- species
#' birds$Mass[1:15] <- NA
#' draws <- multi_impute_trees(birds, tree_sample, seed = 7L, verbose = FALSE)
#' fits <- with_imputations(draws, function(d, tree) {
#'   d$species <- rownames(d)
#'   nlme::gls(log(Wing.Length) ~ log(Mass), data = d,
#'             correlation = ape::corPagel(0.9, tree, form = ~species),
#'             control = nlme::glsControl(opt = "optim"))
#' })
#' pool_mi(fits)
#' }
#'
#' @export
multi_impute_trees <- function(traits, trees, m_per_tree = NULL,
                               species_col = NULL,
                               trait_types = NULL,
                                           multi_proportion_groups = NULL,
                               log_transform = TRUE,
                               missing_frac = 0.25,
                               covariates = NULL,
                               epochs = NULL, verbose = TRUE,
                               seed = NULL,
                               share_gnn = TRUE,
                               reference_tree = NULL,
                               draws_method = c("joint", "mc_dropout", "conformal"),
                               gnn = FALSE,
                               ..., n_trees = 50L, ordinal_levels = NULL, threads = NULL,
                               profile_precision = c("default", "fast")) {
  .local_precision(match.arg(profile_precision))
  .check_dots(names(list(...)), "multi_impute_trees", impute, fit_pigauto)
  force(traits)
  asked <- threads %||% getOption("pigauto.threads")
  budget <- .local_threads(threads)

  if (!is.null(seed)) withr::local_preserve_seed()
  draws_method <- match.arg(draws_method)
  if (identical(draws_method, "mc_dropout")) .warn_old_mc_dropout()
  # (before the joint draws change `share_gnn`)
  .warn_old_draw_settings(gnn = gnn, epochs = if (!missing(epochs)) epochs, missing_frac = missing_frac,
                          share_gnn = share_gnn, reference_tree = reference_tree)
  joint <- identical(draws_method, "joint")
  not_used <- if (joint) c(if (!missing(share_gnn)) "share_gnn", if (!is.null(reference_tree)) "reference_tree")
  if (joint) share_gnn <- FALSE
  if (identical(draws_method, "conformal")) {
    .warn_deprecated_once("draws_conformal", "`draws_method = \"conformal\"`", "the default draws (leave it out)")
  }
  if (!joint) .hold_model(.pick_model(list(...)$trait_model %||% "auto", gnn, network = list(...)$network))
  traits <- .apply_ordinal_levels(traits, ordinal_levels)

  # ---- Validate inputs -------------------------------------------------------
  n_trees <- .check_positive_integer(n_trees, "n_trees")
  if (!is.null(m_per_tree) || !joint) m_per_tree <- .check_positive_integer(m_per_tree %||% 1L, "m_per_tree")
  epochs_given <- !missing(epochs)
  epochs <- .check_positive_integer(
    epochs %||% .default_epochs(list(...)$network, legacy = 2000L), "epochs")
  if (!is.null(seed)) {
    seed <- .analysis_mi_integer(seed, "seed", lower = -.Machine$integer.max)
  }

  if (!is.list(trees)) {
    stop("`trees` must be a list of phylo objects (multiPhylo or plain list).",
         call. = FALSE)
  }
  T_trees <- length(trees)
  if (T_trees < 2L) {
    stop("`trees` must contain at least 2 phylogenies for tree uncertainty ",
         "propagation. Got ", T_trees, ". For single-tree MI, use ",
         "`multi_impute()` instead.", call. = FALSE)
  }

  # Verify all elements are phylo objects
  is_phylo <- vapply(trees, inherits, logical(1), "phylo")
  if (!all(is_phylo)) {
    bad <- which(!is_phylo)
    stop("All elements of `trees` must be 'phylo' objects. Non-phylo at ",
         "indices: ", paste(head(bad, 5), collapse = ", "),
         if (length(bad) > 5) ", ...", call. = FALSE)
  }
  for (i in seq_len(T_trees)) .mip_check_branches(trees[[i]], paste0("trees[[", i, "]]"))

  if (isTRUE(share_gnn)) {
    common_tips <- trees[[1L]]$tip.label
    check_tips <- function(tree, label) {
      if (setequal(tree$tip.label, common_tips)) return(invisible(NULL))
      missing_tips <- utils::head(setdiff(common_tips, tree$tip.label), 5L)
      extra_tips <- utils::head(setdiff(tree$tip.label, common_tips), 5L)
      stop(label, " must have the same tips as trees[[1]] when share_gnn = TRUE.",
           if (length(missing_tips)) paste0(" Missing tips include: ", paste(missing_tips, collapse = ", "), "."),
           if (length(extra_tips)) paste0(" Extra tips include: ", paste(extra_tips, collapse = ", "), "."),
           " Use share_gnn = FALSE to fit trees with different tip sets separately.",
           call. = FALSE)
    }
    for (i in seq.int(2L, T_trees)) check_tips(trees[[i]], paste0("trees[[", i, "]]"))
    reference_tree <- resolve_reference_tree(trees, reference_tree)
    check_tips(reference_tree, "reference_tree")
  }

  # All gaps drawn together from the joint model on each tree: multi_impute() for every tree.
  if (joint) {
    # Of a longer sample `n_trees`, spread evenly over it (neighbours in a Markov chain are alike). With fewer trees,
    # more data sets per tree, so that there are `n_trees` data sets or more.
    if (n_trees < 2L) stop("`n_trees` must be 2 or more.", call. = FALSE)
    use <- if (T_trees > n_trees) unique(round(seq(1, T_trees, length.out = n_trees))) else seq_len(T_trees)
    if (T_trees > n_trees) message("Used ", n_trees, " of the ", T_trees, " trees, spread evenly over them. Set `n_trees` to use more.")
    if (T_trees < 50L) message("Only ", T_trees, " trees: 50 or more are recommended (Nakagawa and de Villemereuil 2019).")
    trees <- trees[use]
    m_per_tree <- m_per_tree %||% as.integer(ceiling(n_trees / length(trees)))
    return(.run_joint_trees(c(
      list(traits = traits, species_col = species_col, trait_types = trait_types,
           multi_proportion_groups = multi_proportion_groups, log_transform = log_transform,
           covariates = covariates, gnn = gnn),
      if (!missing(missing_frac)) list(missing_frac = missing_frac), if (epochs_given) list(epochs = epochs), list(...)),
      trees, m_per_tree, seed, verbose, not_used,
      at_once = if (is.null(asked)) 1L else min(budget, length(trees))))
  }

  # Warn when a tree-sensitivity summary is based on very few datasets.
  if (T_trees * m_per_tree < 10L) {
    warning("Few tree-sensitivity datasets (T * m_per_tree = ",
            T_trees * m_per_tree,
            "). Descriptive sensitivity summaries may be unstable.",
            call. = FALSE)
  }

  M_total <- T_trees * m_per_tree

  if (verbose) {
    cat(sprintf("multi_impute_trees: %d trees x %d imputations = %d datasets\n",
                T_trees, m_per_tree, M_total))
  }

  # ---- Dispatch on share_gnn ------------------------------------------------
  if (isTRUE(share_gnn)) {
    out <- .quietly_deprecated("arg_n_imputations", run_shared_gnn(
      traits = traits, trees = trees, m_per_tree = m_per_tree,
      species_col = species_col, trait_types = trait_types,
      multi_proportion_groups = multi_proportion_groups,
      log_transform = log_transform, missing_frac = missing_frac,
      covariates = covariates, epochs = epochs,
      verbose = verbose, seed = seed,
      reference_tree = reference_tree,
      draws_method = draws_method,
      gnn = gnn,
      ...
    ))
  } else {
    out <- .quietly_deprecated("arg_n_imputations", run_per_tree(
      traits = traits, trees = trees, m_per_tree = m_per_tree,
      species_col = species_col, trait_types = trait_types,
      multi_proportion_groups = multi_proportion_groups,
      log_transform = log_transform, missing_frac = missing_frac,
      covariates = covariates, epochs = epochs,
      verbose = verbose, seed = seed, draws_method = draws_method,
      gnn = gnn, ...
    ))
  }

  out$share_gnn      <- isTRUE(share_gnn)
  out$reference_tree <- if (isTRUE(share_gnn)) reference_tree else NULL
  out$trees          <- trees
  out$species_col    <- species_col
  out$mi_workflow    <- "pigauto_tree_sensitivity_diagnostic"
  class(out) <- c("pigauto_tree_sensitivity_diagnostic", "pigauto_mi_trees",
                  "pigauto_mi")
  out
}

# multi_impute() on each tree (draws_method = "joint"). `args`: its other arguments.
# Each data set holds one tree and one draw of all gaps given that tree, so together they carry the uncertainty
# of both, and Rubin's rules apply (Nakagawa & de Villemereuil 2019).
.run_joint_trees <- function(args, trees, m_per_tree, seed, verbose, not_used = NULL, at_once = 1L) {
  n <- length(trees); traits <- args$traits
  if (length(not_used)) {
    message("Not used with draws_method = \"joint\", which fits the joint model on each tree: ", paste(not_used, collapse = ", "), ".")
  }
  said <- character(0)             # (each message and warning once, not once per tree)
  once <- function(expr) withCallingHandlers(expr,
    message = function(m) if (inherits(m, "pigauto_step")) NULL else if (conditionMessage(m) %in% said) invokeRestart("muffleMessage") else said <<- c(said, conditionMessage(m)),
    warning = function(w) if (conditionMessage(w) %in% said) invokeRestart("muffleWarning") else said <<- c(said, conditionMessage(w)))
  datasets <- list(); posterior <- vector("list", n); mask <- NULL; data <- NULL; empty <- integer(0); last <- NULL
  if (at_once > 1L && !.can_fork()) at_once <- 1L
  # (forked processes cannot take turns on one random stream: each tree needs a seed)
  if (at_once > 1L && is.null(seed)) seed <- sample.int(1e8L, 1L)
  .say_step(paste0("Fitting the joint model on each of ", n, " trees", if (at_once > 1L) paste0(", ", at_once, " at a time"), "."), verbose)
  tick <- .progress_bar(n, "Trees", verbose)
  # (until the first tree is done there is no time left to give)
  .local_steps(verbose, label = if (at_once > 1L) "the first trees" else paste("tree 1 of", n), hold = TRUE)
  fit_tree <- function(t) {
    # (multi_impute() makes two or more data sets; the fit takes the time, not the draws)
    one <- tryCatch(do.call(multi_impute, c(args, list(tree = trees[[t]], m = max(m_per_tree, 2L), seed = .offset_seed(seed, t - 1L),
                                                       draws_method = "joint", verbose = verbose && t == 1L))),
                    pigauto_no_gaps = function(e) e)
    if (inherits(one, "pigauto_no_gaps")) return(one)
    list(datasets = one$datasets[seq_len(m_per_tree)], imputed_mask = one$imputed_mask, data = one$data,
         posterior = one$posterior[setdiff(names(one$posterior), c("cell_interval", "cell_probability"))])
  }
  add <- function(t, one) {
    if (inherits(one, "pigauto_no_gaps")) {   # (the species with gaps are not in this tree: its data sets keep them)
      empty <<- c(empty, t); datasets <<- c(datasets, rep(list(NULL), m_per_tree)); return(invisible())
    }
    datasets <<- c(datasets, one$datasets)
    posterior[[t]] <<- one$posterior
    mask <<- if (is.null(mask)) one$imputed_mask else mask | one$imputed_mask
    if (is.null(data)) data <<- one$data
    last <<- one
  }
  if (at_once > 1L) {
    .run_forked(n, at_once,
                job = function(t) .keep_said(fit_tree(t)),
                done = function(t, got) {
                  for (cnd in got$said) once(if (inherits(cnd, "warning")) warning(cnd) else message(cnd))
                  for (key in got$warned) assign(key, TRUE, envir = .said)
                  if (inherits(got$value, "error") && !inherits(got$value, "pigauto_no_gaps")) stop(got$value)
                  add(t, got$value)
                },
                finished = function(count) { tick(count); .steps$on <- FALSE },
                waiting = function() .still_running())
  } else {
    for (t in seq_len(n)) {
      add(t, once(fit_tree(t)))
      tick(t); .steps$on <- FALSE
    }
  }
  if (length(empty)) {
    if (is.null(last)) stop("multi_impute_trees(): no missing cells to impute; every trait cell of the species in the trees is observed.", call. = FALSE)
    message("The species with gaps are not in tree ", paste(utils::head(empty, 10L), collapse = ", "), if (length(empty) > 10L) ", ...",
            ", so the gaps stay in the data sets of ", if (length(empty) > 1L) "those trees." else "that tree.")
    plain <- last$datasets[[1L]]
    for (nm in colnames(mask)) plain[[nm]][is.na(traits[[nm]])] <- NA
    datasets[rep(seq_len(n), each = m_per_tree) %in% empty] <- list(plain)
  }
  # One filled table: the mean of a number, the most frequent class (ties by label).
  pooled <- datasets[[1L]]
  classes <- unlist(lapply(data$trait_map, function(tm) if (tm$type %in% c("binary", "categorical", "ordinal")) tm$name))
  # A gap that some data sets fill and others do not: models then see other species in some of them.
  open <- vapply(colnames(mask), function(nm) rowSums(matrix(vapply(datasets, function(d) is.na(d[[nm]]), logical(nrow(mask))), nrow(mask))), numeric(nrow(mask)))
  part <- which(rowSums(matrix(mask & open > 0 & open < length(datasets), nrow(mask))) > 0)
  if (length(part)) {
    who <- unique(if (is.null(args$species_col)) rownames(traits)[part] else as.character(traits[[args$species_col]])[part])
    warning("Not every tree has ", if (length(who) > 1L) "these species" else "this species", ": ", .first_names(who, 5L),
            ". The gaps there are filled in some data sets and stay in others, so a model leaves out rows in some of them, and pool_mi() ",
            "would pool fits to different species. Use trees with all species, or take these species out of `traits`.", call. = FALSE)
  }
  for (nm in colnames(mask)) {
    gap <- which(mask[, nm]); if (!length(gap)) next
    x <- pooled[[nm]]
    # (a class can be stored as a number, such as 0 and 1)
    if (is.numeric(x) && !nm %in% classes) {
      v <- matrix(vapply(datasets, function(d) as.numeric(d[[nm]][gap]), numeric(length(gap))), length(gap))
      x <- as.numeric(x); x[gap] <- rowMeans(v, na.rm = TRUE); x[is.nan(x)] <- NA
    } else {
      v <- matrix(vapply(datasets, function(d) as.character(d[[nm]][gap]), character(length(gap))), length(gap))
      of <- if (is.factor(x)) levels(x) else sort(unique(as.vector(v)))
      n_of <- matrix(vapply(of, function(k) rowSums(v == k, na.rm = TRUE), numeric(length(gap))), length(gap))
      best <- of[.top_class(n_of, of)]
      best[rowSums(!is.na(v)) == 0L] <- NA
      x[gap] <- if (is.logical(x)) as.logical(best) else if (is.integer(x)) as.integer(best) else if (is.numeric(x)) as.numeric(best) else best
    }
    pooled[[nm]] <- x
  }
  fitted <- setdiff(seq_len(n), empty)
  # (`all()` gives NA when a tree does not say and no tree says no)
  usable <- conv <- ok <- rep(TRUE, n)
  usable[fitted] <- vapply(posterior[fitted], .joint_usable, NA)
  conv[fitted] <- vapply(posterior[fitted], function(p) as.logical(p$converged %||% NA), NA)
  ok[fitted] <- vapply(posterior[fitted], function(p) as.logical(p$sampling$ok %||% NA), NA)
  structure(
    list(datasets = datasets, m = length(datasets), n_trees = n, m_per_tree = m_per_tree,
         tree_index = rep(seq_len(n), each = m_per_tree), pooled_point = pooled, se = NULL, imputed_mask = mask,
         fits = NULL, fit = NULL, draws_method = "joint", share_gnn = FALSE, reference_tree = NULL, trees = trees,
         species_col = args$species_col, data = data,
         posterior = list(converged = all(conv), sampling = list(ok = all(ok)),
                          row_model = posterior[[fitted[1L]]]$row_model, bad_trees = which(!usable | ok %in% FALSE),
                          not_converged = which(!conv %in% TRUE), by_tree = posterior),
         mi_workflow = "pigauto_posterior_mi_v1"),
    class = c("pigauto_mi_trees", "pigauto_posterior_mi", "pigauto_mi"))
}

# Internal: per-tree loop (pre-v0.9.1 behaviour, opt-in via share_gnn=FALSE)
run_per_tree <- function(traits, trees, m_per_tree,
                         species_col, trait_types, multi_proportion_groups,
                         log_transform, missing_frac, covariates,
                         epochs, verbose, seed, draws_method = "mc_dropout",
                         gnn = FALSE, ...) {
  T_trees      <- length(trees)
  M_total      <- T_trees * m_per_tree
  all_datasets <- vector("list", M_total)
  tree_index   <- integer(M_total)
  all_fits     <- vector("list", T_trees)
  imputed_mask <- NULL
  pooled_mean   <- NULL
  pooled_n     <- 0L
  trait_cols   <- setdiff(names(traits), species_col)
  use_conformal <- identical(draws_method, "conformal")
  log_notes    <- character()

  for (t in seq_len(T_trees)) {
    t_seed <- .offset_seed(seed, t - 1L)

    if (verbose) {
      cat(sprintf("  Tree %d/%d%s...", t, T_trees,
                  if (is.null(t_seed)) "" else paste0(" (seed=", t_seed, ")")))
      t_start <- proc.time()
    }

    # The fit's seed already moves by t - 1; add the rest of (t - 1) * m.
    withr::local_options(
      pigauto.pmm_seed_offset = (t - 1L) * (m_per_tree - 1L))

    # Run full pipeline. draws_method = "conformal" fits a single
    # deterministic pass (n_imputations = 1) and draws the m_per_tree
    # completions from the calibrated conformal scores via .conformal_draws()
    # -- the same sampling helper multi_impute() uses. draws_method =
    # "mc_dropout" (default) asks predict() for m_per_tree passes. A single
    # pass is a deterministic point prediction conditional on the fitted
    # state; multiple passes add baseline perturbations, with GNN dropout
    # contributing further variation when the GNN is enabled.
    # Which model runs is said for the first tree only.
    once <- if (t > 1L) .muffle_model_notes else identity
    # Say only once what is not logged; trees with other species can differ.
    res <- once(withCallingHandlers(impute(
      traits        = traits,
      tree          = trees[[t]],
      species_col   = species_col,
      trait_types   = trait_types,
      multi_proportion_groups = multi_proportion_groups,
      log_transform = log_transform,
      missing_frac  = missing_frac,
      n_imputations = if (use_conformal) 1L else m_per_tree,
      covariates    = covariates,
      epochs        = epochs,
      verbose       = FALSE,
      seed          = t_seed,
      gnn           = gnn,
      ...
    ), message = function(m) {
      text <- conditionMessage(m)
      if (grepl("is not log-transformed because", text, fixed = TRUE)) {
        if (text %in% log_notes) invokeRestart("muffleMessage")
        log_notes <<- c(log_notes, text)
      }
      # The number of limits differs between trees; say it once for each trait.
      if (grepl("a lower limit below zero", text, fixed = TRUE)) {
        trait <- sub("': [0-9]+ of [0-9]+ filled values .*", "", text)
        if (trait %in% log_notes) invokeRestart("muffleMessage")
        log_notes <<- c(log_notes, trait)
      }
    }))

    pred <- res$prediction

    # `res$data$input_row_order` re-aligns internal-order imputations back
    # to the user's input row order (multi-obs reordering fix, 2026-04-26).
    # Each tree gets its own pigauto_data object, so we read this fresh
    # per tree.
    input_row_order <- res$data$input_row_order

    if (use_conformal) {
      completed_list <- .conformal_draws(traits, pred, res$imputed_mask,
                                         res$fit$trait_map, m_per_tree,
                                         species_col = species_col,
                                         # draws use this + 1, ..., + m_per_tree
                                         seed = .offset_seed(seed, (t - 1L) * m_per_tree),
                                         input_row_order = input_row_order)
    } else {
      # When n_imputations=1 predict() returns pred$imputed directly (not a
      # list). When n_imputations>1 it returns pred$imputed_datasets (a list
      # of m).
      imp_list <- if (!is.null(pred$imputed_datasets)) {
        pred$imputed_datasets
      } else {
        list(pred$imputed)
      }
      if (length(imp_list) != m_per_tree) {
        stop("Tree ", t, ": predict() did not return ", m_per_tree,
             " imputed datasets. This is an internal error.", call. = FALSE)
      }
      completed_list <- lapply(imp_list, function(imp_df) {
        build_completed(traits, imp_df, species_col,
                        input_row_order = input_row_order,
                        trait_map = res$fit$trait_map)$completed
      })
    }

    for (k in seq_len(m_per_tree)) {
      idx <- (t - 1L) * m_per_tree + k
      completed_i <- completed_list[[k]]
      all_datasets[[idx]] <- completed_i
      tree_index[idx]     <- t

      if (is.null(imputed_mask)) {
        imputed_mask <- res$imputed_mask
      }

      if (is.null(pooled_mean)) {
        pooled_mean <- completed_i
        for (nm in trait_cols) {
          if (is.numeric(completed_i[[nm]])) {
            pooled_mean[[nm]] <- as.numeric(completed_i[[nm]])
          }
        }
      } else {
        for (nm in trait_cols) {
          if (is.numeric(completed_i[[nm]])) {
            pooled_mean[[nm]] <- .add_to_mean(pooled_mean[[nm]], as.numeric(completed_i[[nm]]), pooled_n)
          }
        }
      }
      pooled_n <- pooled_n + 1L
    }

    # Store the fit for diagnostics
    all_fits[[t]] <- res$fit

    if (verbose) {
      elapsed <- (proc.time() - t_start)[3]
      cat(sprintf(" %.1fs\n", elapsed))
    }
  }

  pooled_point <- pooled_mean

  list(
    datasets     = all_datasets,
    m            = M_total,
    n_trees      = T_trees,
    m_per_tree   = m_per_tree,
    tree_index   = tree_index,
    pooled_point = pooled_point,
    se           = NULL,
    imputed_mask = imputed_mask,
    fits         = all_fits,
    fit          = NULL,
    draws_method = draws_method
  )
}

# Internal: shared-GNN path — fit once on reference_tree, recompute only
# the BM baseline per posterior tree, reuse the trained GNN.
run_shared_gnn <- function(traits, trees, m_per_tree,
                           species_col, trait_types, multi_proportion_groups,
                           log_transform, missing_frac, covariates,
                           epochs, verbose, seed, reference_tree,
                           draws_method = "mc_dropout", gnn = FALSE, ...) {
  T_trees <- length(trees)
  M_total <- T_trees * m_per_tree
  dots <- list(...)
  use_conformal <- identical(draws_method, "conformal")
  if (verbose) {
    cat(sprintf("multi_impute_trees (share_gnn=TRUE): %d trees x %d imputations = %d datasets\n",
                T_trees, m_per_tree, M_total))
    if (isTRUE(gnn)) {
      cat("  Training GNN once on reference tree...\n")
    } else {
      cat("  GNN disabled; fitting the reference-tree baseline only...\n")
    }
  }

  # Fit on the reference tree — this is the expensive step, done ONCE.
  res_ref <- impute(
    traits = traits, tree = reference_tree,
    species_col = species_col, trait_types = trait_types,
    multi_proportion_groups = multi_proportion_groups,
    log_transform = log_transform, missing_frac = missing_frac,
    n_imputations = m_per_tree, covariates = covariates,
    epochs = epochs, verbose = FALSE,
    seed = seed,
    gnn = gnn, ...
  )
  fit_ref    <- res_ref$fit
  data_ref   <- res_ref$data
  splits_ref <- res_ref$splits

  all_datasets <- vector("list", M_total)
  tree_index   <- integer(M_total)
  imputed_mask <- NULL
  se_mean       <- NULL
  pooled_mean   <- NULL
  pooled_n     <- 0L
  trait_cols   <- setdiff(names(traits), species_col)
  idx <- 0L
  # Per-tree Pagel's lambda from each tree's fit_baseline() (NULL only for
  # baselines built before the lambda fields existed). One entry per tree (length T_trees, not M_total).
  lambda_per_trait_by_tree <- vector("list", T_trees)
  older <- unconverged <- integer(0)   # trees with trouble in the joint model

  for (t in seq_len(T_trees)) {
    if (verbose) cat(sprintf("  Tree %d/%d: baseline only...", t, T_trees))
    t0 <- proc.time()

    # Capture the resolved baseline config from the reference fit
    config <- res_ref$fit$model_config
    baseline_arg <- function(name, default) {
      val <- dots[[name]]
      if (is.null(val) || length(val) == 0L) val <- config[[name]]
      if (is.null(val) || length(val) == 0L) default else val
    }

    # Do not pass graph_ref here. The shared GNN keeps the reference-tree
    # graph inside fit_ref for prediction, but each tree-specific baseline
    # must recompute its own cophenetic distances and phylogenetic covariance.
    #
    # gnn = FALSE (S3, docs/dev-log/arc/2026-09-18-gnn-off-contract.md):
    # fit each tree's baseline tax-free (splits = NULL, every observed cell
    # informs every other cell), matching the production `baseline_full`
    # semantics fit_pigauto()/impute() use elsewhere. So does the "columns"
    # network; "legacy" keeps the held-out splits_ref fit.
    full <- isFALSE(gnn) || identical(config$network, "columns")
    # S5b: for `full` (splits = NULL below, production-baseline
    # semantics) there are no validation cells for this per-tree refit to
    # re-decide "auto" with, so reuse the reference tree's own per-trait
    # route (fit_ref$model_config$predict_method_by_trait, from its own
    # held-out `baseline`) via predict_route. For "legacy" (splits_ref
    # below, real validation cells), let "auto" re-decide per tree as
    # usual -- no predict_route override needed.
    predict_route_arg <- if (full) {
      baseline_arg("predict_method_by_trait", NULL)
    } else {
      NULL
    }
    # The reference fit has already said which traits ignore the covariates.
    quiet_routes <- if (isFALSE(gnn)) .muffle_covariate_routes else identity
    splits_t <- if (full) NULL else splits_ref
    baseline_t <- .note_trained(data_ref, splits_t, quiet_routes(.fit_baseline_dispatch(
      data_ref,
      trees[[t]],
      splits = splits_t,
      graph = NULL,
      # Replay all the config options (joint_solver / predict_method /
      # joint_refine_iter added here -- pre-existing omission, now
      # load-bearing since gnn = FALSE fits go through the joint /
      # threshold-joint baseline dispatch more often than the GNN-on
      # default):
      lambda_mode = baseline_arg("lambda_mode", "estimate"),
      # Fits recorded before discrete_lambda existed used lambda = 1.
      discrete_lambda = baseline_arg("discrete_lambda", "fixed_1"),
      multi_obs_aggregation = baseline_arg("multi_obs_aggregation", "hard"),
      em_iterations = baseline_arg("em_iterations", 0L),
      em_tol = baseline_arg("em_tol", 1e-3),
      em_offdiag = baseline_arg("em_offdiag", FALSE),
      joint_solver = baseline_arg("joint_solver", "inhouse"),
      predict_method = baseline_arg("predict_method", "auto"),
      joint_refine_iter = baseline_arg("joint_refine_iter", 0L),
      predict_route = predict_route_arg,
      predict_method_explicit = TRUE,
      seed = .offset_seed(seed, t),
      # The reference fit has already said which model ran and why.
      earlier = fit_ref$baseline, final = FALSE
    )))
    if (identical(baseline_t$joint_model, "fallback") &&
        identical(fit_ref$baseline$joint_model, "two_part")) older <- c(older, t)
    if (!is.null(baseline_t$joint_latent) &&
        !isTRUE(baseline_t$joint_latent$converged)) unconverged <- c(unconverged, t)
    # NULL only for baselines built before lambda_per_trait existed.
    lambda_per_trait_by_tree[[t]] <- baseline_t$lambda_per_trait
    # draws_method = "conformal": a single deterministic pass per
    # tree, then draw m_per_tree completions from the conformal scores held
    # on fit_ref (calibrated once, on the reference tree) via the same
    # sampling helper multi_impute() uses. draws_method = "mc_dropout"
    # (default): ask predict() for m_per_tree passes. A single pass is a
    # deterministic point prediction conditional on the fitted state;
    # multiple passes add baseline perturbations, with GNN dropout
    # contributing further variation when the GNN is enabled.
    # predict() seeds its draws from the fit's seed, so give each tree its own.
    fit_t <- fit_ref
    if (!is.null(seed)) {
      fit_t$model_config$seed <- .offset_seed(seed, (t - 1L) * m_per_tree)
      # Several networks (`gnn_fits`): each keeps a seed of its own.
      fit_t$networks <- lapply(fit_t$networks, function(f) {
        f$model_config$seed <- .offset_seed(f$model_config$seed, (t - 1L) * m_per_tree)
        f
      })
    }
    pred_t <- stats::predict(fit_t, return_se = TRUE,
                              n_imputations = if (use_conformal) 1L else m_per_tree,
                              baseline_override = baseline_t)

    # Build completed data.frames (reuse build_completed).  In the share-GNN
    # path, data_ref / fit_ref are tied to the FIRST tree's preprocess pass;
    # since input row order is independent of the tree (it depends only on
    # the input data.frame's species column), we can reuse data_ref's
    # input_row_order across all trees.  (Multi-obs reordering fix, 2026-04-26.)
    input_row_order <- data_ref$input_row_order

    if (use_conformal) {
      # res_ref$imputed_mask does not depend on the tree (only on which
      # cells are NA in `traits`), so it is safe to reuse across trees --
      # matching the imputed_mask capture below, which is likewise set once.
      completed_list <- .conformal_draws(traits, pred_t, res_ref$imputed_mask,
                                         fit_ref$trait_map, m_per_tree,
                                         species_col = species_col,
                                         seed = .offset_seed(seed, (t - 1L) * m_per_tree),
                                         input_row_order = input_row_order)
    } else {
      completed_list <- lapply(seq_len(m_per_tree), function(k) {
        one <- if (!is.null(pred_t$imputed_datasets)) pred_t$imputed_datasets[[k]]
               else pred_t$imputed
        build_completed(traits, one, species_col,
                        input_row_order = input_row_order,
                        trait_map = fit_ref$trait_map)$completed
      })
    }

    for (k in seq_len(m_per_tree)) {
      idx <- idx + 1L
      completed_i <- completed_list[[k]]
      all_datasets[[idx]] <- completed_i
      tree_index[idx]     <- t
      if (is.null(imputed_mask)) imputed_mask <- res_ref$imputed_mask

      # Pool from the user-facing completed data sets, not raw pred_t$imputed:
      # completed_i is already in input row order, preserves species_col and
      # observed cells, and represents each of the m_per_tree draws.
      if (is.null(pooled_mean)) {
        pooled_mean <- completed_i
        for (nm in trait_cols) {
          if (is.numeric(completed_i[[nm]])) {
            pooled_mean[[nm]] <- as.numeric(completed_i[[nm]])
          }
        }
      } else {
        for (nm in trait_cols) {
          if (is.numeric(completed_i[[nm]])) {
            pooled_mean[[nm]] <- .add_to_mean(pooled_mean[[nm]], as.numeric(completed_i[[nm]]), pooled_n)
          }
        }
      }
      pooled_n <- pooled_n + 1L
    }

    # Running sum for SE. pred_t$se is in prediction/internal row order, so
    # align it to the user's input rows before returning it beside pooled_point.
    if (!is.null(pred_t$se)) {
      m_se <- as.matrix(pred_t$se)
      if (!is.null(input_row_order)) {
        row_idx <- match(seq_len(nrow(traits)), input_row_order)
        m_se <- m_se[row_idx, , drop = FALSE]
        rownames(m_se) <- rownames(traits)
      }
      se_mean <- if (is.null(se_mean)) m_se else .add_to_mean(se_mean, m_se, t - 1L)
    }

    if (verbose) {
      elapsed <- (proc.time() - t0)[["elapsed"]]
      cat(sprintf(" done (%.1fs)\n", elapsed))
    }
  }
  if (length(older)) {
    warning("The joint model for all traits could not be fitted with tree(s) ",
            paste(older, collapse = ", "), ". pigauto used its older method (one ",
            "tree signal shared by the traits) there.", call. = FALSE)
  }
  if (length(unconverged)) {
    warning("The joint model for all traits did not fully converge with tree(s) ",
            paste(unconverged, collapse = ", "), ". The filled values come from ",
            "its last step there; check them, or try fewer traits.", call. = FALSE)
  }

  pooled_point <- pooled_mean
  pooled_se <- se_mean

  list(
    datasets     = all_datasets,
    m            = M_total,
    n_trees      = T_trees,
    m_per_tree   = m_per_tree,
    tree_index   = tree_index,
    pooled_point = pooled_point,
    se           = pooled_se,
    imputed_mask = imputed_mask,
    fit          = fit_ref,
    fits         = NULL,
    draws_method = draws_method,
    # List of length T_trees (indexed like tree_index's distinct values),
    # each element the per-tree baseline's lambda_per_trait. NULL entries
    # only for baselines built before this field existed.
    lambda_per_trait_by_tree = lambda_per_trait_by_tree
  )
}


#' @rdname multi_impute_trees
#' @param x A \code{pigauto_mi_trees} object.
#' @section Printing:
#' Prints the number of trees and data sets, the targeted cells and, for the
#' default draws, whether the fits converged and the next step. The `...`
#' argument is currently unused.
#' @return The print method returns `x` invisibly.
#' @export
print.pigauto_mi_trees <- function(x, ...) {
  if (identical(x$draws_method, "joint")) {
    cat("pigauto multiple imputation over trees (one joint model on each tree, REML)\n")
    cat(sprintf("  Trees    : %d\n  Data sets: %d (%d for each tree)\n", x$n_trees, x$m, x$m_per_tree))
    cat(sprintf("  Cells    : %d targeted / %d total (%s)\n", sum(x$imputed_mask), length(x$imputed_mask),
                .fmt_pct(100 * mean(x$imputed_mask))))
    bad <- x$posterior$bad_trees
    part <- setdiff(x$posterior$not_converged, bad)
    few <- function(i) paste0(paste(utils::head(i, 10L), collapse = ", "), if (length(i) > 10L) ", ...")
    cat("  Fits     : ", if (length(bad)) paste0("not reliable on tree ", few(bad)) else if (!length(part)) "converged on all trees",
        if (length(bad) && length(part)) "; ", if (length(part)) paste0("the draws can be used, but the best fit did not fully converge on tree ", few(part)), "\n", sep = "")
    cat("\n  Tree of data set i: mi$trees[[mi$tree_index[i]]]\n")
    cat("  Next: with_imputations(mi, function(d, tree) ...), then pool_mi()\n")
    return(invisible(x))
  }
  T_trees    <- x$n_trees
  m_per_tree <- x$m_per_tree
  M_total    <- x$m

  # Count rows and traits from the first dataset
  d1 <- x$datasets[[1]]
  trait_cols <- setdiff(names(d1), x$species_col)
  n_rows <- nrow(d1)

  total_cells <- length(x$imputed_mask)
  n_imp_cells <- sum(x$imputed_mask)
  pct <- if (total_cells > 0) 100 * n_imp_cells / total_cells else 0

  method_label <- switch(x$draws_method %||% "mc_dropout",
    mc_dropout = if (x$m_per_tree == 1L) {
      "mc_dropout method; single deterministic prediction"
    } else {
      "mc_dropout method; baseline perturbations with optional GNN dropout"
    },
    conformal  = "conformal method; trait-specific sampling",
    x$draws_method
  )
  cat("pigauto experimental posterior-tree prediction sensitivity\n")
  cat(sprintf("  Trees     : %d posterior phylogenies\n", T_trees))
  cat(sprintf("  Per tree  : %d dataset(s) (%s)\n",
              m_per_tree, method_label))
  cat(sprintf("  Total     : %d completed data sets\n", M_total))
  cat(sprintf("  Rows      : %d\n", n_rows))
  cat(sprintf("  Traits    : %d -- %s\n", length(trait_cols),
              paste(trait_cols, collapse = ", ")))
  cat(sprintf("  Cells     : %d targeted / %d total (%s)\n",
              n_imp_cells, total_cells, .fmt_pct(pct)))

  cat("\n  Access datasets:           mi$datasets[[i]]\n")
  cat("  Tree index for dataset i: mi$tree_index[i]\n")
  cat("  Downstream inference:     unsupported for this path\n")
  invisible(x)
}

# Mean of n + 1 values from the mean of the first n and the next one. A sum could be
# infinite when the mean is not, and a measured value (the same in every table)
# stays exactly as it is.
.add_to_mean <- function(mean, x, n) {
  new <- mean * (n / (n + 1)) + x / (n + 1)
  same <- which(mean == x)
  new[same] <- mean[same]
  new
}
