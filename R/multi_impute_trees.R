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

#' Several completed data sets over a sample of trees
#'
#' A phylogeny is never known exactly. Give `multi_impute_trees()` a sample of plausible trees (e.g., from the
#' posterior of a Bayesian tree analysis). It runs [multi_impute()] on each, so every completed data set belongs to
#' one tree, and a regression pooled with [with_imputations()] and [pool_mi()] carries the uncertainty of the gaps
#' and of the tree. Use it when you are unsure of the tree; with one tree, use [multi_impute()].
#'
#' A tree is treated as a missing value, as in Nakagawa and de Villemereuil (2019): each data set is one draw of
#' the tree and of the gaps given it, and Rubin's rules combine them. They recommend 50 trees or more, so the
#' default takes 50 trees with one data set each.
#'
#' @inheritParams multi_impute
#' @param profile_precision `"default"` or `"fast"`, for the default draws only: how variances and covariances are
#'   drawn in tables with yes/no, ordered, unordered or zero-heavy traits. `"default"` takes about 1,000 points of the
#'   likelihood for 11 traits; `"fast"` takes 100 to 250, for a first look (about 4 times as quick with 11 traits). Its
#'   pooled standard errors were on average 7% smaller than the default's with 150 species, within 2% with 1,000 and
#'   3,000, and 11% larger with 10,000, and a pooled slope was typically 0.2 standard errors away. Tables of numbers
#'   only always get accurate draws.
#' @param traits data.frame as in [multi_impute()] and [impute()].
#' @param trees list of `phylo` objects (`multiPhylo` or a plain list). Tip sets may differ: input species not in
#'   a tree stay in the data sets but are not filled there, and tips without trait rows count as all-missing rows.
#'   (The deprecated methods with `share_gnn = TRUE` need a common tip set, with the reference tree if given; input
#'   species absent from the reference tree are not filled.) Trees from BirdTree.org (Jetz et al. 2012) are one
#'   example; [trees300] has 50 posterior trees for [avonet300].
#' @param n_trees integer (default `50`): trees used with the default draws; of a longer sample, evenly spread
#'   ones are taken. With fewer trees, all are used and each gets several data sets. [pool_mi()] treats all data
#'   sets as independent, so with few trees standard errors can be too small.
#' @param m_per_tree completed data sets per tree. Default `NULL`: one with `n_trees` trees or more, else as many
#'   as give at least `n_trees` data sets. With the deprecated methods the default is one and all trees are used.
#' @param draws_method character: `"joint"` (default; draws that can be pooled, see "The default draws").
#'   `"mc_dropout"` and `"conformal"` are deprecated; see "Deprecated draw methods".
#' @param covariates data.frame or matrix of environmental values with no `NA`, passed to [impute()]; rows are
#'   matched as there, and cover the modelled species or rows, also tips without trait rows. Default `NULL`.
#' @param verbose logical (default `TRUE`): print progress; with the default draws a bar with the trees done and
#'   the time left (outside an interactive session, a line after each tenth).
#' @param seed optional integer, the base random seed (see "Reproducibility"). Default `NULL` uses the current
#'   random numbers.
#' @param threads The most threads the call asks for, or `NULL` (default); see [impute()]. With the default draws
#'   and a number above 1 (here or in `options(pigauto.threads = )`), several trees are fitted side by side, each
#'   in its own forked R process with 1 thread, no more than `threads`, the number of trees or what this process
#'   may use. With `NULL` and no option they run one after the other, because each process holds its own fit (plan
#'   for memory that grows with processes). They also run one after the other on Windows, in RStudio, with
#'   `options(parallelly.fork.enable = FALSE)`, with Apple's matrix library, inside a forked process, and once torch
#'   was loaded (e.g., after `gnn = TRUE`; restart R). With the same `seed`, side by side gives the same results as
#'   `threads = 1` apart from recorded times; with `seed = NULL`, side by side draws one seed from the current
#'   stream, so data sets differ from a 1-thread run.
#' @param ... Other arguments. With the default draws they go to [multi_impute()] on each tree, so
#'   `species_slopes`, `slope_x` and `row_group` work; settings of the fit such as `clamp_outliers` or
#'   `safety_floor` are not used, and a message names them. With the deprecated methods they go to [impute()], and
#'   `clamp_outliers`, `clamp_factor`, `match_observed` and `pmm_K` need `share_gnn = FALSE`.
#' @param share_gnn,reference_tree,gnn,epochs,missing_frac \[Deprecated\] Only for `"mc_dropout"` and
#'   `"conformal"` (and `gnn = TRUE` is deprecated). `share_gnn = TRUE` (default) needs the same tips in all trees
#'   and, with `gnn = TRUE`, trains one network on a reference tree and reuses it; `FALSE` fits each tree.
#'   `reference_tree`: that tree (`NULL`: the maximum clade credibility tree from \pkg{phangorn}, else
#'   `trees[[1]]`). `gnn` (default `FALSE`): train a network. `epochs` (`NULL`: 500, or 2000 with
#'   `network = "legacy"`; needs `gnn = TRUE`). `missing_frac` (`0.25`): share held out.
#'
#' @return A `"pigauto_mi_trees"` object (also a `"pigauto_mi"`) with:
#'   \describe{
#'     \item{datasets}{`m` data.frames; measured values preserved, gaps filled with draws (default) or predictions
#'       given the tree. A gap can stay `NA`, e.g. when its species is not in that tree.}
#'     \item{m, n_trees, m_per_tree, tree_index, trees}{Number of data sets (`n_trees * m_per_tree`), trees used,
#'       data sets per tree, the place in `trees` of the tree of each data set, and the trees used (the picked
#'       ones from a longer sample).}
#'     \item{pooled_point}{One filled data.frame for reporting, not inference: the mean over the data sets that
#'       fill a number and the most frequent class (deprecated methods: mean over all data sets, `NA` if one is
#'       `NA`; classes from the first data set).}
#'     \item{se}{Only on the shared path: mean of the per-tree uncertainty summaries of [predict.pigauto_fit()],
#'       descriptive, not a pooled SE. Else `NULL`.}
#'     \item{imputed_mask}{Input rows by traits: `TRUE` for a gap in a fitted row (maybe still `NA`). With trees of
#'       different tips the default draws mark a cell when some tree has its species; with `share_gnn = FALSE` the
#'       mask is that of the first tree only, so use `is.na(traits)`.}
#'     \item{mi_workflow}{`"pigauto_posterior_mi_v1"` (default draws): [with_imputations()] and [pool_mi()] take
#'       them. `"pigauto_tree_sensitivity_diagnostic"` otherwise: not poolable.}
#'     \item{posterior}{Default draws only: `converged` (all trees), `not_converged`, `bad_trees` (trees with
#'       unreliable draws), `sampling$ok`, `row_model` (several rows per species; from the first tree with gaps)
#'       and `by_tree` (what [multi_impute()] returns per tree, without the values per cell).}
#'     \item{draws_method, species_col, share_gnn}{The argument used, the species column, and whether the shared
#'       path was used.}
#'     \item{fit, fits, reference_tree, lambda_per_trait_by_tree}{Shared path: the reference fit, its tree and,
#'       for each tree, the `lambda_per_trait` of [fit_baseline()] (values can be fixed rather than estimated; in
#'       the older model 1 for a categorical column is not an estimate). `share_gnn = FALSE`: `fits`, one per
#'       tree. Else `NULL`.}
#'   }
#'
#' @section The default draws:
#' With `draws_method = "joint"` each tree gets the joint model of [multi_impute()] with its own fit: all trait
#' types, covariates, compositions and several rows per species work as there, and the time is one
#' [multi_impute()] call per tree. **Analyse each data set with its own tree:** [with_imputations()] passes it when
#' your function has an argument `tree`; `mi$trees[[mi$tree_index[i]]]` is the tree of data set `i`. The trees are
#' taken as given: traits do not change how likely a tree is. To see only how far a prediction depends on the tree,
#' run [impute()] on each tree; those tables leave out the uncertainty of the gaps, so do not pool them (see
#' [Does my tree matter?](https://itchyshin.github.io/pigauto/articles/tree-uncertainty.html)).
#'
#' @section Reproducibility:
#' With the default draws, the first tree used gets `seed`, the second `seed + 1`, and so on. With the deprecated
#' methods, for tree \eqn{t} of the supplied list: `share_gnn = FALSE` fits it with `seed + t - 1`; with `TRUE`
#' the reference fit gets `seed` and each tree's baseline `seed + t`. No tree and draw share random numbers:
#' `"conformal"` draw \eqn{k} uses `seed + (t - 1) * m_per_tree + k`; `"mc_dropout"` with `m_per_tree > 1` has a
#' stream per tree, set from its fit seed (`share_gnn = FALSE`) or from `seed + (t - 1) * m_per_tree` (`TRUE`).
#' Single predictions set no new seed. Use a seed well below `.Machine$integer.max`. With `seed = NULL` the current
#' stream is used.
#'
#' @section Deprecated draw methods:
#' `"mc_dropout"` and `"conformal"` and the arguments only they use will be removed in the next version. Their data
#' sets show how sensitive predictions are to the tree and must not be pooled. `"mc_dropout"`: one completion per
#' tree is a deterministic prediction; with `m_per_tree > 1` independent noise on latent cells (baseline SD, plus
#' dropout if `gnn = TRUE`) adds variation, not joint Brownian draws. Yes/no, unordered and the zero part of
#' zero-heavy counts get no noise, so with `gnn = FALSE` they are the same in all completions of one tree.
#' `"conformal"` samples even with `m_per_tree = 1`; continuous, count, ordinal and proportion traits fall back to
#' `se_latent` without a finite score, scores are global (no per-cell Mondrian scores), yes/no and classes are
#' drawn from probabilities, and it can stop for a trait with fewer than 5 measured values. With `share_gnn = TRUE`
#' the network, reference graph, blend weights and conformal scores come from the reference fit and are reused,
#' and only the baseline is recomputed per tree; the `"columns"` network adds to that baseline without reading it,
#' the legacy one reads it. With `safety_floor = TRUE` the mean and its three weights (`r_cal_bm`, `r_cal_gnn`,
#' `r_cal_mean`) are also computed once on the reference tree. No direction or size of bias in tree variance has
#' been established, and none of this validates downstream inference.
#'
#' @importFrom utils head
#'
#' @references
#' Nakagawa S, de Villemereuil P (2019). "A general method for simultaneously accounting for phylogenetic and
#' species sampling uncertainty via Rubin's rules in comparative analysis." *Systematic Biology* 68(4): 632-641.
#'
#' Jetz W, Thomas GH, Joy JB, Hartmann K, Mooers AO (2012). "The global diversity of birds in space and time."
#' *Nature* 491(7424): 444-448.
#'
#' @seealso [with_imputations()] and [pool_mi()], the next two steps; [multi_impute()] for one tree; [trees300].
#'
#' @examples
#' \donttest{
#' data(avonet300, trees300)
#' tree_sample <- trees300[1:3]
#' species <- Reduce(intersect, lapply(tree_sample, function(tree) tree$tip.label))
#' bird <- intersect("Nothoprocta_pentlandii", species)
#' species <- c(bird, head(setdiff(species, bird), 59L))
#' tree_sample <- lapply(tree_sample, ape::keep.tip, tip = species)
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
#'
#' # How far does one prediction depend on the tree? impute() on each tree.
#' one <- birds[, "Mass", drop = FALSE]
#' one[bird, "Mass"] <- NA
#' predicted_g <- vapply(tree_sample, function(tree) {
#'   impute(one, tree, seed = 7L, verbose = FALSE)$completed[bird, "Mass"]
#' }, numeric(1))
#' range(predicted_g)   # sensitivity to these three trees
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
