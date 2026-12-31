#' Check whether traits and a tree are ready for pigauto
#'
#' Inspect declared inputs without constructing a phylogenetic graph or fitting
#' a model. The check is intended to make input problems and likely compute
#' scale visible before calling [impute()]. The result also holds a short
#' code (`fingerprint`) that changes when the inputs change. Use it to see
#' whether two checks were run on the same inputs. It is not a security code.
#'
#' @param traits A data.frame of traits, with row names or a species column.
#'   Infinite values are an error; use `NA` for a missing value.
#' @param tree A `phylo` tree.
#' @param species_col Optional name of the column in the \code{traits} data
#'   frame that contains species identities.
#' @param trait_types Optional named type overrides passed to
#'   [preprocess_traits()].
#' @param ordinal_levels Optional named list giving the order of ordinal
#'   levels, applied before type detection so the report shows the same
#'   types the matching [impute()] call will use. Invalid declarations are
#'   reported as errors rather than thrown. See [impute()] / [read_traits()].
#' @param multi_proportion_groups Optional named composition groups passed to
#'   [preprocess_traits()].
#' @param covariates Optional environmental covariates passed to
#'   [preprocess_traits()]. Non-finite values are an error. With one row per
#'   species, put the species names in the row names: a species in `traits` without
#'   a row of its name is an error, and rows of other species are ignored. A species of the
#'   tree needs a row too, also if it is not in `traits`; otherwise cut the tree first with
#'   [ape::keep.tip()]. A table
#'   without names, or with plain row numbers, is paired by position and needs one
#'   row for each row of `traits`.
#' @param gnn Whether the planned imputation will use the graph neural network.
#'   The default `FALSE` skips the torch runtime probe, matching [impute()]'s
#'   default. Set `TRUE` to also check that torch works.
#' @param threads The total number of threads you plan to use over all
#'   `workers`, or `NULL` (default). The report gives the share of one worker.
#'   With `NULL`, one worker gets the default described in [impute()]; several
#'   workers share what this R process may use, each with no more than that
#'   default. A number above what the process may use is lowered, and the report
#'   says so in `messages`.
#' @param workers The number of R processes you plan to run at once, a whole
#'   number of 1 or more (default 1). Each gets `threads` divided by `workers`,
#'   rounded down and at least 1. pigauto does not start them. In each one, give
#'   that number as `threads`.
#' @return A list of class `pigauto_check` containing a schema version, status,
#'   readiness flag, a short input code (`fingerprint`), input summaries, structured
#'   messages, and `compute`, a list about threads:
#'   \describe{
#'     \item{allowed, allowed_from}{The most threads this R process may use, and
#'       what sets that limit.}
#'     \item{asked}{The number asked for by `threads` or
#'       `options(pigauto.threads)`, or `NA`.}
#'     \item{total, workers, threads_per_worker}{The total planned, the number of
#'       workers, and the threads for each.}
#'     \item{blas, blas_max}{The matrix library found, and the most threads it was
#'       built for. `NA` if not known.}
#'     \item{blas_threads, openmp_threads, torch_threads}{What each library
#'       reports when asked for that number for a moment. `NA` if not known, and
#'       for 'torch' if it is not loaded. A reported number does not prove that
#'       so many threads are used.}
#'     \item{controlled}{`FALSE` if neither the matrix library nor OpenMP can be
#'       set here.}
#'     \item{tested}{`TRUE` for OpenBLAS with OpenMP on Linux, the only
#'       combination tested.}
#'   }
#' @section Reading the result:
#' Printing the result shows its status and, when present, up to three
#' message/action pairs, or more if there are more than three errors. It also
#' shows every note about a trait that is not log-transformed only because of a
#' few zero or negative values, and about a trait with only 3 to 9 measured
#' values. Inspect `check$messages` for the complete table and
#' follow its `action` column. The four status values mean:
#'
#' * `"ready"`: the implemented checks found no errors or warnings.
#' * `"ready_with_warnings"`: review the warnings before deciding to fit.
#' * `"error"`: repair the reported problems before calling [impute()].
#' * `"not_needed"`: all matched target cells are observed, so no imputation
#'   is needed. Use [cross_validate()] to assess prediction instead.
#'
#' `check$ready` is `TRUE` for `"ready"` and `"ready_with_warnings"`: the
#' current input checks found no errors, though warnings may remain. It is
#' `FALSE` for `"error"` and `"not_needed"`. Review any warnings and assess
#' whether a model is scientifically suitable for your data separately.
#' Inspect `check$species` and `check$traits` to confirm species matching
#' and trait declarations.
#' @seealso [impute()], the next step; [read_traits()] and [read_tree()] to read your files.
#' @examples
#' tree <- ape::read.tree(text = "((a:1,b:1):1,c:2);")
#' traits <- data.frame(x = c(1, NA, 3), row.names = tree$tip.label)
#' check <- check_pigauto(traits, tree)
#' check
#' check$ready
#' check$messages
#'
#' # An input error is returned as a report with a suggested action.
#' bad_tree <- tree
#' bad_tree$edge.length <- NULL
#' check_pigauto(traits, bad_tree)
#' @export
check_pigauto <- function(traits, tree, species_col = NULL,
                          trait_types = NULL,
                          multi_proportion_groups = NULL,
                          covariates = NULL,
                          gnn = FALSE,
                          ordinal_levels = NULL, threads = NULL, workers = 1L) {
  if (!is.logical(gnn) || length(gnn) != 1L || is.na(gnn)) {
    stop("`gnn` must be TRUE or FALSE.", call. = FALSE)
  }
  force(traits)
  compute <- .thread_report(threads, workers)
  .local_threads(compute$threads_per_worker)
  check <- .check_pigauto_internal(
    traits, tree, species_col, trait_types, multi_proportion_groups,
    log_transform = TRUE, covariates = covariates,
    probe_runtime = isTRUE(gnn),
    ordinal_levels = ordinal_levels
  )$check
  note <- function(code, field, text, action) {
    check$messages <<- .check_pigauto_add(check$messages, "warning", code, field, text, action)
    if (identical(check$status, "ready")) check$status <<- "ready_with_warnings"
  }
  if (!is.null(compute$lowered)) {
    note("threads_lowered", "threads", compute$lowered, "Ask for fewer threads, or correct the limit.")
  }
  if (compute$workers > compute$total) {
    note("more_workers_than_threads", "workers",
         sprintf("%d workers with 1 thread each use more than the %d thread%s asked for or allowed.", compute$workers,
                 compute$total, if (compute$total == 1L) "" else "s"), "Start fewer workers.")
  }
  compute$lowered <- NULL
  check$compute <- compute
  check
}

.check_pigauto_messages <- function() {
  data.frame(code = character(), field = character(), text = character(),
             action = character(), severity = character(),
             stringsAsFactors = FALSE)
}

.check_pigauto_add <- function(messages, severity, code, field, text, action) {
  rbind(messages, data.frame(code = code, field = field, text = text,
                             action = action, severity = severity,
                             stringsAsFactors = FALSE))
}

.check_pigauto_fingerprint <- function(traits, tree, species_col, trait_types,
                                        multi_proportion_groups,
                                        covariates = NULL) {
  canonical <- list(
    traits = traits,
    tree = list(tip.label = tree$tip.label, edge = tree$edge,
                edge.length = tree$edge.length, Nnode = tree$Nnode),
    species_col = species_col, trait_types = trait_types,
    multi_proportion_groups = multi_proportion_groups,
    covariates = covariates
  )
  path <- tempfile("pigauto-check-", fileext = ".xdr")
  on.exit(unlink(path), add = TRUE)
  writeBin(serialize(canonical, NULL, version = 2L, xdr = TRUE), path)
  list(algorithm = "md5-xdr-v1", value = unname(tools::md5sum(path)),
       scope = "declared traits, tree topology/lengths, species and type declarations")
}

.check_pigauto_cuda_available <- function() {
  tryCatch(torch::cuda_is_available(), error = function(e) FALSE)
}

.check_pigauto_mps_available <- function() {
  if (!"backends_mps_is_available" %in% getNamespaceExports("torch")) return(FALSE)
  tryCatch(torch::backends_mps_is_available(), error = function(e) FALSE)
}

.check_pigauto_select_device <- function(cuda_available, mps_available) {
  if (isTRUE(cuda_available)) "cuda" else if (isTRUE(mps_available)) "mps" else "cpu"
}

.check_pigauto_probe_device <- function(device, tensor_fun = torch::torch_tensor) {
  probe <- tryCatch(tensor_fun(1, device = device), error = function(e) e)
  if (inherits(probe, "error")) {
    return(list(ok = FALSE, detail = paste0(device, " scalar tensor probe failed: ", conditionMessage(probe))))
  }
  list(ok = TRUE, detail = paste0(device, " scalar tensor probe succeeded"))
}

.check_pigauto_torch_is_installed <- function() {
  tryCatch(torch::torch_is_installed(), error = function(e) e)
}

.check_pigauto_runtime <- function() {
  out <- list(torch_package = requireNamespace("torch", quietly = TRUE),
              torch_is_installed = FALSE, device = "unavailable",
              unavailable = TRUE, detail = "torch package is not installed")
  if (!out$torch_package) return(out)
  installed <- .check_pigauto_torch_is_installed()
  if (inherits(installed, "error") || !isTRUE(installed)) {
    out$detail <- if (inherits(installed, "error")) conditionMessage(installed) else "torch runtime is not installed"
    return(out)
  }
  .limit_torch()
  cuda <- .check_pigauto_cuda_available()
  mps <- .check_pigauto_mps_available()
  out$device <- .check_pigauto_select_device(cuda, mps)
  probe <- .check_pigauto_probe_device(out$device)
  out$torch_is_installed <- TRUE
  out$unavailable <- !isTRUE(probe$ok)
  out$detail <- probe$detail
  out
}

.check_pigauto_internal <- function(traits, tree, species_col = NULL,
                                    trait_types = NULL,
                                    multi_proportion_groups = NULL,
                                    log_transform = TRUE, covariates = NULL,
                                    probe_runtime = TRUE,
                                    ordinal_levels = NULL) {
  messages <- .check_pigauto_messages()
  empty <- list(names = character(), examples = character(), count = 0L,
                consequence = "")
  if (!is.data.frame(traits)) {
    messages <- .check_pigauto_add(messages, "error", "traits_not_data_frame", "traits",
                                    "`traits` must be a data.frame.", "Supply a data.frame.")
  }
  if (!inherits(tree, "phylo")) {
    messages <- .check_pigauto_add(messages, "error", "tree_not_phylo", "tree",
                                    "`tree` must inherit from `phylo`.", "Supply an ape phylo tree.")
  }
  if (nrow(messages) > 0L) return(.check_pigauto_finish(messages, empty, empty, empty, empty, empty, NULL))

  # Apply declared ordinal orders before fingerprinting and preprocessing, so
  # the report describes the same coerced input the matching impute() call
  # will fit. check_pigauto() reports input problems instead of throwing, so
  # a bad declaration becomes an error entry here.
  if (!is.null(ordinal_levels)) {
    coerced <- tryCatch(.apply_ordinal_levels(traits, ordinal_levels),
                        error = function(e) e)
    if (inherits(coerced, "error")) {
      messages <- .check_pigauto_add(
        messages, "error", "ordinal_levels_invalid", "ordinal_levels",
        conditionMessage(coerced),
        "Repair `ordinal_levels` and run check_pigauto() again.")
      return(.check_pigauto_finish(messages, empty, empty, empty, empty, empty, NULL))
    }
    traits <- coerced
  }

  fingerprint <- .check_pigauto_fingerprint(traits, tree, species_col, trait_types,
                                             multi_proportion_groups, covariates)
  input_n <- nrow(traits)
  if (!is.null(species_col)) {
    if (!species_col %in% names(traits)) {
      messages <- .check_pigauto_add(messages, "error", "species_column_missing", "species_col",
                                      "The requested species column is absent.", "Choose an existing column.")
      ids <- character()
    } else ids <- .as_species_names(traits[[species_col]])
    mode <- "species_col"
  } else {
    ids <- .row_names_text(traits)
    mode <- "rownames"
    if (is.null(ids) || anyDuplicated(ids)) {
      messages <- .check_pigauto_add(messages, "error", "duplicate_or_missing_rownames", "rownames",
                                      "Row names must be present and unique when `species_col` is NULL.",
                                      "Supply unique row names or use `species_col`.")
    }
  }
  if (length(ids) && (anyNA(ids) || any(!nzchar(ids)))) {
    messages <- .check_pigauto_add(messages, "error", "missing_species_id", "species",
                                    "Species identifiers cannot be missing or empty.", "Repair species identifiers.")
  }
  tips <- tree$tip.label %||% character()
  edge <- tree$edge
  edge_length <- tree$edge.length
  if (is.null(edge_length) || length(edge_length) != nrow(edge %||% matrix(, 0, 2))) {
    messages <- .check_pigauto_add(messages, "error", "branch_length_missing_or_wrong", "tree$edge.length",
                                    "Tree branch lengths are missing or have the wrong length.", "Supply one finite length per edge.")
  } else if (any(!is.finite(edge_length)) || any(edge_length < 0)) {
    messages <- .check_pigauto_add(messages, "error", "branch_length_invalid", "tree$edge.length",
                                    "Tree branch lengths must be finite and non-negative.", "Repair branch lengths.")
  } else if (!is.finite(4 * sum(edge_length))) {
    messages <- .check_pigauto_add(messages, "error", "branch_length_too_large", "tree$edge.length",
                                    "The branch lengths are too large for the computer's numbers.", "Divide them all by the same number.")
  } else if (all(edge_length == 0)) {
    messages <- .check_pigauto_add(messages, "error", "branch_length_all_zero", "tree$edge.length",
                                    "All branch lengths are zero.", "Supply positive branch lengths.")
  } else if (any(edge_length == 0)) {
    messages <- .check_pigauto_add(messages, "warning", "branch_length_zero", "tree$edge.length",
                                    "Some branch lengths are zero.", "Inspect whether zero-length branches are intended.")
  }
  if (anyDuplicated(tips)) messages <- .check_pigauto_add(messages, "error", "duplicate_tree_tip", "tree$tip.label",
                                                             "Tree tip labels must be unique.", "Repair duplicate tree labels.")
  repeated <- if (length(ids)) unique(ids[duplicated(ids)]) else character()
  matched <- intersect(unique(ids), tips)
  data_only <- setdiff(unique(ids), tips)
  tree_only <- setdiff(tips, unique(ids))
  species <- list(mode = mode, species_col = species_col, input_rows = input_n,
                  input_species = length(unique(ids)), tree_tips = length(tips),
                  matched = list(names = matched, examples = utils::head(matched, 8L), count = length(matched), consequence = "modeled rows"),
                  data_only = list(names = data_only, examples = utils::head(data_only, 8L), count = length(data_only), consequence = "kept in completed data but not modeled or filled"),
                  tree_only = list(names = tree_only, examples = utils::head(tree_only, 8L), count = length(tree_only), consequence = "internal all-missing rows only"),
                  repeated = list(state = length(repeated) > 0L, count = length(repeated), names = repeated,
                                  examples = utils::head(repeated, 8L), max = if (length(ids)) max(tabulate(match(ids, unique(ids)))) else 0L))
  if (!is.null(species_col) && length(repeated)) messages <- .check_pigauto_add(messages, "info", "repeated_species_rows", species_col,
                                                                                   sprintf("%d species have more than one row (%s). `species_col` supports this, in impute() and in multi_impute().",
                                                                                           length(repeated), .first_names(repeated)),
                                                                                   "Nothing to fix if the rows are separate measurements. Remove accidental duplicates.")
  branch_status <- if (is.null(edge_length) || length(edge_length) != nrow(edge %||% matrix(, 0, 2)) ||
                       any(!is.finite(edge_length)) || any(edge_length < 0) || all(edge_length == 0)) "error" else if (any(edge_length == 0)) "warning" else "ok"
  tree_summary <- list(tips = length(tips), edges = if (is.null(edge)) 0L else nrow(edge),
                       rooted = isTRUE(ape::is.rooted(tree)), binary = isTRUE(ape::is.binary(tree)),
                       duplicate_labels = anyDuplicated(tips) > 0L,
                       branch = list(status = branch_status,
                                     count = length(edge_length), min = if (length(edge_length)) min(edge_length) else NA_real_,
                                     max = if (length(edge_length)) max(edge_length) else NA_real_,
                                     total = if (length(edge_length)) sum(edge_length) else NA_real_))
  if (!isTRUE(ape::is.rooted(tree))) messages <- .check_pigauto_add(messages, "info", "tree_unrooted", "tree", "Tree is unrooted.", "Rooting is not required by the current preprocessing path.")
  if (!isTRUE(ape::is.binary(tree))) messages <- .check_pigauto_add(messages, "info", "tree_polytomy", "tree", "Tree has a polytomy.", "Resolve only if your analysis requires a binary tree.")

  prepared <- NULL
  trait_table <- data.frame()
  if (!any(messages$severity == "error")) {
    prep_warnings <- character(); prep_messages <- character()
    prepared <- tryCatch(withCallingHandlers(
      preprocess_traits(traits, tree, species_col = species_col, trait_types = trait_types,
                        multi_proportion_groups = multi_proportion_groups,
                        log_transform = log_transform, covariates = covariates),
      warning = function(w) { prep_warnings <<- c(prep_warnings, conditionMessage(w)); invokeRestart("muffleWarning") },
      message = function(m) { prep_messages <<- c(prep_messages, conditionMessage(m)); invokeRestart("muffleMessage") }),
      error = function(e) e)
    if (inherits(prepared, "error")) {
      messages <- .check_pigauto_add(messages, "error", "preprocess_error", "traits", conditionMessage(prepared), "Repair the declared input and run check_pigauto() again.")
      prepared <- NULL
    } else {
      for (w in prep_warnings) messages <- .check_pigauto_add(messages, "warning", "preprocess_warning", "traits", w, "Review the affected input rows.")
      # These notes get their own code and action below.
      prep_messages <- prep_messages[!grepl("^Trait '.*' is not log-transformed because [0-9]+ of its ", prep_messages)]
      for (m in prep_messages) messages <- .check_pigauto_add(messages, "info", "preprocess_message", "traits", trimws(m),
                                                                      if (grepl("no row in `traits`", m, fixed = TRUE)) "Nothing to fix if you do not need these species." else "Review the declared input.")
      trait_table <- .check_pigauto_traits_table(traits, prepared, species_col, trait_types, matched)
      if (isTRUE(log_transform)) {
        for (note in .log_blocked_notes(traits, prepared, species_col, trait_types)) {
          messages <- .check_pigauto_add(
            messages, "info", "log_blocked_by_few_values", note$trait, note$text,
            "Check these values. Correct mistakes or set them to NA; keep values that are real.")
        }
      }
      actionable <- which(nzchar(trait_table$correction))
      for (i in actionable) messages <- .check_pigauto_add(
        messages,
        if (identical(trait_table$type[[i]], "count") && identical(trait_table$type_source[[i]], "auto")) "info" else "info",
        if (identical(trait_table$type[[i]], "count") && identical(trait_table$type_source[[i]], "auto")) "integer_auto_ambiguous" else "trait_declaration_available",
        trait_table$trait[[i]],
        if (identical(trait_table$type[[i]], "count") && identical(trait_table$type_source[[i]], "auto")) paste0("Integer trait `", trait_table$trait[[i]], "` was auto-detected as count and may be a continuous measurement stored as whole numbers.") else paste0("Trait `", trait_table$trait[[i]], "` has an explicit declaration option."),
        trait_table$correction[[i]]
      )
      for (i in seq_len(nrow(trait_table))) {
        nm <- trait_table$trait[[i]]
        if (nm %in% names(traits) && identical(trait_table$type_source[[i]], "auto")) {
          target <- if (is.null(species_col)) .row_names_text(traits) %in% matched else .as_species_names(traits[[species_col]]) %in% matched
          values <- traits[[nm]][target & !is.na(traits[[nm]])]
          if (identical(trait_table$type[[i]], "continuous") && is.numeric(values) && length(values) && all(values >= 0 & values <= 1)) messages <- .check_pigauto_add(messages, "info", "bounded_numeric_may_be_proportion", nm, paste0("Bounded numeric trait `", nm, "` may represent a proportion if its 0-1 scale is semantic."), .check_pigauto_trait_action(nm, "proportion"))
          if (identical(trait_table$type[[i]], "count") && is.integer(values) && any(values == 0L) && !all(values %in% 0:1)) messages <- .check_pigauto_add(messages, "info", "zero_integer_may_be_zi_count", nm, paste0("Integer trait `", nm, "` contains zeros and may be zero-inflated if zeros are a separate process."), .check_pigauto_trait_action(nm, "zi_count"))
        }
      }
      if (any(trait_table$all_missing)) messages <- .check_pigauto_add(messages, "error", "trait_all_missing", "traits", paste0("All values are missing in: ", paste(trait_table$trait[trait_table$all_missing], collapse = ", "), "."), "Supply observed values for every trait or remove it.")
      if (any(trait_table$constant & !trait_table$all_missing)) messages <- .check_pigauto_add(messages, "warning", "trait_constant", "traits", paste0("All measured values are the same, or only one was measured, in: ", paste(trait_table$trait[trait_table$constant & !trait_table$all_missing], collapse = ", "), ".", if (!isTRUE(prepared$multi_obs)) " multi_impute() gives every gap in such a trait that value, so its draws have no spread. It stops if fewer than three values were measured, if all traits are like this, or for a `zi_count` trait with no measured zero."), "Leave the trait out, or review whether it is informative.")
      text_numbers <- .text_numbers(traits, trait_table$trait[trait_table$type %in% c("binary", "categorical") & trait_table$type_source == "auto"])
      for (v in names(text_numbers)) messages <- .check_pigauto_add(messages, "warning", "numbers_as_text", v, text_numbers[[v]], "Correct or remove the values that are not numbers, and make the column numeric. If the numbers are codes of classes, declare the trait in `trait_types`.")
      if (length(ids <- setdiff(.name_columns(traits, prepared, species_col), names(text_numbers)))) messages <- .check_pigauto_add(messages, "warning", "names_as_trait", "traits", .name_columns_note(ids), "Leave the column out of `traits`.")
      for (note in .few_values_notes(prepared)) messages <- .check_pigauto_add(messages, "info", "few_measured_values", note$trait, note$text, "Leave the trait out, or read its draws and intervals with care.")
    }
  }
  # `probe_runtime = FALSE` (impute(gnn = FALSE)) skips the torch device probe
  # entirely: the GNN-off path makes no torch:: call, so a missing or broken
  # torch runtime is not an error for it and must not be touched on its behalf.
  runtime <- if (isTRUE(probe_runtime)) {
    .check_pigauto_runtime()
  } else {
    list(torch_package = NA, torch_is_installed = NA, device = "not_probed",
         unavailable = FALSE, detail = "torch runtime not probed (gnn = FALSE)")
  }
  nothing_to_fill <- nrow(trait_table) > 0L && all(trait_table$n_missing == 0L)
  if (isTRUE(probe_runtime) && !nothing_to_fill &&
      (!isTRUE(runtime$torch_is_installed) || isTRUE(runtime$unavailable))) messages <- .check_pigauto_add(messages, "error", "torch_unavailable", "runtime", runtime$detail, "Run torch::install_torch(), restart R, and try again.")
  n_species <- if (!is.null(prepared)) prepared$n_species else length(matched)
  n_obs <- if (!is.null(prepared)) prepared$n_obs else sum(ids %in% matched)
  p_latent <- if (!is.null(prepared)) prepared$p_latent else NA_integer_
  cells <- as.double(n_species) * as.double(n_species)
  bytes <- 4 * 8 * cells
  gib <- bytes / 1024^3
  size <- list(n_species = n_species, n_obs = n_obs, p_latent = p_latent,
               latent_cells = if (is.na(p_latent)) NA_real_ else as.double(n_obs) * p_latent,
               dense_lower_bound_bytes = bytes, dense_lower_bound_gib = gib,
               note = "Lower bound is four dense double n_species by n_species matrices.",
               memory_class = if (gib < .25) "low" else if (gib < 1) "moderate" else if (gib < 4) "high" else "extreme",
               fit_class = if (n_species < 500) "small" else if (n_species < 2000) "moderate" else if (n_species < 5000) "large" else if (n_species <= 10000) "very_large" else "extreme")
  .check_pigauto_finish(messages, species, tree_summary, trait_table, runtime, size,
                         fingerprint, prepared)
}

.check_pigauto_traits_table <- function(traits, pd, species_col, trait_types, matched) {
  source <- function(nm, type) if (type == "multi_proportion") "group" else if (!is.null(trait_types) && nm %in% names(trait_types)) "override" else "auto"
  target <- if (is.null(species_col)) .row_names_text(traits) %in% matched else .as_species_names(traits[[species_col]]) %in% matched
  # (unnamed: rbind() would take a trait called "deparse.level" for an option)
  do.call(rbind, lapply(unname(pd$trait_map), function(tm) {
    cols <- tm$input_cols %||% tm$name
    observed <- traits[target, cols, drop = FALSE]
    usable <- if (length(cols) > 1L) stats::complete.cases(observed) else !is.na(observed[[1L]])
    vals <- unlist(observed, use.names = FALSE)
    correction <- if (length(cols) == 1L && is.integer(traits[[cols]]) && source(tm$name, tm$type) == "auto") {
      .check_pigauto_trait_action(tm$name, "continuous")
    } else if (tm$type %in% c("proportion", "zi_count") && source(tm$name, tm$type) == "auto") {
      .check_pigauto_trait_action(tm$name, tm$type)
    } else if (tm$type == "multi_proportion") {
      .check_pigauto_group_action(tm$name, cols)
    } else ""
    row_signatures <- if (length(cols) > 1L) apply(observed[usable, , drop = FALSE], 1L, paste, collapse = "\r") else vals[!is.na(vals)]
    transform <- switch(tm$type, continuous = if (isTRUE(tm$log_transform)) "log" else "identity", count = "log1p", ordinal = "z_score", proportion = "logit", zi_count = "binary gate + log1p magnitude", multi_proportion = "CLR", binary = "binary", categorical = "one_hot", tm$type)
    data.frame(trait = tm$name, input_columns = paste(cols, collapse = ","),
               input_class = paste(vapply(observed, function(x) class(x)[1L], character(1)), collapse = ","),
               type = tm$type, type_source = source(tm$name, tm$type),
               transform = transform,
               n_matched_rows = nrow(observed), n_usable = sum(usable),
               n_missing = sum(!usable), missing_fraction = mean(!usable),
               n_species_usable = length(unique((if (is.null(species_col)) .row_names_text(traits) else traits[[species_col]])[target][usable])),
               n_unique_observed = length(unique(vals[!is.na(vals)])),
               all_missing = !any(usable), constant = sum(usable) > 0L && length(unique(row_signatures)) <= 1L,
               correction = correction, stringsAsFactors = FALSE)
  }))
}

# impute() logs a continuous trait only when every value is positive. Say so
# when a few values (one, or up to 5%) are the only reason it is not logged.
# Traits with many zero or negative values are left alone: they are not on a
# scale where a log was ever likely.
# Integer columns are left out: without the negative values they would be counts,
# and preprocess_traits() has its own message about them.
.log_blocked_notes <- function(traits, prepared, species_col, trait_types) {
  ids <- if (is.null(species_col)) .row_names_text(traits) else .as_species_names(traits[[species_col]])
  target <- ids %in% prepared$species_names
  out <- lapply(prepared$trait_map, function(tm) {
    if (!identical(tm$type, "continuous") || isTRUE(tm$log_transform)) return(NULL)
    values <- traits[[tm$name]]
    if (is.integer(values) && !tm$name %in% names(trait_types)) return(NULL)
    text <- .log_blocked_note(tm$name, values[target], ids[target])
    if (!is.null(text)) list(trait = tm$name, text = text)
  })
  unname(Filter(Negate(is.null), out))
}

# Numeric traits with so few measured values that their draws can be far outside
# the measured range (3 to 9 values; with fewer than 3 the draws stop anyway).
.few_values_notes <- function(prepared) {
  out <- lapply(prepared$trait_map, function(tm) {
    if (!tm$type %in% c("continuous", "count", "proportion", "zi_count")) return(NULL)
    # (of a zero-heavy count, the size of the values above 0)
    zero_heavy <- tm$type == "zi_count"
    n <- sum(!is.na(prepared$X_scaled[, tm$latent_cols[1L + zero_heavy]]))
    if (n < (if (zero_heavy) 1L else 3L) || n > 9L) return(NULL)
    list(trait = tm$name, text = paste0(
      "Trait '", tm$name, "' has only ", n, if (zero_heavy) " counts above 0" else " measured values", ". Its intervals, and the values that ",
      "multi_impute() draws, can be far outside the measured range."))
  })
  unname(Filter(Negate(is.null), out))
}

# Text columns that hold mostly numbers, such as a body mass with one "n/a": each number would be a class of its own.
# Codes of classes also look like this, so it needs a value that is not a number, or ten different numbers. Returns a named list of notes.
.text_numbers <- function(traits, columns) {
  notes <- lapply(stats::setNames(nm = intersect(columns, names(traits))), function(v) {
    x <- traits[[v]]
    if (!(is.character(x) || is.factor(x)) || is.ordered(x)) return(NULL)
    x <- trimws(as.character(x[!is.na(x)]))
    number <- grepl("^[-+]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?$", x)
    other <- unique(x[!number])
    different <- length(unique(x[number]))
    if (!length(x) || mean(number) < 0.5 || different < 4L || (!length(other) && different < 10L)) return(NULL)
    paste0("Trait '", v, "' holds mostly numbers but is stored as text, so each number is read as a class of its own.",
           if (length(other)) paste0(" Not a number: ", paste(sprintf('"%s"', utils::head(other, 5L)), collapse = ", "),
                                     if (length(other) > 5L) paste0(" and ", length(other) - 5L, " more"), "."))
  })
  Filter(Negate(is.null), notes)
}

# Columns of classes in which every value belongs to one species only: names, not a trait.
.name_columns <- function(traits, prepared, species_col = NULL) {
  types <- vapply(prepared$trait_map, `[[`, "", "type")
  sp <- if (is.null(species_col)) seq_len(nrow(traits)) else .as_species_names(traits[[species_col]])
  Filter(function(v) {
    x <- as.character(traits[[v]]); ok <- !is.na(x) & !is.na(sp); pairs <- unique(data.frame(sp[ok], x[ok]))
    length(unique(x[ok])) > 3L && !anyDuplicated(pairs[[2L]])
  }, unlist(lapply(prepared$trait_map[types == "categorical"], `[[`, "name")))
}
.name_columns_note <- function(ids) {
  paste0("Each value of ", paste(sprintf("'%s'", ids), collapse = ", "), " belongs to one species only, so it looks like a column of names. ",
         "As a trait it says nothing about the gaps and makes the run slow.")
}

# Both notes for the tables of multi_impute().
.table_notes <- function(traits, prepared, datasets) {
  for (note in .few_values_notes(prepared)) warning(note$text, call. = FALSE)
  for (note in .zero_heavy_notes(traits, prepared, function(nm) {
    gap <- is.na(traits[[nm]])
    unlist(lapply(datasets, function(d) d[[nm]][gap]))
  })) message(note)
}

# A trait without negative measured values but with too many zeros for
# .log_blocked_note(), of which some gaps are filled below zero. `filled`: per
# trait its filled values, in one table or in all.
.zero_heavy_notes <- function(traits, prepared, filled) {
  rows <- prepared$input_row_order %||% seq_len(nrow(traits))
  notes <- lapply(prepared$trait_map, function(tm) {
    if (!identical(tm$type, "continuous") || isTRUE(tm$log_transform)) return(NULL)
    measured <- stats::na.omit(traits[[tm$name]][rows])
    zero <- sum(measured == 0)
    if (!length(measured) || any(measured < 0) || zero <= max(1, 0.05 * length(measured))) return(NULL)
    value <- stats::na.omit(filled(tm$name))
    n <- sum(value < 0)
    if (!n) return(NULL)
    share <- 100 * n / length(value)
    paste0("Trait '", tm$name, "': ", if (share < 1) "fewer than 1" else round(share), "% of the filled values are below zero, ",
           "although no measured value is negative. ", zero, " of its ", length(measured), " measured values are exactly zero, ",
           "and the model treats them like any other value. If zero stands for a group of its own (such as ",
           "species that lack the organ), leave the trait out, or analyse the values above zero separately.")
  })
  unlist(notes)
}

.log_blocked_note <- function(name, values, species,
                              effect = paste0("The filled values and intervals of the whole trait depend on this, ",
                                              "and intervals can go below zero. ")) {
  ok <- !is.na(values)
  values <- values[ok]
  species <- species[ok]
  low <- which(values <= 0)
  if (!length(low) || length(low) > max(1, 0.05 * length(values)) ||
      length(values) - length(low) < 2L) return(NULL)
  # Without the low values it would still not be logged: see preprocess_traits().
  high <- values[-low]
  if (!.is_flat(high) && .is_flat(log(high))) return(NULL)
  one <- length(low) == 1L
  sprintf(paste0("Trait '%s' is not log-transformed because %d of its %d measured values %s zero or ",
                 "negative (%s). Without %s it would be. %s",
                 "If the trait is already on a log scale, this is right."),
          name, length(low), length(values), if (one) "is" else "are",
          .first_names(unique(species[low])), if (one) "that value" else "those values", effect)
}

.check_pigauto_syntactic_name <- function(x) {
  make.names(x) == x && grepl("^[A-Za-z.]", x)
}

.check_pigauto_string <- function(x) {
  encodeString(x, quote = "\"")
}

.check_pigauto_trait_action <- function(name, type) {
  if (.check_pigauto_syntactic_name(name)) {
    paste0("trait_types = c(", name, " = ", .check_pigauto_string(type), ")")
  } else {
    paste0("trait_types = stats::setNames(", .check_pigauto_string(type), ", ",
           .check_pigauto_string(name), ")")
  }
}

.check_pigauto_group_action <- function(name, cols) {
  values <- paste(vapply(cols, .check_pigauto_string, character(1)), collapse = ", ")
  if (.check_pigauto_syntactic_name(name)) {
    paste0("multi_proportion_groups = list(", name, " = c(", values, "))")
  } else {
    paste0("multi_proportion_groups = stats::setNames(list(c(", values, ")), ",
           .check_pigauto_string(name), ")")
  }
}

.check_pigauto_finish <- function(messages, species, tree, traits, runtime, size,
                                  fingerprint, prepared = NULL) {
  error <- any(messages$severity == "error")
  not_needed <- !error && is.data.frame(traits) && nrow(traits) > 0L && all(traits$n_missing == 0L)
  if (not_needed) messages <- .check_pigauto_add(messages, "info", "fully_observed", "traits",
                                                   "All matched target cells are observed; fitting is not needed.",
                                                   "Use cross_validate() to evaluate predictive performance.")
  status <- if (error) "error" else if (not_needed) "not_needed" else if (any(messages$severity == "warning")) "ready_with_warnings" else "ready"
  check <- structure(list(schema_version = 1L, status = status, ready = status %in% c("ready", "ready_with_warnings"),
                          fingerprint = fingerprint, species = species, tree = tree, traits = traits,
                          runtime = runtime, size = size, messages = messages[, c("code", "field", "text", "action", "severity"), drop = FALSE]),
                     class = c("pigauto_check", "list"))
  list(check = check, prepared = prepared)
}

#' Print a pigauto input check
#'
#' @param x A `pigauto_check` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @section Printing:
#' Prints the status and, when available, species matching, repeated rows,
#' and missing counts per trait among matched input rows. Prints at most
#' three messages with suggested actions (more if there are more errors), and every message about a trait that is
#' not log-transformed because of a few zero or negative values or has only 3 to 9 measured values. Inspect `x$messages` for the full
#' message table.
#' @seealso [check_pigauto()].
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                     c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' traits$Mass[1:3] <- NA
#' check <- check_pigauto(traits, tree)
#' print(check)
#' check$messages
#' }
#' @export
print.pigauto_check <- function(x, ...) {
  cat("pigauto input check:", x$status, "\n")
  species <- x$species
  if (!is.null(species$matched$count)) {
    cat(sprintf("  Matched species: %d of %d in the table (%d tree tips)\n",
                species$matched$count, species$input_species, species$tree_tips))
  }
  if (length(species$data_only$names)) {
    cat("  Not in the tree: ", .first_names(species$data_only$names), "\n", sep = "")
  }
  if (isTRUE(species$repeated$state)) {
    cat(sprintf("  Repeated rows detected for %d species (up to %d rows per species)\n",
                species$repeated$count, species$repeated$max))
  }
  if (is.data.frame(x$traits) && nrow(x$traits)) {
    cat("  Missing values by trait (matched rows), and the type of each trait:\n")
    cat(sprintf("    %s: %d of %d (%s)\n", x$traits$trait, x$traits$n_missing,
                x$traits$n_matched_rows, x$traits$type), sep = "")
  }
  if (!is.null(x$compute)) .print_compute(x$compute)
  cat("  Checked: species names, the tree and its branch lengths, the type and values of each trait.\n")
  if (nrow(x$messages)) {
    # Errors first, then warnings, then blocked log-transformations and
    # traits with few measured values, which are easy to miss. All of these but the warnings are always shown.
    blocked <- x$messages$code %in% c("log_blocked_by_few_values", "few_measured_values")
    rank <- ifelse(x$messages$severity == "error", 1L,
                   ifelse(x$messages$severity == "warning", 2L, ifelse(blocked, 3L, 4L)))
    shown <- order(rank)
    other <- shown[!blocked[shown]]
    keep <- c(utils::head(other, max(3L, sum(rank == 1L))), which(blocked))
    cat("  messages:", nrow(x$messages), "\n")
    for (i in shown[shown %in% keep]) cat("  -", x$messages$text[[i]], " Action:", x$messages$action[[i]], "\n")
  }
  invisible(x)
}

.print_compute <- function(x) {
  cat(sprintf("  Threads: %d%s (this R process may use %d: %s)\n", x$threads_per_worker,
              if (x$workers > 1L) sprintf(" in each of %d workers", x$workers) else "", x$allowed, x$allowed_from))
  if (!x$controlled) {
    cat("    R's matrix library cannot be controlled here; it may be one that always uses 1 thread.\n")
  } else if (!x$tested) {
    cat(sprintf("    Matrix library: %s. The limit has not been tested with it.\n",
                if (is.na(x$blas)) "not recognised" else x$blas))
  }
  if (!is.na(x$blas_max) && x$threads_per_worker > x$blas_max) {
    cat(sprintf("    This %s uses at most %d.\n", x$blas, x$blas_max))
  }
  if (x$workers > 1L) cat(sprintf("    In each worker use: threads = %d\n", x$threads_per_worker))
}

# Up to five names for a message, and how many are left out.
.first_names <- function(x, n = 5L) {
  more <- length(x) - n
  paste0(paste(utils::head(x, n), collapse = ", "),
         if (more > 0L) paste0(" and ", more, " more") else "")
}

.match_names_hint <- "See the article 'Match species names' (prepR4pcm can help)."

# Shared argument guards used by impute() so bad scalars fail before a fit.
# An unknown name in `...` would otherwise fail only when the network step is reached,
# which can be hours into a large fit. (Shortened names work, as elsewhere in R.)
.check_dots <- function(given, caller, ...) {
  given <- given[nzchar(given)]
  if (!length(given)) return(invisible(NULL))
  known <- setdiff(unlist(lapply(list(...), function(f) names(formals(f)))), "...")
  # (`thread = 1` would otherwise reach only the inner network step, not the whole call)
  bad <- given[is.na(pmatch(given, known, duplicates.ok = TRUE)) | startsWith("threads", given)]
  if (!length(bad)) return(invisible(NULL))
  stop(caller, "() has no argument ", paste0("`", bad, "`", collapse = ", "), ".",
       if (any(bad %in% c("engine", "targets"))) paste0(
         " `engine` and `targets` belong to the separate Sparse Joint preview. This version chooses ",
         "the fast method for large trees itself and fills every species in the table, so leave them out."),
       call. = FALSE)
}

.check_positive_integer <- function(x, name) {
  if (is.character(x) || is.logical(x) || is.complex(x) ||
      !is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) ||
      x > .Machine$integer.max || x != suppressWarnings(as.integer(x)) || x < 1) {
    stop("'", name, "' must be a positive integer.", call. = FALSE)
  }
  as.integer(x)
}

.check_open_unit <- function(x, name) {
  # Half-open [0, 1): 0 is the documented "no extra missingness" value
  # (impute() then skips make_missing_splits). Negative and >= 1 still error.
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) ||
      x < 0 || x >= 1) {
    stop("'", name, "' must be in [0, 1).", call. = FALSE)
  }
  x
}
