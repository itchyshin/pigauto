#' Preprocess trait data: align to tree, encode into latent space
#'
#' Aligns species in the trait data frame to the tree, detects or accepts
#' trait types (continuous, binary, categorical, ordinal, count, proportion,
#' zi_count), and encodes each trait into a continuous latent matrix.
#'
#' When each species has one observation (the default), output rows match
#' \code{tree$tip.label} order.  When \code{species_col} is supplied,
#' multiple observations per species are supported: the output matrix has
#' one row per observation, plus an \code{obs_to_species} mapping that gives
#' the species of each row.
#'
#' @details
#' **Automatic type detection** (when \code{trait_types = NULL}) follows the
#' R class of each column. No user input is required for most data:
#'
#' \ifelse{html}{\out{
#' <table>
#' <thead><tr><th scope="col"><strong>R class</strong></th><th scope="col"><strong>pigauto type</strong></th></tr></thead>
#' <tbody>
#' <tr><td><code>numeric</code> (non-integer)</td><td>continuous</td></tr>
#' <tr><td><code>integer</code>, all nonnegative</td><td>count</td></tr>
#' <tr><td><code>integer</code>, any negative value</td><td>continuous</td></tr>
#' <tr><td><code>factor</code> with 2 levels</td><td>binary</td></tr>
#' <tr><td><code>factor</code> (unordered) with &gt;2 levels</td><td>categorical</td></tr>
#' <tr><td><code>ordered</code> with 2 levels</td><td>binary</td></tr>
#' <tr><td><code>ordered</code> with &gt;2 levels</td><td>ordinal</td></tr>
#' <tr><td><code>character</code></td><td>converted to <code>factor</code>, then binary or categorical</td></tr>
#' <tr><td><code>logical</code></td><td>binary (FALSE = 0, TRUE = 1)</td></tr>
#' </tbody>
#' </table>
#' }}{
#' \tabular{ll}{
#'   \strong{R class} \tab \strong{pigauto type} \cr
#'   \code{numeric} (non-integer) \tab continuous \cr
#'   \code{integer}, all nonnegative \tab count \cr
#'   \code{integer}, any negative value \tab continuous \cr
#'   \code{factor} with 2 levels \tab binary \cr
#'   \code{factor} (unordered) with >2 levels \tab categorical \cr
#'   \code{ordered} with 2 levels \tab binary \cr
#'   \code{ordered} with >2 levels \tab ordinal \cr
#'   \code{character} \tab converted to \code{factor}, then binary or categorical \cr
#'   \code{logical} \tab binary (FALSE = 0, TRUE = 1) \cr
#' }
#' }
#'
#' Whole-number measurements can still be scientifically continuous. Use
#' `trait_types = c(measurement = "continuous")` to override count detection.
#'
#' **Two types require an explicit override** because they cannot be
#' distinguished from their R class alone:
#' \describe{
#'   \item{\code{"proportion"}}{A \code{numeric} column bounded 0–1 looks
#'     identical to continuous.  Declare it explicitly:
#'     \code{trait_types = c(SurvivalRate = "proportion")}.
#'     Encoded via \code{qlogis(clamp(x, 0.001, 0.999))}, so smaller and larger values are
#'     all alike to the model; a warning says so. For rare events, use \code{"continuous"}.}
#'   \item{\code{"zi_count"}}{An \code{integer} column with excess zeros
#'     looks identical to count.  Declare it explicitly:
#'     \code{trait_types = c(Parasites = "zi_count")}.
#'     Encoded as a binary zero/non-zero gate plus \code{log1p}-z magnitude.
#'     Negative values are an error; set missing codes such as -9 to \code{NA}.}
#' }
#'
#' **Practical examples of type assignment:**
#' \itemize{
#'   \item Body mass (\code{numeric}, all positive) → \code{continuous},
#'     auto-log-transformed.
#'   \item Clutch size (\code{integer}) → \code{count}.
#'   \item Migratory (\code{factor} with levels "Yes"/"No") → \code{binary}.
#'   \item Diet (\code{factor} with >2 levels) → \code{categorical}.
#'   \item IUCN status (\code{ordered} factor, LC < NT < VU < EN < CR) →
#'     \code{ordinal}.  If left as an unordered factor, it becomes
#'     \code{categorical}. Both are valid, depending on the question.
#'   \item Parasite load (\code{integer} with many zeros) → needs
#'     \code{trait_types = c(Parasites = "zi_count")}.
#'   \item Survival rate (\code{numeric}, values in 0 to 1) → needs
#'     \code{trait_types = c(Survival = "proportion")}.
#' }
#'
#' **Species and composition alignment:** trait rows whose species are absent
#' from the tree are dropped with a warning. Tree tips without trait rows
#' remain in the aligned data with all trait values missing; no shared species
#' is an error. For a \code{multi_proportion_groups} composition, a row is
#' used only when every component is present, so a partly missing composition
#' is treated as missing as a whole. Complete compositions must be
#' non-negative and sum to 1 within 1 percent; zero components are replaced
#' by a small positive value for the log-ratio transform.
#'
#' **Latent encoding** per type:
#' \describe{
#'   \item{continuous}{optional \code{log()}, then z-score (1 latent column)}
#'   \item{binary}{0/1 encoding (1 latent column)}
#'   \item{count}{\code{log1p()}, then z-score (1 latent column)}
#'   \item{ordinal}{integer coding (0 to K-1), then z-score (1 latent column)}
#'   \item{categorical}{one-hot encoding (K latent columns)}
#'   \item{proportion}{\code{qlogis(clamp(x, 0.001, 0.999))}, then z-score (1 latent column)}
#'   \item{zi_count}{gate (0/1) + \code{log1p}-z of non-zeros (2 latent columns)}
#'   \item{multi_proportion}{centred log-ratio (CLR) + per-component z-score
#'     (K latent columns per group).  Rows must sum to 1.  Declared via the
#'     \code{multi_proportion_groups} argument, not \code{trait_types}.}
#' }
#'
#' @param traits \code{data.frame} with species as row names (one row per
#'   species), or with a species column identified by \code{species_col}
#'   (potentially multiple rows per species).  Columns may be numeric,
#'   integer, factor, ordered, character, or logical. Infinite values are an
#'   error; use \code{NA} for a missing value.
#' @param tree object of class \code{"phylo"}.
#' @param species_col character.  Name of the column in \code{traits} that
#'   identifies species.  When supplied, \code{traits} may have multiple
#'   rows per species; one row per species works exactly like row names.
#'   The column is removed from trait columns before
#'   encoding.  Default \code{NULL} uses row names (one row per species).
#' @param trait_types named character vector overriding auto-detection,
#'   e.g. \code{c(Mass = "continuous", Diet = "categorical")}.
#'   Valid types: \code{"continuous"}, \code{"binary"}, \code{"categorical"},
#'   \code{"ordinal"}, \code{"count"}, \code{"proportion"}, \code{"zi_count"}.
#'   Proportion and zi_count are override-only (not auto-detected).
#'   Unspecified traits are auto-detected.  Note that
#'   \code{"multi_proportion"} is NOT set here; use
#'   \code{multi_proportion_groups} instead.
#' @param ordinal_levels named list giving the scientific order of ordinal
#'   levels, e.g. \code{list(status = c("LC", "NT", "VU", "EN", "CR"))}.
#'   Each named column is coerced to an ordered factor with exactly those
#'   levels before type detection, so no \code{trait_types} entry is needed:
#'   the coerced column detects as \code{"ordinal"}, or as \code{"binary"}
#'   (order preserved) when exactly two levels are declared. This is the same
#'   detection an \code{ordered()} column with those levels receives.
#'   Observed values absent from the declared levels are an error.  Same
#'   semantics as the \code{ordinal_levels} argument of
#'   \code{\link{read_traits}}.  Default \code{NULL}.
#' @param multi_proportion_groups named list declaring compositional
#'   (multi-proportion) trait groups.  Each element is a character vector
#'   of column names whose row-wise values sum to 1 (e.g.
#'   \code{list(diet = c("plants", "insects", "fish"))}).  The group
#'   name becomes a single trait in the output, encoded via centred
#'   log-ratio (CLR) + per-component z-score.  Group names must NOT
#'   match any column in \code{traits}.  Default \code{NULL}.
#' @param log_cols character vector of continuous trait names to
#'   log-transform.  Default \code{NULL} means auto-detect (log if all
#'   observed values are positive).  Set to \code{character(0)} to disable.
#'   A name that is not a trait, or a trait with a zero or negative value, is
#'   an error.
#' @param log_transform logical.  If \code{TRUE} (default) and
#'   \code{log_cols} is \code{NULL}, log-transform all continuous traits
#'   with all-positive values. One zero or negative value switches this off
#'   for the whole trait; if only a few values do so, a message names their
#'   species. Overridden by \code{log_cols} when both
#'   are supplied.  Traits already on a log scale should not be logged
#'   again: set \code{log_transform = FALSE} or leave them out of
#'   \code{log_cols} (see \code{\link{impute}}).
#' @param center logical. Subtract column means for continuous traits, log1p
#'   counts, ordinal scores, logit proportions, nonzero zero-inflated-count
#'   magnitudes, and each compositional CLR component. Binary/categorical
#'   indicators and the zero-inflation gate are unchanged. Default
#'   \code{TRUE}.
#' @param scale logical. Divide those same transformed values by their column
#'   SDs; binary/categorical indicators and the zero-inflation gate are
#'   unchanged. Default \code{TRUE}.
#' @param covariates data.frame or numeric matrix of environmental covariates.
#'   Covariates are conditioners: they inform imputation but are not themselves
#'   imputed, so they must be \strong{fully observed} (no NAs; if a variable
#'   has missing values, put it in \code{traits} instead).  Rows are aligned
#'   to the same species / observation order as \code{X_scaled} after traits
#'   are matched to the tree.  Single-obs: rownames should match
#'   \code{tree$tip.label} (they are reordered to tip order).  Multi-obs:
#'   include the same \code{species_col} and keep observations in the same
#'   order within each species in both frames. Repeated species labels alone
#'   do not identify individual observations: matching takes the next unused
#'   covariate row for each species. If within-species rows were shuffled
#'   independently, give both frames the same row names as text (an observation
#'   ID); the rows are then paired by those.
#'   One row per species: a \code{species_col} column in \code{covariates}
#'   also works.
#'   Unnamed covariates are assumed to share the input-row order of
#'   \code{traits} and receive the same drop / reorder. Row numbers made by R
#'   count as no names. Names given as text count, also \code{"1"}, \code{"2"}, ...
#'   A warning says when position and row numbers disagree.  They need exactly one
#'   row for each row of \code{traits}, counted before species outside the
#'   tree are dropped.  With \code{species_col} and one row per species, text
#'   row names must be species names or the row names of \code{traits}.  Matching
#'   \code{nrow} alone is not enough: unmatched species names are an error.
#'   Every species in the tree needs a covariate row; if the tree has more
#'   species, cut it first with \code{ape::keep.tip()}.
#'   \describe{
#'     \item{Numeric / integer columns}{z-scored automatically, whatever their
#'       units. A column with the same value in every row is not used, and a
#'       warning names it.}
#'     \item{Factor / ordered columns}{one-hot encoded (K binary columns per
#'       factor with K levels).  Column names become \code{"var.level"}.}
#'     \item{Character / logical columns}{coerced to factor, then one-hot.}
#'   }
#'   Default \code{NULL} (no covariates).
#' @return A list of class \code{"pigauto_data"} with components:
#'   \describe{
#'     \item{X_scaled}{Numeric matrix (n_obs x p_latent), latent encoding.
#'       When \code{species_col} is \code{NULL}, n_obs = n_species.}
#'     \item{X_raw}{Numeric matrix of continuous traits after optional log
#'       but before z-scoring (for backward compatibility).}
#'     \item{X_original}{Original data.frame (aligned to tree, before encoding).}
#'     \item{means}{Named numeric vector of scalar means used for centering
#'       continuous, count, ordinal, proportion, and zero-inflated-count
#'       magnitude traits. Multi-proportion component means are vectors stored
#'       in the corresponding \code{trait_map} entry.}
#'     \item{sds}{Named numeric vector of scalar SDs for those same traits.
#'       Multi-proportion component SDs are vectors stored in the corresponding
#'       \code{trait_map} entry.}
#'     \item{species_names}{Character vector of unique species matching
#'       \code{tree$tip.label} order (length = n_species).}
#'     \item{obs_species}{Character vector of species labels per observation
#'       (length = n_obs).  When multi-obs, can have duplicates.
#'       \code{NULL} unless some species has more than one row.}
#'     \item{obs_to_species}{Integer vector (length = n_obs) mapping each
#'       observation to its species index in \code{species_names}.
#'       \code{NULL} unless some species has more than one row.}
#'     \item{n_species}{Integer, number of unique species.}
#'     \item{n_obs}{Integer, number of observations (= n_species when
#'       single-obs).}
#'     \item{multi_obs}{Logical, \code{TRUE} when \code{species_col} is
#'       supplied and at least one species has more than one row.}
#'     \item{input_row_order}{Integer vector: for each row of \code{X_scaled},
#'       the row of your table that it came from (\code{NA} for a tree tip that
#'       had no row).}
#'     \item{covariates, cov_means, cov_sds, cov_names}{The encoded covariates,
#'       their means and SDs (\code{NA} for the columns of a factor), and their
#'       column names; \code{NULL} without covariates.}
#'     \item{trait_names}{Character vector of original trait names.}
#'     \item{latent_names}{Character vector of latent column names.}
#'     \item{trait_map}{List with one entry per trait: its name, type, latent columns, levels,
#'       mean, SD and whether it was logged.}
#'     \item{preprocess_center, preprocess_scale}{The \code{center} and \code{scale} used.}
#'     \item{cov_block}{For each column of \code{covariates}, the number of the covariate
#'       that it came from.}
#'     \item{p_latent}{Integer, total number of latent columns.}
#'     \item{log_transform}{Logical (TRUE if any continuous
#'       trait was log-transformed).}
#'   }
#' @seealso [make_missing_splits()], [fit_baseline()] and [fit_pigauto()], the next steps; [impute()], which runs all steps.
#' @examples
#' # Single-obs per species (backward compatible)
#' data(avonet300, tree300, package = "pigauto")
#' traits <- avonet300
#' rownames(traits) <- traits$Species_Key
#' traits$Species_Key <- NULL
#' pd <- preprocess_traits(traits, tree300)
#' dim(pd$X_scaled)   # 300 x p_latent
#'
#' # Several rows per species (named by species_col)
#' data(ctmax_sim)
#' pd2 <- preprocess_traits(ctmax_sim, tree300, species_col = "species")
#' pd2$n_obs      # number of observations
#' pd2$n_species  # number of unique species
#'
#' @importFrom ape keep.tip
#' @export
preprocess_traits <- function(traits, tree, species_col = NULL,
                              trait_types = NULL,
                              multi_proportion_groups = NULL,
                              log_cols = NULL, log_transform = TRUE,
                              center = TRUE, scale = TRUE,
                              covariates = NULL,
                              ordinal_levels = NULL) {
  if (!is.logical(log_transform) || length(log_transform) != 1L || is.na(log_transform)) {
    stop("'log_transform' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.data.frame(traits)) stop("'traits' must be a data.frame.")
  if (!inherits(tree, "phylo")) stop("'tree' must be a phylo object.")
  nameless <- if (is.null(names(traits))) seq_along(traits) else which(is.na(names(traits)) | !nzchar(names(traits)))
  if (length(nameless)) {
    stop("Column ", nameless[1L], " of `traits` has no name. Give every column a name, for example with names(traits)[",
         nameless[1L], "] <- \"mass\".", call. = FALSE)
  }
  if (anyDuplicated(names(traits))) {
    stop("`traits` has more than one column named '",
         names(traits)[anyDuplicated(names(traits))],
         "'. Rename the columns so that each name is used once.",
         call. = FALSE)
  }
  .check_columns(traits, "traits")
  traits <- .apply_ordinal_levels(traits, ordinal_levels)
  input_traits <- traits

  # Keep input identity before dropping data-only species.  Internal rows are
  # later reordered to tree order, while build_completed() must always target
  # the user's original rows.  Synthetic tree-only rows receive NA below.
  n_input <- nrow(traits)
  input_names <- .row_names_text(traits)
  input_row_attr <- .row_names_info(traits, 0L)
  original_row_id <- seq_len(n_input)

  # Phylogenetic imputation needs >= 2 tips to define any signal.  A
  # 1-tip tree silently produces a 1-row pigauto_data that downstream
  # fit_baseline / fit_pigauto cannot use; better to fail loudly here.
  if (length(tree$tip.label) < 2L) {
    stop("`tree` has fewer than 2 tips (", length(tree$tip.label),
         "). Phylogenetic imputation requires at least 2 species.",
         call. = FALSE)
  }
  if (anyDuplicated(tree$tip.label)) {
    stop("Tree tip labels must be unique. Repeated: ",
         .first_names(unique(tree$tip.label[duplicated(tree$tip.label)])), ".",
         call. = FALSE)
  }

  # ---- Validate multi_proportion_groups -------------------------------------
  if (!is.null(multi_proportion_groups)) {
    if (!is.list(multi_proportion_groups) ||
        is.null(names(multi_proportion_groups)) ||
        any(names(multi_proportion_groups) == "")) {
      stop("'multi_proportion_groups' must be a named list, e.g. ",
           "list(colour = c('black','blue','red')).", call. = FALSE)
    }
    group_names <- names(multi_proportion_groups)
    if (anyDuplicated(group_names)) {
      stop("`multi_proportion_groups` has more than one group named '",
           group_names[anyDuplicated(group_names)],
           "'. Rename the groups so that each name is used once.",
           call. = FALSE)
    }
    all_group_cols <- unlist(multi_proportion_groups, use.names = FALSE)
    if (anyDuplicated(all_group_cols)) {
      stop("Columns appear in more than one multi_proportion group: ",
           paste(all_group_cols[duplicated(all_group_cols)], collapse = ", "),
           call. = FALSE)
    }
    if (any(names(multi_proportion_groups) %in% colnames(traits))) {
      bad <- intersect(names(multi_proportion_groups), colnames(traits))
      stop("multi_proportion group name(s) collide with existing column(s): ",
           paste(bad, collapse = ", "),
           ". Pick group names that are NOT column names in `traits`.",
           call. = FALSE)
    }
    missing_cols <- setdiff(all_group_cols, colnames(traits))
    if (length(missing_cols) > 0) {
      stop("multi_proportion_groups references columns not in `traits`: ",
           paste(missing_cols, collapse = ", "), call. = FALSE)
    }
    for (gnm in names(multi_proportion_groups)) {
      gcols <- multi_proportion_groups[[gnm]]
      if (length(gcols) < 2L) {
        stop("multi_proportion group '", gnm, "' needs >= 2 columns.",
             call. = FALSE)
      }
      sub <- traits[, gcols, drop = FALSE]
      if (!all(vapply(sub, is.numeric, logical(1)))) {
        stop("multi_proportion group '", gnm, "' has non-numeric columns.",
             call. = FALSE)
      }
    }
  }

  if (!nrow(traits)) stop("`traits` has no rows.", call. = FALSE)
  # ---- Determine species identity per row -----------------------------------
  multi_obs <- !is.null(species_col)
  if (multi_obs) {
    if (!species_col %in% names(traits)) {
      stop("species_col '", species_col, "' not found in traits.")
    }
    obs_species_raw <- .as_species_names(traits[[species_col]])
    traits[[species_col]] <- NULL  # remove from trait columns
    if (anyNA(obs_species_raw)) {
      stop("species_col '", species_col, "' has missing species names. ",
           "Fill them in or drop those rows.", call. = FALSE)
    }
    # One row per species is ordinary data, not repeated measurements: it takes
    # the single-observation path, with the species as row names (set below,
    # once species outside the tree are gone).
    in_tips <- obs_species_raw[obs_species_raw %in% tree$tip.label]
    multi_obs <- anyDuplicated(in_tips) > 0L
  } else {
    if (is.null(rownames(traits))) {
      stop("'traits' must have species as row names (or supply species_col).")
    }
    obs_species_raw <- input_names
    if (.row_names_info(traits) < 0L &&
        any(obs_species_raw %in% tree$tip.label)) {
      message("`traits` has no row names of its own, so row 1 was taken as the ",
              "species named \"1\" in the tree, row 2 as \"2\", and so on. If ",
              "that is wrong, use species names as row names, or `species_col`.")
    }
  }

  # ---- Align species to tree ------------------------------------------------
  unique_species <- unique(obs_species_raw)
  in_tree  <- unique_species %in% tree$tip.label
  in_data  <- tree$tip.label %in% unique_species

  n_dropped_sp <- sum(!in_tree)
  unmatched <- unique_species[!in_tree]
  if (n_dropped_sp > 0) {
    # (with no match at all, the error below says so)
    if (any(in_tree)) warning(n_dropped_sp, " species in traits not found in tree: excluded from modeling; ",
            "impute() and multi_impute() keep their input rows unchanged in completed data. ",
            "Not found: ", .first_names(unmatched), ". ", .match_names_hint,
            call. = FALSE)
    # With no match at all, the tree's names may sit in an ordinary column.
    if (!any(in_tree)) {
      name_cols <- names(which(vapply(as.data.frame(traits), function(v) {
        (is.character(v) || is.factor(v)) &&
          any(as.character(v) %in% tree$tip.label)
      }, logical(1))))
    }
    keep_rows <- obs_species_raw %in% tree$tip.label
    traits <- traits[keep_rows, , drop = FALSE]
    obs_species_raw <- obs_species_raw[keep_rows]
    original_row_id <- original_row_id[keep_rows]
    unique_species <- unique(obs_species_raw)
  }
  .warn_blank_text(traits)
  if (!multi_obs && !is.null(species_col)) {
    traits <- as.data.frame(traits)
    rownames(traits) <- obs_species_raw
  }
  # If alignment leaves zero species in common, phylogenetic imputation
  # cannot proceed.  Fail loudly here rather than producing an all-NA
  # X_scaled that downstream fit_pigauto would only fail on much later.
  if (length(unique_species) == 0L) {
    stop("No overlap between trait row names and tree tip labels: ",
         "0 species in common. Check that rownames(traits) match ",
         "tree$tip.label (or pass `species_col` if rows are not species). ",
         if (length(name_cols)) {
           paste0("Column `", name_cols[1L], "` holds names from the tree: use ",
                  "species_col = \"", name_cols[1L], "\". ")
         },
         "Not found: ", .first_names(unmatched), ". ", .match_names_hint,
         call. = FALSE)
  }
  n_missing_from_data <- sum(!in_data)
  if (n_missing_from_data > 0) {
    message(n_missing_from_data,
            " tree tip(s) have no row in `traits`, so they are not in the ",
            "completed table. pigauto can still predict a species with no ",
            "data from its relatives. To get values for one, add a row with ",
            "its tip name and missing traits.")
  }

  if (multi_obs) {
    # Order by tree tip order; within species, preserve original row order
    sp_order <- tree$tip.label[tree$tip.label %in% unique_species]
    sp_rank  <- setNames(seq_along(sp_order), sp_order)
    row_order <- order(sp_rank[obs_species_raw])
    traits <- traits[row_order, , drop = FALSE]
    obs_species_raw <- obs_species_raw[row_order]
    rownames(traits) <- NULL

    # `input_row_order[k]` = original input-row index that was placed at
    # internal position k.  Used by `build_completed()` (and any downstream
    # caller that needs to re-align internal-order results back to the
    # user's input row order).
    input_row_order <- as.integer(original_row_id[row_order])

    # Add all-NA rows for tree tips missing from data
    missing_tips <- tree$tip.label[!in_data]
    if (length(missing_tips) > 0) {
      na_rows <- traits[rep(NA_integer_, length(missing_tips)), , drop = FALSE]
      rownames(na_rows) <- NULL
      traits <- rbind(traits, na_rows)
      obs_species_raw <- c(obs_species_raw, missing_tips)
      # Pad input_row_order with NAs for these synthetic rows (no original
      # input row corresponds to them).
      input_row_order <- c(input_row_order,
                            rep(NA_integer_, length(missing_tips)))
    }

    # Build species-level outputs
    species_names <- tree$tip.label[tree$tip.label %in%
                                      c(unique_species, missing_tips)]
    obs_to_species <- match(obs_species_raw, species_names)
    n_obs <- nrow(traits)
    n_species <- length(species_names)
    obs_species <- obs_species_raw
  } else {
    # Single-obs path: reorder rows to match tree$tip.label exactly
    idx <- match(tree$tip.label, obs_species_raw)
    # `input_row_order[k]` = original input-row index that was placed at
    # internal position k.  `idx[k]` is the row of `traits` (= input row
    # index, since rownames are preserved at this point) that maps to
    # tree$tip.label[k].  When a tip has no input row, idx[k] = NA.
    input_row_order <- as.integer(original_row_id[idx])
    traits <- traits[idx, , drop = FALSE]
    rownames(traits) <- tree$tip.label

    species_names <- tree$tip.label
    obs_species <- NULL
    obs_to_species <- NULL
    n_obs <- nrow(traits)
    n_species <- n_obs
  }

  # ---- Convert convenience types -------------------------------------------
  for (nm in names(traits)) {
    if (is.character(traits[[nm]])) traits[[nm]] <- factor(traits[[nm]])
    if (is.logical(traits[[nm]]))   traits[[nm]] <- factor(traits[[nm]],
                                                           levels = c(FALSE, TRUE))
  }

  X_original <- traits  # save before encoding

  # ---- Detect trait types ---------------------------------------------------
  # Columns that belong to a multi_proportion group are excluded from
  # the per-column type detection — they're handled as a single group entry
  # in build_trait_map below.
  group_member_cols <- unlist(multi_proportion_groups, use.names = FALSE)
  standalone_cols   <- setdiff(colnames(traits), group_member_cols)
  types <- detect_trait_types(traits[, standalone_cols, drop = FALSE],
                              trait_types)

  # Inf is not a missing value and cannot be encoded on any numeric scale.
  numeric_traits <- names(types)[types %in% c("continuous", "count",
                                              "proportion", "zi_count")]
  value_cols <- c(as.list(stats::setNames(nm = numeric_traits)),
                  multi_proportion_groups)
  for (nm in names(value_cols)) {
    infinite <- vapply(value_cols[[nm]],
                       function(col) any(is.infinite(traits[[col]])),
                       logical(1))
    if (any(infinite)) {
      stop("Trait '", nm, "' has infinite values. Replace them with NA or ",
           "a finite number.", call. = FALSE)
    }
  }

  # ---- Determine which continuous traits to log-transform -------------------
  cont_names <- names(types)[types == "continuous"]
  if (!is.null(log_cols)) {
    # Explicit list overrides everything
    unknown <- setdiff(log_cols, names(traits))
    if (length(unknown)) {
      stop("'log_cols' names not found in trait columns: ",
           paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
    log_set <- intersect(log_cols, cont_names)
    not_cont <- setdiff(log_cols, cont_names)
    if (length(not_cont)) {
      warning("'log_cols' is only for continuous traits and has no effect on: ",
              paste(not_cont, collapse = ", "), ".", call. = FALSE)
    }
    for (nm in log_set) {
      low <- which(traits[[nm]] <= 0)
      if (length(low)) {
        stop("Trait '", nm, "' is in 'log_cols' but has ", length(low),
             " value(s) that are zero or negative (smallest: ",
             min(traits[[nm]][low]), "). Only positive values have a ",
             "logarithm. Leave the trait out of 'log_cols', or correct the ",
             "value(s).", call. = FALSE)
      }
    }
  } else if (log_transform) {
    # Legacy: log all continuous traits with all-positive observed values
    log_set <- vapply(cont_names, function(nm) {
      vals <- traits[[nm]][!is.na(traits[[nm]])]
      length(vals) > 0 && all(vals > 0)
    }, logical(1))
    log_set <- cont_names[log_set]
  } else {
    log_set <- character(0)
  }

  # Values so alike that their logs are all the same number keep their own scale.
  same_log <- vapply(log_set, function(nm) {
    v <- traits[[nm]][!is.na(traits[[nm]])]
    length(v) > 1L && all(v > 0) && !.is_flat(v) && .is_flat(log(v))
  }, logical(1))
  if (any(same_log)) {
    message("Not log-transformed, because different values have the same logarithm in ",
            "double precision: ", paste(log_set[same_log], collapse = ", "), ".")
    log_set <- log_set[!same_log]
  }

  # ---- Build trait map and encode to latent ---------------------------------
  # Pass multi_proportion_groups so build_trait_map can add one entry per group
  trait_map <- build_trait_map(traits, types, log_set, center, scale,
                               multi_proportion_groups = multi_proportion_groups)
  latent    <- encode_to_latent(traits, trait_map)
  .warn_merged(traits, latent$X, trait_map)

  # ---- Backward-compat X_raw (continuous traits only) -----------------------
  cont_cols <- which(types[colnames(traits)] == "continuous")
  if (length(cont_cols) > 0) {
    X_raw <- as.matrix(traits[, cont_cols, drop = FALSE])
    storage.mode(X_raw) <- "double"
    for (nm in intersect(log_set, colnames(X_raw))) {
      X_raw[, nm] <- log(X_raw[, nm])
    }
  } else {
    X_raw <- matrix(nrow = nrow(traits), ncol = 0)
  }

  # ---- Backward-compat means/sds vectors ------------------------------------
  # Note: multi_proportion traits have K-vector mean/sd (one per component),
  # not a scalar — we store NA_real_ in these scalar-per-trait back-compat
  # vectors since no downstream code legitimately consumes a scalar mean/sd
  # for multi_proportion. The full mean/sd lives in trait_map[[gnm]]$mean.
  all_means <- vapply(trait_map, function(tm) {
    if (!is.null(tm$mean) && length(tm$mean) == 1L && !is.na(tm$mean)) {
      tm$mean
    } else {
      NA_real_
    }
  }, numeric(1))
  names(all_means) <- vapply(trait_map, "[[", character(1), "name")

  all_sds <- vapply(trait_map, function(tm) {
    if (!is.null(tm$sd) && length(tm$sd) == 1L && !is.na(tm$sd)) {
      tm$sd
    } else {
      NA_real_
    }
  }, numeric(1))
  names(all_sds) <- names(all_means)

  # ---- Environmental covariates (conditioners, not imputed) ------------------
  # Supports: numeric columns (z-scored), factor/ordered columns (one-hot).
  # No NAs allowed — covariates are conditioning variables, not imputation
  # targets.  If a variable has missing values, put it in `traits` instead.
  cov_scaled <- NULL
  cov_means  <- NULL
  cov_sds    <- NULL
  cov_names  <- NULL
  cov_block  <- NULL

  if (!is.null(covariates)) {
    if (!is.data.frame(covariates) && !is.matrix(covariates)) {
      stop("`covariates` must be a data.frame or matrix.", call. = FALSE)
    }
    # Coerce matrix to data.frame so column classes are preserved
    if (is.matrix(covariates)) {
      # (a data frame cannot repeat a row name: R would change "finch" to "finch.1")
      twice <- rownames(covariates)[anyDuplicated(rownames(covariates))]
      if (length(twice)) {
        stop("`covariates` has more than one row named '", twice, "'. Give each row its own name. With several ",
             "rows per species, use a data frame with a species column and `species_col`.", call. = FALSE)
      }
      covariates <- as.data.frame(covariates)
    }
    if (anyDuplicated(names(covariates))) {
      stop("`covariates` has more than one column named '",
           names(covariates)[anyDuplicated(names(covariates))],
           "'. Rename the columns so that each name is used once.",
           call. = FALSE)
    }
    .check_columns(covariates, "covariates")

    covariates <- align_covariates_to_obs(
      covariates       = covariates,
      species_names    = species_names,
      obs_species      = if (multi_obs) obs_species else species_names,
      multi_obs        = multi_obs,
      species_col      = species_col,
      input_row_order  = input_row_order,
      n_input          = n_input,
      input_names      = input_names,
      input_row_attr   = input_row_attr
    )

    if (nrow(covariates) != n_obs) {
      stop("`covariates` has ", nrow(covariates), " rows but traits has ",
           n_obs, " rows after alignment. They must match.", call. = FALSE)
    }
    na_cov <- vapply(covariates, anyNA, logical(1))
    if (any(na_cov)) {
      na_names <- names(covariates)[na_cov]
      na_names[is.na(na_names) | !nzchar(na_names)] <- "(unnamed)"
      stop("`covariates` must be fully observed (no NAs). Column(s) with ",
           "gaps: ", paste(na_names, collapse = ", "), ". ",
           "To have pigauto fill a gap, move that column from `covariates` ",
           "into `traits`. Otherwise fill it yourself or drop it.",
           call. = FALSE)
    }
    for (j in seq_along(covariates)) {
      col <- covariates[[j]]
      if (!is.numeric(col)) next
      bad <- which(!is.finite(col))
      if (!length(bad)) next
      nm <- names(covariates)[j]
      if (is.null(nm) || is.na(nm) || !nzchar(nm)) nm <- paste0("[,", j, "]")
      stop("Column '", nm, "' in `covariates` contains a non-finite value (",
           col[[bad[[1L]]]], "). Covariates must be finite.",
           call. = FALSE)
    }

    # Constant for its own size, whatever the units.
    constant <- vapply(covariates, function(v) {
      if (is.numeric(v)) .is_flat(v) else
        length(unique(v)) < 2L
    }, logical(1))
    if (any(constant)) {
      near <- constant & vapply(covariates, function(v) length(unique(v)) > 1L, logical(1))
      if (any(constant & !near)) {
        warning("Not used, because every row has the same value: covariate(s) ",
                paste(names(covariates)[constant & !near], collapse = ", "), ".", call. = FALSE)
      }
      if (any(near)) {
        warning("Not used, because the values differ by no more than the rounding of numbers of their size: ",
                "covariate(s) ", paste(names(covariates)[near], collapse = ", "),
                ". If the differences are real, subtract a constant first.", call. = FALSE)
      }
      covariates <- covariates[, !constant, drop = FALSE]
    }

    # Encode each covariate column -----------------------------------------
    # numeric/integer  → z-score (1 column)
    # factor/ordered   → one-hot (K columns, column names = "var.levelK")
    # character/logical → coerced to factor then one-hot
    cov_parts      <- list()
    cov_means_list <- list()   # only for numeric cols
    cov_sds_list   <- list()

    raw_names <- colnames(covariates)
    if (is.null(raw_names))
      raw_names <- paste0("cov", seq_len(ncol(covariates)))

    for (j in seq_along(raw_names)) {
      nm  <- raw_names[j]
      col <- covariates[[j]]

      if (is.character(col) || is.logical(col)) col <- factor(col)

      if (is.factor(col) || is.ordered(col)) {
        # One-hot encoding (drop-none; model learns to handle collinearity)
        levs   <- levels(col)
        K      <- length(levs)
        oh_mat <- matrix(0.0, nrow = n_obs, ncol = K)
        colnames(oh_mat) <- paste0(nm, ".", levs)
        for (k in seq_len(K)) oh_mat[, k] <- as.numeric(col == levs[k])
        cov_parts[[nm]] <- oh_mat
        # No z-score means/sds for one-hot columns
        cov_means_list[[nm]] <- rep(NA_real_, K)
        cov_sds_list[[nm]]   <- rep(NA_real_, K)

      } else if (is.numeric(col) || is.integer(col)) {
        col   <- as.double(col)
        cmean <- mean(col)
        csd   <- .column_sd(col)
        if (!is.finite(cmean) || (length(col) > 1L && !is.finite(csd))) {
          stop("Column '", nm, "' in `covariates` could not be scaled to finite values. ",
               "Rescale this covariate and try again.", call. = FALSE)
        }
        scaled_col <- (col - cmean) / csd
        if (any(!is.finite(scaled_col))) {
          stop("Column '", nm, "' in `covariates` could not be scaled to finite values. ",
               "Rescale this covariate and try again.", call. = FALSE)
        }
        whole <- all(col == round(col))
        n_val <- .n_values(col, scaled_col)
        if (n_val[2L] < n_val[1L]) {
          warning("The ", n_val[1L], " different values of covariate '", nm, "'", if (!whole) " (to 14 digits)", " are only ",
                  n_val[2L], " to the model, because some differ by too little next to the ",
                  "largest. Check the extreme values.", call. = FALSE)
        }
        mat <- matrix(scaled_col, ncol = 1, dimnames = list(NULL, nm))
        cov_parts[[nm]]      <- mat
        cov_means_list[[nm]] <- cmean
        cov_sds_list[[nm]]   <- csd

      } else {
        stop("Column '", nm, "' in `covariates` has unsupported class '",
             paste(class(col), collapse = "/"), "'. ",
             "Use numeric, integer, factor, ordered, character, or logical.",
             call. = FALSE)
      }
    }

    # (unnamed: cbind() would take a covariate called "deparse.level" for an option)
    cov_scaled <- do.call(cbind, unname(cov_parts))
    cov_means  <- unlist(cov_means_list)
    cov_names  <- colnames(cov_scaled) <- .unique_names(colnames(cov_scaled), !is.na(cov_means))
    cov_sds    <- unlist(cov_sds_list)
    cov_block  <- rep(seq_along(cov_parts), vapply(cov_parts, ncol, 1L))   # the covariate of each column
    names(cov_means) <- cov_names
    names(cov_sds)   <- cov_names
  }

  # For make_missing_splits(); with one row per species the row names do this.
  if (multi_obs) attr(latent$X, "row_labels") <- .row_labels(obs_species)

  out <- structure(
    list(
      X_scaled       = latent$X,
      X_raw          = X_raw,
      X_original     = X_original,
      preprocess_center = center,
      preprocess_scale = scale,
      means          = all_means,
      sds            = all_sds,
      species_names  = species_names,
      obs_species    = obs_species,
      obs_to_species = obs_to_species,
      input_row_order = input_row_order,
      n_species      = n_species,
      n_obs          = n_obs,
      multi_obs      = multi_obs,
      trait_names    = colnames(traits),
      latent_names   = colnames(latent$X),
      trait_map      = trait_map,
      p_latent       = ncol(latent$X),
      log_transform  = length(log_set) > 0,
      covariates     = cov_scaled,
      cov_means      = cov_means,
      cov_sds        = cov_sds,
      cov_names      = cov_names,
      cov_block      = cov_block
    ),
    class = "pigauto_data"
  )
  if (is.null(log_cols) && isTRUE(log_transform)) {
    for (note in .log_blocked_notes(input_traits, out, species_col, trait_types)) message(note$text)
  }
  out
}


# ---- Internal: align covariates to X_scaled / obs order ---------------------
# Named single-obs covariates → match species_names (tree tip order).
# Multi-obs + species_col → match obs_species, consuming rows per species.
# Unnamed → same input_row_order permutation as traits, and one row for each
# input row (n_input). Row names that R made (row numbers) count as unnamed;
# names that the user gave count as names, also when they are "1", "2", ...
align_covariates_to_obs <- function(covariates,
                                    species_names,
                                    obs_species,
                                    multi_obs,
                                    species_col,
                                    input_row_order,
                                    n_input,
                                    input_names = NULL,
                                    input_row_attr = NULL) {
  target_sp <- if (is.null(obs_species)) species_names else obs_species
  n_target  <- length(target_sp)
  n_cov     <- nrow(covariates)
  rn        <- .row_names_text(covariates)
  row_attr  <- .row_names_info(covariates, 0L)
  automatic <- .row_names_info(covariates) < 0L
  # Given as text, or kept as numbers in a table whose row names are species.
  given <- is.character(row_attr) || (!automatic && is.null(species_col))
  trivial_rn <- automatic ||
    (identical(rn, .as_species_names(seq_len(n_cov))) &&
       (multi_obs || !given || !any(rn %in% target_sp)))

  if (trivial_rn && !automatic && !multi_obs && is.null(species_col) && !identical(rn, input_names) &&
      is.character(row_attr)) {
    warning("The row names of `covariates` (", .first_names(rn, 3L), ") are no species, so its rows were paired ",
            "with the rows of `traits` by position. Give `covariates` the species names as row names, ",
            "or, if the order is right, remove its row names with rownames(covariates) <- NULL.", call. = FALSE)
  }

  id_col <- NULL
  if (!is.null(species_col) && species_col %in% names(covariates)) {
    id_col <- species_col
  }

  drop_id_col <- function(x, col) {
    if (is.null(col) || !col %in% names(x)) return(x)
    x[, setdiff(names(x), col), drop = FALSE]
  }

  stop_unmatched <- function(missing, what) {
    stop("Cannot match covariate rows to ", what, ". ",
         "Unmatched species: ",
         paste(utils::head(missing, 8L), collapse = ", "),
         if (length(missing) > 8L) ", ..." else "",
         ". Matching nrow alone is not enough; names must identify ",
         "the same species as aligned traits. Check the spelling, for ",
         "example \"_\" against \" \". If these species are only in the tree, ",
         "cut it first: ape::keep.tip().",
         if (is.null(id_col) && !trivial_rn) {
           paste0(" The row names of `covariates` start with: ",
                  paste(utils::head(rn, 3L), collapse = ", "),
                  if (!is.null(species_col)) {
                    paste0(". If they are not species and the rows are in ",
                           "the order of `traits`, remove them with ",
                           "rownames(covariates) <- NULL")
                  }, ".")
         },
         call. = FALSE)
  }

  # With `species_col`, row numbers left over from subsetting say nothing about
  # species; those tables follow row order below. as.matrix(), scale() and
  # rbind() turn the numbers into text such as "7" or "7.1".
  numbered <- !trivial_rn && (is.integer(row_attr) ||
    (all(grepl("^[0-9]+([.][0-9]+)*$", rn)) && !any(rn %in% target_sp)))
  # Row names shared with `traits`, as when both come from one table. They
  # count only if `traits` has names of its own, and species names come first.
  # With several rows per species they say which row is which.
  same_names <- !anyDuplicated(rn) && setequal(rn, input_names)
  own_names <- is.character(input_row_attr) ||
    !identical(input_names, .as_species_names(seq_len(n_input)))
  shared <- !is.null(species_col) && same_names && own_names &&
    if (is.null(id_col)) {
      !any(rn %in% target_sp) && (!trivial_rn ||
        (multi_obs && is.character(row_attr) && is.character(input_row_attr)))
    } else FALSE   # (names are used below, together with the species)
  if (shared) {
    covariates <- covariates[match(input_names, rn), , drop = FALSE]
  }

  if (!multi_obs && !trivial_rn && is.null(id_col)) {
    by_row <- !is.null(species_col) && (numbered || shared)
    if (!by_row) {
      idx <- match(target_sp, rn)
      if (anyNA(idx)) stop_unmatched(target_sp[is.na(idx)], "species")
      # Species called "1", "2", ...: such names can also be the row numbers of
      # another table, as model.matrix() and as.matrix() keep them. When the
      # order of the rows gives other pairs, one of the two readings is wrong.
      if (all(grepl("^[0-9]+$", rn)) && n_cov == n_input && !anyNA(input_row_order) &&
          any(idx != input_row_order)) {
        if (!is.null(species_col)) {
          stop("The row names of `covariates` (", .first_names(rn, 3L), ") can be ",
               "species or row numbers, and the two give species different ",
               "covariates. Add the '", species_col, "' column to `covariates`. ",
               "It must be a data frame.", call. = FALSE)
        }
        warning("The row names of `covariates` (", .first_names(rn, 3L), ") were taken ",
                "as species, and its rows are in another order than those of ",
                "`traits`. If they are row numbers, species get the wrong ",
                "covariates: then give `covariates` the row names of `traits`.",
                call. = FALSE)
      }
      return(covariates[idx, , drop = FALSE])
    }
  }

  if (!is.null(id_col)) {
    cov_sp <- .as_species_names(covariates[[id_col]])
    cov_data <- drop_id_col(covariates, id_col)
    used <- logical(n_cov)
    idx  <- integer(n_target)
    # Rows with the same name (as text) and species in both tables belong together.
    # Each pair counts by itself, whatever the other rows do; a warning names the rest.
    # (rows of species outside the tree were dropped)
    used_names <- input_names[input_row_order[!is.na(input_row_order)]]
    as_names <- multi_obs && !anyDuplicated(rn) && is.character(row_attr) && own_names
    if (as_names) {
      by_name <- match(input_names, rn)[input_row_order]
      other <- which(!is.na(by_name) & cov_sp[by_name] != target_sp)
      if (length(other)) {
        warning("Row '", rn[by_name[other[1L]]], "' belongs to ", target_sp[other[1L]], " in `traits` and to ",
                cov_sp[by_name[other[1L]]], " in `covariates`. Such rows (", length(other), ") were paired in ",
                "order within each species.", call. = FALSE)
      }
      same <- which(!is.na(by_name) & cov_sp[by_name] == target_sp)
      idx[same] <- by_name[same]
      used[by_name[same]] <- TRUE
      lost <- which(is.na(by_name) & !is.na(input_row_order))
      if (length(same) && length(lost)) {
        warning("Rows of `traits` without a row of the same name in `covariates` (", length(lost), ", the first is '",
                input_names[input_row_order[lost[1L]]], "') were paired in order within each species.", call. = FALSE)
      }
    }
    for (i in which(idx == 0L)) {
      hit <- which(!used & cov_sp == target_sp[[i]])
      if (!length(hit)) {
        have <- sum(cov_sp == target_sp[[i]])
        if (have) {
          stop("`covariates` has ", have, if (have == 1L) " row" else " rows", " for ", target_sp[[i]], ", but `traits` has ",
               sum(target_sp == target_sp[[i]]), ". Give `covariates` one row for each row of `traits`. If it holds one row ",
               "per species, repeat the rows: covariates[match(traits$", id_col, ", covariates$", id_col, "), ].", call. = FALSE)
        }
        stop_unmatched(target_sp[[i]], "observations")
      }
      idx[[i]] <- hit[[1L]]
      used[[idx[[i]]]] <- TRUE
    }
    extra <- unique(cov_sp[!used & cov_sp %in% target_sp])
    if (length(extra)) {
      warning("`covariates` has more rows than `traits` for: ",
              .first_names(extra), if (as_names && length(same)) {
                ". Rows were paired by their names and the others left out."
              } else ". The first rows of each species were used and the others left out.", call. = FALSE)
    }
    # The row numbers of two tables cut from one can show another pairing.
    if (multi_obs && !as_names && !anyDuplicated(rn) && all(used_names %in% rn)) {
      row <- !is.na(input_row_order)       # (species of the tree without a row have none)
      by_number <- match(input_names, rn)[input_row_order[row]]
      if (identical(cov_sp[by_number], target_sp[row]) && !identical(by_number, idx[row])) {
        warning("Rows of `covariates` were paired with the rows of `traits` in ",
                "order within each species, but the row names of the two tables ",
                "show another order. If the rows were sorted, sort both tables ",
                "in the same way. If the order is right, remove the row names ",
                "with rownames(covariates) <- NULL.", call. = FALSE)
      }
    }
    return(cov_data[idx, , drop = FALSE])
  }

  if (n_cov != n_input) {
    stop("`covariates` has ", n_cov, " rows but `traits` has ", n_input,
         " rows. Covariates matched by row order need one row for each row ",
         "of `traits`.", call. = FALSE)
  }
  if (anyNA(input_row_order)) {
    stop("`covariates` must name its species, because the tree has species ",
         "without a row in `traits` and they need covariates too. Give ",
         "`covariates` one named row for each species in the tree, or cut the ",
         "tree to the species in `traits` with ape::keep.tip().",
         call. = FALSE)
  }
  # Rows are now paired by position. Row names that show another order, or
  # that belong to nothing in `traits`, deserve a warning: the caller may have
  # sorted the table, or may expect a match by name.
  in_order <- TRUE
  if (!trivial_rn && !shared && !identical(rn, input_names)) {
    input_sp <- character(n_input)
    input_sp[input_row_order] <- target_sp
    in_order <- if (numbered) {
      !is.unsorted(as.numeric(sub("[.].*$", "", rn)))
    } else {
      identical(sub("[.][0-9]+$", "", rn), input_sp)
    }
  }
  # Numbers given as text that name neither species nor rows of `traits`.
  if (isTRUE(in_order) && numbered && is.character(row_attr) && !same_names && !multi_obs) {
    warning("The row names of `covariates` (", .first_names(rn, 3L), ") are no species and no row names of `traits`, so its ",
            "rows were paired with the rows of `traits` by position. To pair them by species, add the '", species_col,
            "' column to `covariates`. If the order is right, remove the row names with rownames(covariates) <- NULL.", call. = FALSE)
  }
  # Both tables cut from one keep the same row numbers.
  one_table <- !automatic && identical(row_attr, input_row_attr)
  other_order <- !shared && !one_table &&
    ((same_names && !identical(rn, input_names)) ||
       (!multi_obs && all(target_sp %in% rn) &&
          !identical(rn[input_row_order], target_sp)))
  if (!isTRUE(in_order)) {
    warning("The row names of `covariates` (",
            paste(utils::head(rn, 3L), collapse = ", "), ", ...) ",
            if (numbered) "are not in increasing order" else
              "do not match `traits`",
            ", so its rows were paired with the rows of `traits` by ",
            "position. If the two tables are not in the same order, species ",
            "get the wrong covariates. To pair them by species, add the '",
            species_col, "' column to `covariates`. If the order is right, ",
            "remove the row names with rownames(covariates) <- NULL.",
            call. = FALSE)
  } else if (other_order) {
    warning("The rows of `covariates` were paired with the rows of `traits` by ",
            "position, but `traits` has the row numbers of `covariates` in ",
            "another order, as row names or as species. If the two tables are ",
            "not in the same order, species get the wrong covariates. To pair ",
            "them by species, ",
            if (is.null(species_col)) {
              "give `covariates` the species as row names, as text."
            } else {
              paste0("add the '", species_col, "' column to `covariates`.")
            }, call. = FALSE)
  }
  covariates[input_row_order, , drop = FALSE]
}


# ---- Internal: detect trait types -------------------------------------------

.validate_declared_trait_type <- function(nm, x, tp) {
  obs <- x[!is.na(x)]
  ok <- switch(
    tp,
    binary = is.logical(x) ||
      (is.factor(x) && nlevels(x) == 2L) ||
      (is.numeric(x) && length(obs) > 0L && all(obs %in% c(0, 1))),
    categorical = is.factor(x) && !is.ordered(x) && nlevels(x) > 2L,
    ordinal = is.ordered(x),
    continuous = is.numeric(x) && !is.factor(x),
    count = is.numeric(x) && !is.factor(x),
    proportion = is.numeric(x) && !is.factor(x),
    zi_count = is.numeric(x) && !is.factor(x),
    TRUE
  )
  if (!isTRUE(ok)) {
    if (identical(unname(tp), "ordinal")) {
      # Backtick-quote non-syntactic names so the suggested code is valid R.
      nm_code <- deparse1(as.name(nm), backtick = TRUE)
      stop("Trait '", nm, "' is declared \"ordinal\", but you have not ",
           "provided the order of its levels. Pass ordinal_levels = list(",
           nm_code, " = c(...)) listing the levels from lowest to highest, ",
           "or make the column an ordered factor with ordered().",
           call. = FALSE)
    }
    stop("Trait '", nm, "' is declared \"", tp, "\" but the column ",
         "contradicts that type.",
         if (tp == "binary") paste0(
           " A binary column needs two levels. If only one was measured, name both, ",
           "for example factor(x, levels = c(\"no\", \"yes\")).", .two_number_hint(obs)),
         call. = FALSE)
  }
  invisible(TRUE)
}

# A yes/no trait coded with two numbers other than 0 and 1, such as 1 and 2.
.two_number_hint <- function(x) {
  two <- if (is.numeric(x)) sort(unique(x))
  if (length(two) != 2L) return("")
  paste0(" This column holds the numbers ", two[1L], " and ", two[2L], ". Only 0 and 1 are read as no and yes, so name what they mean, ",
         "for example factor(x, levels = c(", two[1L], ", ", two[2L], "), labels = c(\"no\", \"yes\")).")
}

#' @keywords internal
detect_trait_types <- function(traits, overrides = NULL) {
  types <- character(ncol(traits))
  names(types) <- colnames(traits)
  auto_count_cols <- character(0)
  neg_int_cols    <- character(0)

  if (!is.null(overrides)) {
    if (is.null(names(overrides)) || any(!nzchar(names(overrides)))) {
      stop("'trait_types' must be a named character vector.", call. = FALSE)
    }
    if (anyDuplicated(names(overrides))) {
      stop("'trait_types' names trait '",
           names(overrides)[anyDuplicated(names(overrides))],
           "' more than once. Give one type for each trait.", call. = FALSE)
    }
    unknown <- setdiff(names(overrides), colnames(traits))
    if (length(unknown)) {
      stop("'trait_types' names not found in trait columns: ",
           paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
  }

  for (nm in colnames(traits)) {
    x <- traits[[nm]]
    if (!is.null(overrides) && nm %in% names(overrides)) {
      types[nm] <- match.arg(overrides[nm],
                             c("continuous", "binary", "categorical",
                               "ordinal", "count", "proportion",
                               "zi_count"))
      .validate_declared_trait_type(nm, x, types[nm])
      next
    }
    if (is.ordered(x)) {
      nlev <- nlevels(x)
      types[nm] <- if (nlev == 2) "binary" else "ordinal"
    } else if (is.factor(x)) {
      nlev <- nlevels(x)
      types[nm] <- if (nlev == 2) "binary" else "categorical"
    } else if (is.integer(x)) {
      # A count cannot be negative.  Without this guard a negative integer
      # column auto-detects as "count" and its log1p encoding produces NaN
      # (P1-13).  This is a fail-closed correction, not a heuristic: the
      # data contradict the type.
      if (any(x < 0, na.rm = TRUE)) {
        types[nm] <- "continuous"
        neg_int_cols <- c(neg_int_cols, nm)
      } else {
        types[nm] <- "count"
        auto_count_cols <- c(auto_count_cols, nm)
      }
    } else if (is.numeric(x)) {
      types[nm] <- "continuous"
    } else {
      stop("Cannot determine type for column '", nm, "' (class: ",
           paste(class(x), collapse = "/"), ").")
    }
  }

  for (nm in names(types)[types == "categorical"]) {
    x <- traits[[nm]]
    unused <- setdiff(levels(x), as.character(x))
    if (length(unused) && !all(is.na(x))) {
      warning("Trait '", nm, "' has levels that no row has: ",
              paste(utils::head(unused, 5), collapse = ", "),
              if (length(unused) > 5) ", ...",
              ". They still take part of the probability (almost none with the joint model, more with ",
              "`trait_model = \"older\"`). Remove them with ",
              "droplevels() unless a missing value could be one of them.",
              call. = FALSE)
    }
  }

  # P1-13: `read.csv()` returns whole-number columns as integer, so a
  # continuous trait measured in whole units silently becomes a "count"
  # (log1p-encoded, count semantics downstream).  Auto-detection cannot
  # tell the two apart from storage class alone, so surface the decision
  # rather than making it silently.
  # A message, not a warning: genuine count traits are common, and warning on
  # every one of them would cry wolf (and trip `expect_silent()` tests).  The
  # point is to make the inference visible, not to alarm.
  if (length(auto_count_cols)) {
    message("Auto-detected trait type \"count\" (log1p-encoded) for integer ",
            "column(s): ", paste(auto_count_cols, collapse = ", "),
            ". If any is a continuous measurement stored as whole numbers ",
            "(common after read.csv), override it: ",
            .check_pigauto_trait_action(auto_count_cols[1], "continuous"), ".")
  }
  for (note in .zero_one_notes(traits, lapply(auto_count_cols, function(nm) list(name = nm, type = "count")))) message(note)
  if (length(neg_int_cols)) {
    message("Integer column(s) with negative values treated as continuous, ",
            "not count: ", paste(neg_int_cols, collapse = ", "),
            " (a count cannot be negative).")
  }
  types
}


# ---- Internal: build trait map ----------------------------------------------

#' Internal: build trait map from type labels
#' @keywords internal
#' @noRd
build_trait_map <- function(traits, types, log_set, center, scale,
                            multi_proportion_groups = NULL) {
  tmap <- list()
  col_offset <- 0L
  group_member_cols <- unlist(multi_proportion_groups, use.names = FALSE)

  # Iterate over named columns of `types` (which excludes group members)
  for (nm in names(types)) {
    tp <- unname(types[nm])
    x  <- traits[[nm]][!is.na(traits[[nm]])]

    entry <- list(name = nm, type = tp)

    if (tp == "continuous") {
      do_log <- nm %in% log_set
      vals <- if (do_log) log(x) else as.numeric(x)
      m <- if (center && length(vals) > 0) mean(vals) else 0
      s <- if (scale && length(vals) > 1) .column_sd(vals) else 1
      # (the values themselves: the log of a unit must not decide)
      flat <- .is_flat(x)
      if (s == 0 || flat) s <- 1
      if (length(vals) && any(!is.finite(c(m, s, (range(vals) - m) / s)))) {
        stop("Trait '", nm, "' could not be scaled to finite values. ",
             "Use a larger unit for it and try again.", call. = FALSE)
      }
      # Numbers have 16 digits: next to such a value the others are all alike.
      away <- abs(vals / s - stats::median(vals / s))
      if (length(vals) && stats::median(away) > 0 && max(away) > 1e12 * stats::median(away)) {
        warning("Trait '", nm, "' has a value so far from the others that these can hardly be ",
                "told apart next to it. Check that value; if it is an error, make it missing.",
                call. = FALSE)
      }
      size <- if (length(vals) > 1L) .column_sd(vals) / s else 1
      if (!flat && size > 0 && (size < 1e-100 || size > 1e100)) {
        stop("Without scaling, the squares of trait '", nm, "' are too small or too large to compute ",
             "with. Use scale = TRUE or another unit.", call. = FALSE)
      }
      entry$spread_known <- !flat
      entry$n_latent      <- 1L
      entry$latent_cols   <- col_offset + 1L
      entry$levels        <- NULL
      entry$log_transform <- do_log
      entry$mean          <- m
      entry$sd            <- s
      # Phase G (2026-05-01): observed range in original units, used by
      # the optional `clamp_outliers` argument to predict.pigauto_fit() to
      # cap tail-extrapolation amplified by the back-transform.  Only
      # populated for log-transformed traits where expm1/exp() can blow up
      # latent overshoots; left NA for untransformed continuous (which
      # decode linearly and don't need clamping).
      if (do_log && length(stats::na.omit(as.numeric(x))) > 0L) {
        entry$obs_max <- max(as.numeric(x), na.rm = TRUE)
        entry$obs_min <- min(as.numeric(x), na.rm = TRUE)
      } else {
        entry$obs_max <- NA_real_
        entry$obs_min <- NA_real_
      }

    } else if (tp == "count") {
      # P1-10 fail-closed: count encoding is log1p, so a negative value
      # would silently become NaN and propagate through the whole latent
      # matrix. Auto-detection now routes negative integers to continuous,
      # but an explicit trait_types = c(x = "count") can still contradict
      # the data — refuse rather than encode nonsense.
      xnum <- as.numeric(x)
      if (any(xnum < 0, na.rm = TRUE)) {
        stop("Trait '", nm, "' is typed \"count\" but contains negative ",
             "value(s) (min = ", min(xnum, na.rm = TRUE), "). Counts cannot ",
             "be negative and are log1p-encoded, which would produce NaN. ",
             "Use ", .check_pigauto_trait_action(nm, "continuous"), " instead.",
             call. = FALSE)
      }
      vals <- log1p(xnum)
      m <- if (center && length(vals) > 0) mean(vals) else 0
      s <- if (scale && length(vals) > 1) stats::sd(vals) else 1
      if (s == 0) s <- 1
      entry$spread_known <- !.is_flat(vals)
      entry$n_latent      <- 1L
      entry$latent_cols   <- col_offset + 1L
      entry$levels        <- NULL
      entry$log_transform <- FALSE
      entry$mean          <- m
      entry$sd            <- s
      # Phase G: count is always log1p-z; expm1 back-transform amplifies
      # tail overshoots.  Clamp at obs_max * clamp_factor when the user
      # opts in via predict(clamp_outliers = TRUE).
      if (length(stats::na.omit(as.numeric(x))) > 0L) {
        entry$obs_max <- max(as.numeric(x), na.rm = TRUE)
        entry$obs_min <- min(as.numeric(x), na.rm = TRUE)
      } else {
        entry$obs_max <- NA_real_
        entry$obs_min <- NA_real_
      }

    } else if (tp == "ordinal") {
      int_vals <- as.integer(x) - 1L  # 0-based
      vals <- as.numeric(int_vals)
      m <- if (center && length(vals) > 0) mean(vals) else 0
      s <- if (scale && length(vals) > 1) stats::sd(vals) else 1
      if (s == 0) s <- 1
      entry$spread_known <- !.is_flat(vals)
      entry$n_latent      <- 1L
      entry$latent_cols   <- col_offset + 1L
      entry$levels        <- levels(traits[[nm]])
      entry$log_transform <- FALSE
      entry$mean          <- m
      entry$sd            <- s

    } else if (tp == "binary") {
      levs <- levels(traits[[nm]])
      # A numeric 0/1 column has both levels even if only one was observed.
      if (is.null(levs)) levs <- if (is.numeric(x)) c(0, 1) else sort(unique(x))
      entry$n_latent      <- 1L
      entry$latent_cols   <- col_offset + 1L
      entry$levels        <- levs
      entry$log_transform <- FALSE
      entry$mean          <- NA_real_
      entry$sd            <- NA_real_

    } else if (tp == "categorical") {
      levs <- levels(traits[[nm]])
      if (is.null(levs)) levs <- sort(unique(x))
      K <- length(levs)
      entry$n_latent      <- K
      entry$latent_cols   <- col_offset + seq_len(K)
      entry$levels        <- levs
      entry$log_transform <- FALSE
      entry$mean          <- NA_real_
      entry$sd            <- NA_real_

    } else if (tp == "proportion") {
      # P1-10 fail-closed: the 0.001/0.999 clamp exists to keep qlogis()
      # finite at exact 0 and 1 — NOT to absorb out-of-range data. Values
      # like 1.5 or -0.3 (or a 0-100 percentage column mistyped as a
      # proportion) were silently squashed to the boundary and encoded as
      # if they were legitimate. Refuse them; keep clamping the boundary.
      xnum <- as.numeric(x)
      bad <- which(is.finite(xnum) & (xnum < 0 | xnum > 1))
      if (length(bad)) {
        rng <- range(xnum[bad])
        stop("Trait '", nm, "' is typed \"proportion\" but ", length(bad),
             " value(s) fall outside [0, 1] (range ", rng[1], " to ", rng[2],
             "). If these are percentages, divide by 100; if the trait is ",
             "unbounded, use \"continuous\".", call. = FALSE)
      }
      # Logit transform: qlogis(clamp(x, 0.001, 0.999)), then z-score
      vals <- stats::qlogis(pmin(pmax(xnum, 0.001), 0.999))
      m <- if (center && length(vals) > 0) mean(vals) else 0
      s <- if (scale && length(vals) > 1) stats::sd(vals) else 1
      if (s == 0) s <- 1
      entry$spread_known <- !.is_flat(vals)
      # (one value in all rows, such as 0: gaps get that value and not its clamped form)
      if (length(xnum) >= 3L && all(xnum == xnum[1L])) entry$constant <- xnum[1L]
      entry$n_latent      <- 1L
      entry$latent_cols   <- col_offset + 1L
      entry$levels        <- NULL
      entry$log_transform <- FALSE
      entry$mean          <- m
      entry$sd            <- s

    } else if (tp == "zi_count") {
      # Two latent columns: gate (binary 0/1) + magnitude (log1p-z of non-zeros)
      if (any(x < 0)) {
        stop("Trait '", nm, "' is typed \"zi_count\" but contains negative ",
             "value(s) (min = ", min(x), "). Counts cannot be negative. ",
             "Correct them, or set them to NA if they code missing data.",
             call. = FALSE)
      }
      part <- abs(x - round(x)) > pmax(1e-8, 8 * .Machine$double.eps * abs(x))   # (0.1 * 3 * 10 is a 3)
      if (any(part)) {
        stop("Trait '", nm, "' is typed \"zi_count\" but contains values that are not whole ",
             "numbers (such as ", format(x[part][1L], digits = 15), "). This type is only for counts.",
             call. = FALSE)
      }
      x <- round(x)
      nz <- x[x > 0]
      nz_log <- if (length(nz) > 0) log1p(as.numeric(nz)) else numeric(0)
      m_nz <- if (center && length(nz_log) > 0) mean(nz_log) else 0
      s_nz <- if (scale && length(nz_log) > 1) stats::sd(nz_log) else 1
      if (s_nz == 0) s_nz <- 1
      entry$spread_known <- !.is_flat(nz_log)
      entry$n_latent      <- 2L
      entry$latent_cols   <- col_offset + 1:2
      entry$levels        <- NULL
      entry$log_transform <- FALSE
      entry$mean          <- m_nz      # for magnitude column z-scoring
      entry$sd            <- s_nz
      entry$zero_frac     <- sum(x == 0) / length(x)
      # Phase G: same expm1 amplification hazard as count.  Use the
      # non-zero observations to derive the clamp range (zero values
      # would push obs_min to 0 and make the lower clamp meaningless).
      if (length(nz) > 0L) {
        entry$obs_max <- max(as.numeric(nz), na.rm = TRUE)
        entry$obs_min <- min(as.numeric(nz), na.rm = TRUE)
      } else {
        entry$obs_max <- NA_real_
        entry$obs_min <- NA_real_
      }
    }

    # Measured values, one for each row, for donor matching (R/pmm.R).
    if (pmm_is_eligible(entry)) entry$observed <- as.numeric(traits[[nm]])

    col_offset <- col_offset + entry$n_latent
    tmap[[nm]] <- entry
  }

  # ---- Multi-proportion group entries (CLR + per-component z-scoring) ----
  # Each group becomes ONE trait_map entry with K latent columns.
  if (!is.null(multi_proportion_groups)) {
    eps <- 1e-6   # for log-safety on observed zeros
    for (gnm in names(multi_proportion_groups)) {
      gcols <- multi_proportion_groups[[gnm]]
      K <- length(gcols)
      mat_raw <- as.matrix(traits[, gcols, drop = FALSE])
      storage.mode(mat_raw) <- "double"

      # Only use rows with NO NAs across the group for fitting mean/sd
      complete_rows <- stats::complete.cases(mat_raw)
      mat_fit <- mat_raw[complete_rows, , drop = FALSE]

      # P1-10 fail-closed: the group is documented as summing to 1, but
      # nothing enforced it. The eps-clamp + renormalise below will happily
      # turn ANY complete row into a simplex point — including a row of all
      # zeros (which becomes a uniform composition invented from no data)
      # and a 0-100 percentage row (silently rescaled). Both then encode as
      # if legitimate. Check before renormalising.
      if (nrow(mat_fit) > 0L) {
        if (any(mat_fit < 0, na.rm = TRUE)) {
          stop("multi_proportion group '", gnm, "' contains negative value(s) ",
               "(min = ", min(mat_fit, na.rm = TRUE), "). Compositional ",
               "components must be non-negative.", call. = FALSE)
        }
        rs_check <- rowSums(mat_fit)
        bad <- which(abs(rs_check - 1) > 0.01)
        if (length(bad)) {
          stop("multi_proportion group '", gnm, "' has ", length(bad),
               " complete row(s) whose components do not sum to 1 ",
               "(observed sums range ", signif(min(rs_check[bad]), 4), " to ",
               signif(max(rs_check[bad]), 4), "; tolerance 1%). ",
               "If these are percentages, divide by 100; if a row is entirely ",
               "unobserved, set its components to NA rather than 0.",
               call. = FALSE)
        }
      }

      # A partly observed row is not used for fitting, but completion keeps
      # its observed components, so they must be able to belong to a
      # composition that sums to 1.
      partial <- !complete_rows & rowSums(!is.na(mat_raw)) > 0L
      if (any(partial)) {
        mat_part <- mat_raw[partial, , drop = FALSE]
        if (any(mat_part < 0, na.rm = TRUE)) {
          stop("multi_proportion group '", gnm, "' contains negative value(s) ",
               "in a partly observed row. Compositional components must be ",
               "non-negative.", call. = FALSE)
        }
        if (any(rowSums(mat_part, na.rm = TRUE) > 1.01)) {
          stop("multi_proportion group '", gnm, "' has partly observed row(s) ",
               "whose observed components already sum to more than 1 ",
               "(tolerance 1%). If these are percentages, divide by 100.",
               call. = FALSE)
        }
      }

      # Handle zeros: replace with eps, re-normalise so rows still sum to ~1
      if (nrow(mat_fit) > 0L) {
        mat_fit <- pmax(mat_fit, eps)
        rs <- rowSums(mat_fit)
        mat_fit <- mat_fit / rs
        # CLR: log(x) - mean(log(x)) row-wise
        log_mat <- log(mat_fit)
        gmean_row <- rowMeans(log_mat)
        clr_mat <- log_mat - gmean_row
      } else {
        clr_mat <- matrix(NA_real_, 0L, K)
      }

      mu <- if (center && nrow(clr_mat) > 0L) colMeans(clr_mat) else rep(0, K)
      sd_vec <- if (scale && nrow(clr_mat) > 1L) {
        apply(clr_mat, 2L, stats::sd)
      } else {
        rep(1, K)
      }
      sd_vec[sd_vec == 0] <- 1

      entry <- list(
        name          = gnm,
        type          = "multi_proportion",
        n_latent      = K,
        latent_cols   = col_offset + seq_len(K),
        levels        = gcols,      # component names
        input_cols    = gcols,      # original column names in traits
        log_transform = FALSE,
        mean          = mu,         # K-vector
        sd            = sd_vec,     # K-vector
        epsilon       = eps
      )
      col_offset <- col_offset + K
      tmap[[gnm]] <- entry
    }
  }

  tmap
}


# ---- Internal: encode to latent matrix --------------------------------------

#' @keywords internal
encode_to_latent <- function(traits, trait_map) {
  n       <- nrow(traits)
  p_latent <- sum(vapply(trait_map, "[[", integer(1), "n_latent"))
  X       <- matrix(NA_real_, nrow = n, ncol = p_latent)

  lat_names <- character(p_latent)

  for (tm in trait_map) {
    nm  <- tm$name
    col <- traits[[nm]]

    if (tm$type == "continuous") {
      vals <- as.numeric(col)
      if (tm$log_transform) vals <- log(vals)
      vals <- (vals - tm$mean) / tm$sd
      X[, tm$latent_cols] <- vals
      lat_names[tm$latent_cols] <- nm

    } else if (tm$type == "count") {
      vals <- log1p(as.numeric(col))
      vals <- (vals - tm$mean) / tm$sd
      X[, tm$latent_cols] <- vals
      lat_names[tm$latent_cols] <- nm

    } else if (tm$type == "ordinal") {
      vals <- as.numeric(as.integer(col) - 1L)
      vals <- (vals - tm$mean) / tm$sd
      X[, tm$latent_cols] <- vals
      lat_names[tm$latent_cols] <- nm

    } else if (tm$type == "binary") {
      # Second level = 1, first level = 0
      vals <- as.numeric(col == tm$levels[2])
      vals[is.na(col)] <- NA_real_
      X[, tm$latent_cols] <- vals
      lat_names[tm$latent_cols] <- nm

    } else if (tm$type == "categorical") {
      K    <- tm$n_latent
      levs <- tm$levels
      for (k in seq_len(K)) {
        vals <- as.numeric(col == levs[k])
        vals[is.na(col)] <- NA_real_
        X[, tm$latent_cols[k]] <- vals
        lat_names[tm$latent_cols[k]] <- paste0(nm, "=", levs[k])
      }

    } else if (tm$type == "proportion") {
      vals <- as.numeric(col)
      vals <- stats::qlogis(pmin(pmax(vals, 0.001), 0.999))
      vals <- (vals - tm$mean) / tm$sd
      X[, tm$latent_cols] <- vals
      lat_names[tm$latent_cols] <- nm

    } else if (tm$type == "multi_proportion") {
      # K CLR columns, per-component z-score, small epsilon for zeros
      mat_raw <- as.matrix(traits[, tm$input_cols, drop = FALSE])
      storage.mode(mat_raw) <- "double"
      K  <- tm$n_latent
      lc <- tm$latent_cols
      eps <- tm$epsilon

      complete_rows <- stats::complete.cases(mat_raw)

      # Replace zeros/small values with epsilon and re-normalise
      mat <- mat_raw
      mat[complete_rows, ] <- pmax(mat_raw[complete_rows, , drop = FALSE], eps)
      rs <- rowSums(mat[complete_rows, , drop = FALSE])
      mat[complete_rows, ] <- mat[complete_rows, , drop = FALSE] / rs

      # CLR
      clr <- matrix(NA_real_, nrow(mat_raw), K)
      if (any(complete_rows)) {
        log_mat <- log(mat[complete_rows, , drop = FALSE])
        clr[complete_rows, ] <- log_mat - rowMeans(log_mat)
      }
      # Per-component z-score
      for (k in seq_len(K)) {
        clr[, k] <- (clr[, k] - tm$mean[k]) / tm$sd[k]
      }
      X[, lc] <- clr
      lat_names[lc] <- paste0(tm$name, "=", tm$levels)
      next

    } else if (tm$type == "zi_count") {
      lc <- tm$latent_cols
      raw <- as.numeric(col)
      # Column 1 (gate): 0 = zero, 1 = non-zero, NA = missing
      gate <- rep(NA_real_, length(raw))
      gate[!is.na(raw) & raw == 0] <- 0
      gate[!is.na(raw) & raw > 0]  <- 1
      X[, lc[1]] <- gate
      lat_names[lc[1]] <- paste0(nm, "_gate")
      # Column 2 (magnitude): log1p-z of non-zero values, NA otherwise
      mag <- rep(NA_real_, length(raw))
      nz_idx <- !is.na(raw) & raw > 0
      if (any(nz_idx)) {
        mag[nz_idx] <- (log1p(raw[nz_idx]) - tm$mean) / tm$sd
      }
      X[, lc[2]] <- mag
      lat_names[lc[2]] <- paste0(nm, "_mag")
    }
  }

  rownames(X) <- rownames(traits)
  colnames(X) <- .unique_latent(lat_names, trait_map)
  list(X = X)
}


#' @rdname preprocess_traits
#' @param x A preprocessed trait-data object.
#' @param ... Ignored. Included for compatibility with the base \code{print()}
#'   generic.
#' @section Printing:
#' Reports species and trait counts, and observation counts plus the
#' observation-per-species range and median in multi-observation mode.
#' With \code{trait_map}, it reports type counts and the latent-column
#' count. Without \code{trait_map}, it reports column names and log-transform
#' status. Missing counts are printed per original trait column among matched
#' input rows. Older objects without original data show latent-column counts.
#' Covariates are
#' stored in \code{x$covariates}, not displayed by this method. The dots
#' argument is unused.
#' @return The print method returns `x` invisibly.
#' @export
print.pigauto_data <- function(x, ...) {
  cat("pigauto_data\n")
  cat("  Species:", x$n_species %||% length(x$species_names), "\n")
  if (isTRUE(x$multi_obs)) {
    cat("  Observations:", x$n_obs, "\n")
    obs_per_sp <- table(x$obs_to_species)
    cat("  Obs/species: min=", min(obs_per_sp), " median=",
        stats::median(obs_per_sp), " max=", max(obs_per_sp), "\n", sep = "")
  }
  cat("  Traits: ", length(x$trait_names), "\n")

  if (!is.null(x$trait_map)) {
    types <- vapply(x$trait_map, "[[", character(1), "type")
    type_tab <- table(types)
    cat("  Types:  ",
        paste(names(type_tab), type_tab, sep = "=", collapse = ", "), "\n")
    cat("  Latent columns:", x$p_latent, "\n")
  } else {
    cat("  Columns:", paste(x$trait_names, collapse = ", "), "\n")
    cat("  Log-transformed:", x$log_transform, "\n")
  }

  if (!is.null(x$X_original)) {
    original <- x$X_original
    if (!is.null(x$input_row_order)) {
      original <- original[!is.na(x$input_row_order), , drop = FALSE]
    }
    cat("  Missing values by input trait:\n")
    cat(sprintf("    %s: %d of %d\n", colnames(original), colSums(is.na(original)),
                nrow(original)), sep = "")
  } else if (anyNA(x$X_scaled)) {
    cat("  Missing values by latent column:\n")
    labels <- colnames(x$X_scaled) %||% seq_len(ncol(x$X_scaled))
    cat(sprintf("    %s: %d of %d\n", labels, colSums(is.na(x$X_scaled)),
                nrow(x$X_scaled)), sep = "")
  }
  invisible(x)
}


# Bytes, not characters, so that text in another encoding is not an error.
.is_blank_text <- function(v) {
  !is.na(v) & grepl("^[ \t\r\n]*$", as.character(v), useBytes = TRUE)
}

# A blank cell in a text column of a CSV file is read as "", which would become
# a class of its own: counted as measured and never filled.
.warn_blank_text <- function(traits) {
  blank <- vapply(traits, function(v) {
    if (is.character(v) || is.factor(v)) {
      sum(.is_blank_text(v))
    } else 0L
  }, integer(1))
  blank <- blank[blank > 0L]
  if (length(blank)) {
    warning("Blank text cells are treated as a class of their own, not as ",
            "missing: ", paste0(names(blank), " (", blank, ")", collapse = ", "),
            ". If they are missing values, set them to NA, for example by reading ",
            "the file with read.csv(file, na.strings = c(\"\", \"NA\")).",
            call. = FALSE)
  }
  invisible(NULL)
}

# The number of different values in v and how many of them z keeps apart. (Without
# differences that are only rounding, so to 14 digits, except for whole numbers.)
.n_values <- function(v, z) {
  if (any(v != round(v))) v <- signif(v, 14L)
  v <- match(v, unique(v)); z <- match(z, unique(z))
  lost <- length(unique(paste(v, z))) - length(unique(z))
  c(length(unique(v)), length(unique(v)) - lost)
}

# Different measured values can be one value on the scale of the model.
.warn_merged <- function(traits, X, trait_map) {
  for (tm in trait_map) {
    if (!tm$type %in% c("continuous", "count", "proportion", "zi_count")) next
    v <- as.double(traits[[tm$name]]); z <- X[, tm$latent_cols[length(tm$latent_cols)]]
    ok <- !is.na(v) & !is.na(z); v <- v[ok]; z <- z[ok]
    if (!length(v)) next
    # (without differences that are only rounding)
    n_val <- .n_values(v, z); from <- n_val[1L]; to <- n_val[2L]; whole <- all(v == round(v))
    if (to >= from) next
    warning("The ", from, " different measured values of '", tm$name, "'", if (!whole) " (to 14 digits)", " are only ", to, " to the model. ",
            if (tm$type == "proportion") {
              paste0("It takes proportions below 0.001 as 0.001 and those above 0.999 as 0.999. For rare events, ",
                     "declare the trait \"continuous\" (with log_transform = TRUE if there are no zeros).")
            } else {
              paste0("Numbers have 16 digits, and some of these differ by less, for their size or next to the ",
                     "largest. Check the extreme values, or subtract a constant from all.")
            }, call. = FALSE)
  }
}

# The same value everywhere, up to the rounding of double precision, whatever the
# units. (Values far from zero, such as times in seconds, can still differ: next
# to 1e15 a difference of 1 is real.)
.is_flat <- function(v) {
  v <- as.double(v)                         # (integers can overflow)
  if (length(v) > 1L && all(v == round(v))) return(max(v) == min(v))   # (whole numbers are exact)
  length(v) < 2L || max(v) - min(v) <= 2 * .Machine$double.eps * max(abs(v))
}

# SD of a column. The squares of very small values are zero, and those of very
# large ones infinite, so divide first.
.column_sd <- function(v) {
  size <- if (length(v)) max(abs(v)) else 0
  if (is.finite(size) && size > 0 && (size < 1e-100 || size > 1e100)) {
    size * stats::sd(v / size)
  } else stats::sd(v)
}

# A made-up column name ("diet=1" for class 1 of trait diet) can be the name of
# another trait. The made-up one then gets a mark, so that each column has its own.
.unique_latent <- function(nms, trait_map) {
  .unique_names(nms, unlist(lapply(trait_map, function(tm) rep(tm$n_latent == 1L, tm$n_latent))))
}

.unique_names <- function(nms, own) {
  taken <- nms[own]
  for (j in which(!own)) {
    while (nms[j] %in% taken) nms[j] <- paste0(nms[j], "~")
    taken <- c(taken, nms[j])
  }
  nms
}

# Row names as text. rownames() can give "1e+05" for row name 100000.
.row_names_text <- function(x) {
  .as_species_names(attr(x, "row.names"))
}

# One label for each row, for data with several rows per species: the species and
# the place of the row among the rows of that species in the user's table.
.row_labels <- function(sp) {
  paste(sp, sprintf("%09d", stats::ave(seq_along(sp), sp, FUN = seq_along)),
        sep = "\r")
}


# Columns that a table can hold but a trait or covariate cannot be: a matrix or
# table inside one column, and a factor with a level NA.
.check_columns <- function(x, what) {
  for (j in seq_along(x)) {
    v <- x[[j]]; nm <- names(x)[j]
    if (NCOL(v) > 1L || length(dim(v)) > 2L) {
      stop("Column '", nm, "' in `", what, "` holds a table with ", NCOL(v),
           " columns. Give each of them as a column of its own.", call. = FALSE)
    }
    if (inherits(v, "integer64")) {
      stop("Column '", nm, "' in `", what, "` holds 64-bit integers (class integer64), which cannot ",
           "take fills with decimals. Convert it first, for example with as.numeric().", call. = FALSE)
    }
    if (is.factor(v) && anyNA(levels(v))) {
      stop("Column '", nm, "' in `", what, "` is a factor with a level NA, as addNA() makes. ",
           "Give that level a name, such as \"unknown\", or use factor(as.character(x)) ",
           "to have these cells missing.", call. = FALSE)
    }
  }
  invisible(NULL)
}

# Whole-number columns with only 0 and 1 that were taken for counts.
.zero_one_notes <- function(traits, trait_map, trait_types = NULL) {
  unlist(lapply(trait_map, function(tm) {
    if (tm$type != "count" || tm$name %in% names(trait_types)) return(NULL)
    value <- stats::na.omit(traits[[tm$name]])
    if (!length(value) || !all(value %in% 0:1)) return(NULL)
    paste0("Trait '", tm$name, "' holds only 0 and 1 and is treated as a count. If it is a yes/no trait, use ",
           .check_pigauto_trait_action(tm$name, "binary"), ".")
  }))
}
