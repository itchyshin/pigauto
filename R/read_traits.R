#' Read trait data from a CSV file or data frame
#'
#' Loads trait data and sets species names as row names. If a CSV path is
#' supplied, it is read with \code{read.csv}, with the species column as text, so
#' that an identifier such as \code{001} keeps its zeros. Column names stay as they
#' are in the file, also with spaces (\code{"body mass"}), so use them that way in
#' \code{trait_cols}, \code{trait_types} and the like. A column without a name is
#' called \code{"X"}. A name used twice is an error. (\code{read.csv()} itself
#' changes such names, unless you set \code{check.names = FALSE}.) A blank cell in a text column is
#' then read as a class of its own, with a warning, not as missing, unless all other
#' cells of the column are numbers or all are \code{TRUE}, \code{FALSE}, \code{T} or \code{F}. If your file has blank cells for missing values,
#' use \code{na.strings = c("", "NA")}. Labels such as \code{01} stay as they are in the
#' species column and in columns named in \code{factor_cols} or \code{ordered_cols}; elsewhere
#' they are read as numbers. All species identifiers must be
#' present and unique because row names identify one trait row per species. For
#' repeated observations, use \code{read.csv()} and pass the resulting data
#' frame with \code{species_col} to \code{check_pigauto()} and \code{impute()}.
#' By default, all non-species columns are returned (numeric, factor, integer,
#' etc.). Use \code{trait_cols} to select a subset.
#'
#' @param x character path to a CSV file, or a \code{data.frame}.
#' @param species_col character. Name of the column containing species names
#'   (default \code{"species"}).
#' @param trait_cols character vector of column names to include. If
#'   \code{NULL} (default), all columns except \code{species_col} are used.
#' @param factor_cols character vector of columns to coerce to \code{factor}.
#' @param ordered_cols character vector of columns to coerce to \code{ordered}.
#'   Text values that are all numbers are ordered by number. Other text is
#'   ordered alphabetically, and a factor keeps the order of its levels; use
#'   \code{ordinal_levels} to give the order.
#' @param ordinal_levels named list specifying the scientific order of ordinal
#'   levels, for example \code{list(status = c("LC", "NT", "VU", "EN", "CR"))}.
#'   Each named column is converted to an ordered factor. Unlisted observed
#'   values are an error, so a misspelling cannot silently become missing.
#' @param na.strings character. Cell contents that mean a missing value when \code{x} is a
#'   file, as in \code{\link[utils]{read.csv}}. Not used for a \code{data.frame}.
#' @return A \code{data.frame} with unique species names as row names.
#' @seealso [read_tree()]; [check_pigauto()], the next step.
#' @examples
#' df <- data.frame(species = c("Sp_a", "Sp_b"), mass = c(10, 20))
#' traits <- read_traits(df, species_col = "species")
#' @importFrom utils read.csv
#' @export
read_traits <- function(x, species_col = "species", trait_cols = NULL,
                        factor_cols = NULL, ordered_cols = NULL,
                        ordinal_levels = NULL, na.strings = "NA") {
  if (is.character(x)) {
    if (!file.exists(x)) stop("Trait file not found: ", x)
    path <- x
    x <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = na.strings)
    header <- names(x)
    names(x) <- .name_blank_columns(header)
    # Identifiers and class labels such as 001 are text, not the number 1.
    as_text <- intersect(c(if (length(species_col) == 1L) species_col, factor_cols, ordered_cols,
                           names(ordinal_levels)), names(x))
    as_text <- match(as_text[!vapply(x[as_text], is.character, TRUE)], names(x))
    if (length(as_text)) {
      kind <- rep(NA_character_, length(x)); kind[as_text] <- "character"
      text <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, colClasses = kind,
                       na.strings = na.strings)
      x[as_text] <- lapply(text[as_text], function(v) { v <- trimws(v); v[!nzchar(v)] <- NA; v })
    }
    # (spaces around a species name are typing slips, and would keep it from its place in the tree)
    if (length(species_col) == 1L && species_col %in% names(x)) x[[species_col]] <- trimws(x[[species_col]])
    used <- setdiff(if (is.null(trait_cols)) names(x) else intersect(trait_cols, names(x)), species_col)
    blank <- used[vapply(x[used], function(v) is.character(v) && any(!nzchar(trimws(v)), na.rm = TRUE), TRUE)]
    if (length(blank)) {
      warning("Blank cells in ", paste(blank, collapse = ", "), " are read as a class of their own. ",
              "If they are missing values, use na.strings = c(\"\", \"NA\").", call. = FALSE)
    }
  }
  if (!is.data.frame(x)) {
    stop("'x' must be a data.frame or a path to a CSV file.")
  }
  x <- as.data.frame(x)   # a tibble would drop the species row names later
  if (anyDuplicated(names(x))) {
    stop("'x' has more than one column named '",
         names(x)[anyDuplicated(names(x))],
         "'. Rename the columns so that each name is used once.", call. = FALSE)
  }
  if (!(species_col %in% names(x))) {
    stop("Column '", species_col, "' not found. Available columns: ",
         paste(names(x), collapse = ", "))
  }

  species <- .as_species_names(x[[species_col]])
  if (anyNA(species) || any(!nzchar(trimws(species)))) {
    stop("Species identifiers cannot be missing or blank in column '",
         species_col, "'.", call. = FALSE)
  }
  if (anyDuplicated(species)) {
    stop("Duplicate species names found in column '", species_col, "'. ",
         "read_traits() needs one row per species. For repeated measurements, ",
         "read the file with read.csv() and pass species_col = \"", species_col,
         "\" to check_pigauto() and impute().", call. = FALSE)
  }

  if (is.null(trait_cols)) {
    trait_cols <- setdiff(names(x), species_col)
    if (length(trait_cols) == 0) {
      stop("No trait columns found (excluding '", species_col, "').")
    }
  } else {
    missing_cols <- setdiff(trait_cols, names(x))
    if (length(missing_cols) > 0) {
      stop("Trait columns not found: ", paste(missing_cols, collapse = ", "))
    }
  }

  if (anyDuplicated(trait_cols)) {
    stop("'trait_cols' names column '", trait_cols[anyDuplicated(trait_cols)],
         "' more than once.", call. = FALSE)
  }
  for (arg in c("factor_cols", "ordered_cols")) {
    unknown <- setdiff(get(arg), names(x))
    if (length(unknown)) {
      stop("'", arg, "' names not found in the columns: ",
           paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
  }

  out <- x[, trait_cols, drop = FALSE]
  rownames(out) <- species

  # Coerce to factor / ordered as requested
  for (nm in intersect(factor_cols %||% character(0), names(out))) {
    if (!is.factor(out[[nm]])) out[[nm]] <- factor(out[[nm]])      # (a factor keeps its levels)
  }
  for (nm in intersect(ordered_cols %||% character(0), names(out))) {
    out[[nm]] <- .as_ordered(out[[nm]])
  }

  out <- .apply_ordinal_levels(out, ordinal_levels)

  out
}


# An ordered factor from a column. Text is sorted by number when every value is
# a number (1, 2, 10, not 1, 10, 2); factors keep the order they have.
.as_ordered <- function(v) {
  if (is.character(v)) {
    lev <- unique(v[!is.na(v)])
    num <- suppressWarnings(as.numeric(lev))
    if (!anyNA(num)) return(factor(v, levels = lev[order(num, lev)], ordered = TRUE))
  }
  if (is.factor(v)) factor(v, levels = levels(v), ordered = TRUE) else factor(v, ordered = TRUE)
}


# A column without a name in the file, such as the row names that write.csv()
# saves, is called "X" as read.csv() does ("X.1", ... if that is taken).
.name_blank_columns <- function(nm) {
  blank <- which(is.na(nm) | !nzchar(nm))
  if (!length(blank)) return(nm)
  nm[blank] <- "X"
  o <- c(setdiff(seq_along(nm), blank), blank)      # given names stay as they are
  fixed <- make.unique(nm[o])[match(blank, o)]
  nm[blank] <- fixed
  nm
}


#' Internal: coerce declared ordinal columns to ordered factors
#'
#' Shared by read_traits(), preprocess_traits(), impute(), multi_impute(),
#' multi_impute_trees() and check_pigauto() so a declared level order means
#' the same thing on every entry point. Observed values absent from the
#' declared levels are an error, so a misspelling cannot silently become
#' missing.
#'
#' @keywords internal
#' @noRd
.apply_ordinal_levels <- function(traits, ordinal_levels) {
  if (is.null(ordinal_levels)) return(traits)
  if (!is.list(ordinal_levels) || is.null(names(ordinal_levels)) ||
      anyNA(names(ordinal_levels)) || any(!nzchar(names(ordinal_levels))) ||
      anyDuplicated(names(ordinal_levels))) {
    stop("'ordinal_levels' must be a uniquely named list.", call. = FALSE)
  }
  absent <- setdiff(names(ordinal_levels), names(traits))
  if (length(absent)) stop("Ordinal columns not found: ",
                           paste(absent, collapse = ", "), call. = FALSE)
  for (nm in names(ordinal_levels)) {
    lev <- ordinal_levels[[nm]]
    if (!is.character(lev) || length(lev) < 2L || anyNA(lev) ||
        any(!nzchar(lev)) || anyDuplicated(lev)) {
      stop("Levels for '", nm, "' must be unique, nonmissing strings (at least two).",
           call. = FALSE)
    }
    unknown <- setdiff(as.character(traits[[nm]][!is.na(traits[[nm]])]), lev)
    if (length(unknown)) stop("Values in '", nm, "' not included in ordinal_levels: ",
                              paste(ifelse(.is_blank_text(unknown), "(blank)", unknown),
                                    collapse = ", "), call. = FALSE)
    traits[[nm]] <- ordered(as.character(traits[[nm]]), levels = lev)
  }
  traits
}
