#' Compare fills with and without the neural network
#'
#' Hides some of the values you measured, fills them twice with [impute()], once without the network and once with `gnn = TRUE`,
#' and compares the two on the same hidden values. It repeats this several times and gives advice for each trait.
#'
#' Hide values in the way your own gaps arose. If all traits of whole species or whole groups of relatives are missing in your table, single
#' hidden values are easier to fill than your gaps are, so use `holdout = "species"` (scattered species) or `"clade"` (a whole genus or family).
#'
#' Those two hide **all** traits of the chosen species, but not the covariates. If only some traits have gaps, and the others are measured for the same species, they
#' can miss a real gain: the network cannot use a curve between two traits when both are hidden. Keep `holdout = "cell"` then. Or, if
#' the measured traits have no gaps at all, give them as `covariates` in place of traits, here and in [impute()]. In 200 tests with a strong curve between two simulated traits
#' and gaps in one of them, the network lowered the error by at least 5% in 194. `"clade"` and `"species"` found none of these, and `"cell"` found 193.
#'
#' The error of a number is the root mean square error in standard deviations of the trait (from all its measured values), on the scale that pigauto uses (the log scale
#' for traits it takes logs of). About 1 is no better than filling in the average. The error of a yes/no trait, a class or an
#' ordered trait is the share of wrong fills.
#'
#' A trait with fewer than 5 hidden values in a round is not scored in that round. Neither is a trait whose measured values are all the same.
#' A trait keeps its values in a round that would hide all of them.
#'
#' With several rows per species and a yes/no, class or ordered trait or a count with many zeros in the table, `gnn = TRUE` also changes the model that the
#' network stands on. `change` then includes that difference, and the printed result says so.
#'
#' The advice for a trait is
#' * `"use the network"` if its error is on average at least 5% lower with the network, and lower in at least 80% of the rounds;
#' * `"leave it off"` if its error is on average less than 2% lower, or higher;
#' * `"too close to call"` otherwise. More rounds (`times`) can help.
#'
#' Notes and warnings of the fits are not shown, because they would describe the values hidden here. Run [impute()] once to see those
#' about your own gaps.
#'
#' These limits are a rule of thumb, not a test. The rounds share most of their data, so their spread understates the uncertainty.
#' The network is turned on for all traits at once, but it gets a weight of its own for each, often 0.
#'
#' @param traits,tree,species_col as in [impute()].
#' @param holdout what to hide in each round: `"cell"` (default), single measured values of each trait; `"species"`, the values of all traits of some
#'   species; `"clade"`, the values of all traits of some groups of relatives. If only some of your traits have gaps, see Details before you use the last two.
#' @param share share of the measured values (or of the species) to hide in each round. Default 0.2.
#' @param times number of rounds, each with other hidden values. Default 5.
#' @param seed integer. Round `i` uses `seed + i - 1` for the hidden values and for both fits.
#' @param verbose logical. Print the round under way?
#' @param ... passed to [impute()] in both fits, for example `covariates`, `trait_types` or `gnn_fits`. Not `gnn`.
#' @param threads as in [impute()].
#' @return A data frame of class `pigauto_comparison` with one row per trait: `trait`, `type`, `hidden` (values hidden per round),
#'   `error_off`, `error_on`, `change` (in percent; negative is better with the network, and `Inf` means that only the fills with the network had errors), `lower_in` (share of the rounds in which the network had the lower error),
#'   `weight` (mean weight of the network) and `advice`. `attr(x, "rounds")` has the errors of each round.
#' @seealso [impute()], [cross_validate()], which hides every value once, and the page
#'   [The neural network](https://itchyshin.github.io/pigauto/articles/gnn-architecture.html).
#' @examples
#' \dontrun{
#' # growth peaks at a middle temperature
#' data(growth_sim, tree300)
#' traits <- data.frame(growth = growth_sim$growth, row.names = growth_sim$species)
#' compare_network(traits, tree300, covariates = growth_sim["temperature"])
#' }
#' @export
compare_network <- function(traits, tree, species_col = NULL, holdout = c("cell", "species", "clade"), share = 0.2, times = 5L,
                            seed = 1L, verbose = TRUE, ..., threads = NULL) {
  .local_threads(threads)
  holdout <- match.arg(holdout)
  args <- list(...)
  if ("gnn" %in% names(args)) stop("Leave out 'gnn': compare_network() fits with and without the network.", call. = FALSE)
  if (!is.null(args$multi_proportion_groups)) stop("compare_network() does not score compositions ('multi_proportion_groups').", call. = FALSE)
  if (!is.data.frame(traits)) stop("'traits' must be a data frame.", call. = FALSE)
  if (!inherits(tree, "phylo")) stop("'tree' must be a phylo object.", call. = FALSE)
  if (!is.numeric(share) || length(share) != 1L || is.na(share) || share <= 0 || share > 0.5) {
    stop("'share' must be one number above 0 and at most 0.5.", call. = FALSE)
  }
  if (!is.numeric(times) || length(times) != 1L || is.na(times) || times < 1 || times != round(times)) {
    stop("'times' must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed)) stop("'seed' must be one integer.", call. = FALSE)
  withr::local_preserve_seed()
  traits <- as.data.frame(traits)
  species <- if (is.null(species_col)) rownames(traits) else .as_species_names(traits[[species_col]])
  columns <- setdiff(names(traits), species_col)
  in_tree <- species %in% tree$tip.label
  if (verbose && !all(in_tree)) message(sum(!in_tree), " of ", length(in_tree), " rows have a species that is not in the tree. Their values are not hidden.")
  # (text becomes classes here, so that a rare class stays a class when its values are hidden)
  for (v in setdiff(columns, names(args$ordinal_levels))) if (is.character(traits[[v]])) traits[[v]] <- factor(traits[[v]])
  other_model <- FALSE
  rounds <- lapply(seq_len(times), function(i) {
    if (verbose) message("Round ", i, " of ", times, "...")
    round_seed <- as.integer(seed + i - 1)
    set.seed(round_seed)
    hidden <- .hide_known(traits[columns], species, tree, holdout, share)
    # (impute() needs at least one value of each trait)
    for (v in columns) if (length(hidden[[v]]) == sum(in_tree & !is.na(traits[[v]]))) hidden[[v]] <- integer(0)
    if (!any(lengths(hidden))) stop("Nothing was hidden: use a larger 'share', or a table with more measured values.", call. = FALSE)
    gaps <- traits
    for (v in columns) gaps[[v]][hidden[[v]]] <- NA
    # (what impute() says here is about the values hidden above, not about the user's gaps)
    fit <- function(gnn) suppressWarnings(suppressMessages(do.call(impute, c(
      list(gaps, tree, species_col = species_col, gnn = gnn, seed = round_seed, verbose = FALSE, threads = threads), args))))
    off <- fit(FALSE)
    on <- fit(TRUE)
    if (isTRUE(off$fit$baseline$by_row) && .cl_has(off$data)) other_model <<- TRUE
    map <- off$data$trait_map
    names(map) <- vapply(map, `[[`, "", "name")
    do.call(rbind, lapply(intersect(columns, names(map)), function(v) {
      h <- hidden[[v]]
      measured <- traits[[v]][in_tree & !is.na(traits[[v]])]
      # (a column with very few measured rows, or with one value only, says nothing about either fit)
      if (length(h) < 5L || length(unique(measured)) < 2L) return(NULL)
      error <- function(r) .fill_error(completed_data(r)[[v]][h], traits[[v]][h], map[[v]], measured)
      errors <- c(error(off), error(on))
      if (!all(is.finite(errors))) return(NULL)
      gate <- on$fit$r_cal_gnn[map[[v]]$latent_cols]
      data.frame(round = i, trait = v, type = map[[v]]$type, hidden = length(h), error_off = errors[1L], error_on = errors[2L],
                 weight = if (length(gate)) max(gate) else NA_real_)
    }))
  })
  rounds <- do.call(rbind, rounds)
  if (is.null(rounds)) stop("Nothing to compare: a trait needs at least 5 hidden values, and more than one value.", call. = FALSE)
  skipped <- setdiff(columns, rounds$trait)
  if (length(skipped)) message("Not compared, because fewer than 5 values could be hidden or all values are the same: ", paste(skipped, collapse = ", "), ".")
  out <- do.call(rbind, lapply(unique(rounds$trait), function(v) {
    x <- rounds[rounds$trait == v, ]
    off <- mean(x$error_off)
    on <- mean(x$error_on)
    change <- if (off == on) 0 else 100 * (on / off - 1)
    lower <- mean(x$error_on < x$error_off)
    data.frame(trait = v, type = x$type[1L], hidden = round(mean(x$hidden)), error_off = off, error_on = on, change = change,
               lower_in = lower, weight = mean(x$weight), advice = .network_advice(change, lower))
  }))
  attr(out, "rounds") <- rounds
  attr(out, "holdout") <- holdout
  attr(out, "other_model") <- other_model
  class(out) <- c("pigauto_comparison", "data.frame")
  out
}

.network_advice <- function(change, lower) {
  if (is.na(change)) return(NA_character_)
  if (change <= -5 && lower >= 0.8) "use the network" else if (change > -2) "leave it off" else "too close to call"
}

# Rows to hide, for each column.
.hide_known <- function(traits, species, tree, holdout, share) {
  if (holdout == "cell") {
    return(lapply(traits, function(x) {
      known <- which(!is.na(x) & species %in% tree$tip.label)
      known[sample.int(length(known), round(share * length(known)))]
    }))
  }
  present <- unique(species[rowSums(!is.na(traits)) > 0 & species %in% tree$tip.label])
  if (holdout == "species") {
    out <- sample(present, round(share * length(present)))
  } else {
    tree <- ape::keep.tip(tree, present)
    if (!ape::is.rooted(tree)) stop("holdout = \"clade\" needs a rooted tree.", call. = FALSE)
    n_tip <- length(tree$tip.label)
    clades <- .cv_clades(tree$edge, n_tip + 1L, n_tip, max_size = max(2L, floor(share * n_tip / 2)))
    clades <- clades[sample.int(length(clades))]
    before <- cumsum(c(0L, lengths(clades)))[seq_along(clades)]
    out <- tree$tip.label[unlist(clades[before < share * n_tip])]
  }
  rows <- species %in% out
  lapply(traits, function(x) which(rows & !is.na(x)))
}

# Error of the fills of one trait: standard deviations on pigauto's scale, or the share of wrong classes.
# `measured` holds all measured values of the trait, so that every round is divided by the same number.
.fill_error <- function(filled, truth, map, measured) {
  if (!is.numeric(truth)) return(mean(as.character(filled) != as.character(truth)))
  if (map$type %in% c("binary", "categorical", "ordinal")) return(mean(as.numeric(filled) != truth))
  # (pigauto decides on logs and counts from the values that are not hidden, so a hidden zero or negative value needs care)
  scale <- if (isTRUE(map$log_transform) && all(measured > 0)) log else if (map$type %in% c("count", "zi_count") && all(measured >= 0)) log1p else if (map$type == "proportion") {
    function(x) stats::qlogis(pmin(pmax(x, 0.001), 0.999))
  } else identity
  sqrt(mean((scale(as.numeric(filled)) - scale(truth))^2)) / stats::sd(scale(measured))
}

#' @export
print.pigauto_comparison <- function(x, digits = 2, ...) {
  rounds <- attr(x, "rounds")
  # (some columns or no rows of the result: an ordinary table)
  if (!nrow(x) || !all(c("trait", "hidden", "error_off", "error_on", "change", "weight", "advice") %in% names(x))) {
    print(as.data.frame(unclass(x)), digits = digits + 1L, row.names = FALSE)
    return(invisible(x))
  }
  what <- c(cell = "single values", species = "whole species", clade = "groups of relatives")[[attr(x, "holdout") %||% "cell"]]
  n <- if (is.null(rounds)) NA else length(unique(rounds$round))
  cat("Error of the fills without and with the network, on the same hidden values (", what, ", ", n, if (identical(n, 1L)) " round" else " rounds", ")\n\n", sep = "")
  print(data.frame(trait = x$trait, hidden = x$hidden, without = round(x$error_off, digits), with = round(x$error_on, digits),
                   change = ifelse(is.infinite(x$change), "worse", ifelse(round(x$change) == 0, "0%", sprintf("%+.0f%%", x$change))), weight = round(x$weight, digits), advice = x$advice, check.names = FALSE), row.names = FALSE)
  cat("\nErrors are in standard deviations for numbers, and the share of wrong fills for classes. Lower is better.\n")
  gain <- x$trait[x$advice %in% "use the network"]
  loss <- x$trait[x$change >= 2]
  cat(if (length(gain)) paste0("Turn the network on (gnn = TRUE) for: ", paste(gain, collapse = ", "), ".\n") else
    "The network did not clearly help any trait. Leave it off (gnn = FALSE, the default).\n")
  if (isTRUE(attr(x, "other_model"))) {
    cat("With several rows per species and a class trait or a count with many zeros, gnn = TRUE also changes the model under the network, so part of a change can come from that.\n",
        "Where the weight is 0, all of it does.\n", sep = "")
  }
  if (length(gain) && length(loss)) cat("It made the fills worse for: ", paste(loss, collapse = ", "), ".\n", sep = "")
  invisible(x)
}
