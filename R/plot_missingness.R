#' Plot observed missingness patterns
#'
#' Display missingness by trait, observation and phylogenetic tip order, or
#' count the rows in which two traits are both missing. Patterns can
#' suggest structure to investigate; they cannot establish whether data are
#' missing completely at random. Trait groups expanded into multiple latent
#' columns count as missing when all their columns are missing.
#'
#' Rows are those of your table, in its order. Tree tips without a row in your
#' table are left out, as in `print()`. With several rows per species, a row is
#' named by its row number in your table.
#'
#' @param x A preprocessed `pigauto_data` object.
#' @param type `"summary"`: a bar per trait, with the number of gaps above it.
#'   `"matrix"`: a grid of rows by traits. `"phylo"`: the same grid in the order
#'   of the tree. `"co_missing"`: for each pair of traits, the number of rows in
#'   which both are missing (on the diagonal, the gaps of one trait). Numbers
#'   are left out when there are too many traits to print them.
#' @param tree A `phylo` tree, required for `type = "phylo"`. Rows are
#'   ordered by its tip order; repeated observations appear together.
#' @return Invisibly, a logical observation-by-trait missingness matrix.
#' @seealso [check_pigauto()]; [impute()], the next step.
#' @examples
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30)])
#' d <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(d) <- tree$tip.label
#' d$Mass[1:3] <- NA
#' x <- preprocess_traits(d, tree)
#' plot_missingness(x, "summary")
#' plot_missingness(x, "phylo", tree)
#' @export
plot_missingness <- function(x, type = c("summary", "matrix", "phylo", "co_missing"), tree = NULL) {
  if (!inherits(x, "pigauto_data")) stop("'x' must be a pigauto_data object.")
  type <- match.arg(type)
  miss <- vapply(x$trait_map, function(tm) {
    rowSums(!is.na(x$X_scaled[, tm$latent_cols, drop = FALSE])) == 0L
  }, logical(nrow(x$X_scaled)))
  miss <- matrix(miss, nrow = nrow(x$X_scaled),
                 dimnames = list(rownames(x$X_scaled), vapply(x$trait_map, `[[`, character(1), "name")))
  species <- if (is.null(x$obs_to_species)) x$species_names else x$species_names[x$obs_to_species]
  # The data are held in tree order: back to the rows of the user's table.
  if (!is.null(x$input_row_order)) {
    rows <- order(x$input_row_order, na.last = NA)
    miss <- miss[rows, , drop = FALSE]
    species <- species[rows]
    if (isTRUE(x$multi_obs)) rownames(miss) <- x$input_row_order[rows]
  }
  types <- vapply(x$trait_map, `[[`, character(1), "type")
  # Horizontal labels on two lines if they fit under their columns, else rotated.
  labels <- paste0(colnames(miss), "\n(", types, ")")
  column_width <- graphics::par("fin")[1] * 0.8 / ncol(miss)
  flat <- max(graphics::strwidth(labels, units = "inches")) < 0.95 * column_width
  if (!flat) labels <- paste0(colnames(miss), " (", types, ")")
  label_axis <- function(side, at = seq_along(labels), tick = !flat) {
    turn <- if (side == 1) !flat else TRUE
    for (i in seq_along(labels)) {            # one at a time: each label has its own size
      graphics::axis(side, at[i], labels[i], las = if (turn) 2 else 1, tick = tick,
                     line = if (flat && side == 1) 0.5 else NA, cex.axis = label_cex[i])
    }
  }
  # Reserve room for rotated trait labels, and restore the caller's graphics state.
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  label_lines <- max(5, min(12, ceiling(max(graphics::strwidth(labels, units = "inches")) /
                                              graphics::par("cin")[2]) + 2))
  # A label too long for that room is drawn smaller, so that it is not cut off.
  label_cex <- if (flat) rep(1, length(labels)) else {
    pmin(1, 10 * graphics::par("cin")[2] / graphics::strwidth(labels, units = "inches"))
  }
  margins <- graphics::par("mar")
  margins[1] <- if (flat) max(margins[1], 4) else max(margins[1], label_lines)
  if (type == "co_missing") margins[2] <- max(margins[2], label_lines)
  if (type == "co_missing") label_cex <- rep(min(label_cex), length(label_cex))
  graphics::par(mar = margins)
  if (type == "summary") {
    bars <- as.vector(graphics::barplot(
      colMeans(miss), names.arg = rep("", ncol(miss)), las = if (flat) 1 else 2,
      ylim = c(0, 1), ylab = "Fraction missing", col = "#397a9b"))
    label_axis(1, bars, tick = FALSE)
    # The number of gaps, because a small fraction gives no visible bar.
    n_miss <- colSums(miss)
    if (max(graphics::strwidth(n_miss)) < min(diff(bars), 1)) {
      graphics::text(bars, colMeans(miss), n_miss, pos = 3, offset = 0.3, xpd = NA)
      graphics::mtext(paste("Number of gaps above each bar;", nrow(miss), "rows in all"),
                      side = 3, line = 1)
    }
  } else if (type == "co_missing") {
    joint <- crossprod(miss) / nrow(miss)
    graphics::image(seq_len(ncol(miss)), seq_len(ncol(miss)), joint,
                    zlim = c(0, max(joint, 1e-9)), col = grDevices::colorRampPalette(c("white", "#275d78"))(50),
                    axes = FALSE, xlab = "", ylab = "")
    label_axis(1)
    label_axis(2)
    # Counts, because a small fraction would round to 0.00. Many traits leave no room.
    n_joint <- crossprod(miss)
    if (max(graphics::strwidth(n_joint)) < 0.9 && graphics::strheight("0") < 0.9) {
      graphics::text(row(n_joint), col(n_joint), n_joint,
                     col = ifelse(joint > 0.5 * max(joint), "white", "black"))
    }
    graphics::title(paste("Rows with both traits missing, of", nrow(miss)), line = 2)
    graphics::mtext("On the diagonal: rows with that trait missing", side = 3, line = 0.6)
  } else {
    if (type == "phylo") {
      if (!inherits(tree, "phylo")) stop("'tree' must be a phylo object for phylo ordering.")
      if (anyNA(match(species, tree$tip.label))) stop("All data species must occur in 'tree'.")
      # tip.label order need not be traversal order after tree manipulation
      ordered_tree <- ape::reorder.phylo(tree, "cladewise")
      tips <- ordered_tree$edge[ordered_tree$edge[, 2] <= length(tree$tip.label), 2]
      miss <- miss[order(match(species, tree$tip.label[tips])), , drop = FALSE]
    }
    graphics::image(seq_len(ncol(miss)), seq_len(nrow(miss)), t(miss * 1),
                    zlim = c(0, 1), col = c("#eeeeee", "#397a9b"), axes = FALSE,
                    xlab = "", ylab = if (type == "phylo") "Observations in tree order" else "Observation")
    label_axis(1)
    # The key sits above the grid, so that it hides no cells.
    graphics::legend(x = mean(graphics::par("usr")[1:2]), y = graphics::par("usr")[4],
                     xjust = 0.5, yjust = 0, legend = c("Observed", "Missing"),
                     fill = c("#eeeeee", "#397a9b"), horiz = TRUE, bty = "n", xpd = NA)
  }
  invisible(miss)
}
