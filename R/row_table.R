# From the user's table to the model of R/row_model.R and back: species slopes,
# a group effect, and filled tables for repeated rows and covariates.

.rt_types <- c("continuous", "count", "proportion")

# The type of each latent column; the log count of a zero-heavy count is "size".
.rt_column_types <- function(data) {
  out <- character(ncol(data$X_scaled))
  for (tm in data$trait_map) {
    out[tm$latent_cols] <- tm$type
    if (tm$type == "zi_count") out[tm$latent_cols[2L]] <- "size"
  }
  out
}
.rt_column_names <- function(data) {
  out <- character(ncol(data$X_scaled))
  for (tm in data$trait_map) out[tm$latent_cols] <- tm$name
  out
}

# What the user asked for, checked. NULL when neither argument is used.
.rt_ask <- function(species_slopes, slope_x, row_group, covariates, gnn = FALSE, seed = NULL, x_given = FALSE,
                    trait_model = NULL) {
  if (x_given && is.null(species_slopes)) {
    warning("`slope_x` is not used, because `species_slopes` names no covariate.", call. = FALSE)
  }
  if (is.null(species_slopes) && is.null(row_group)) return(NULL)
  if (identical(trait_model, "older")) {
    stop("`species_slopes` and `row_group` need the joint model for all traits, but trait_model = \"older\" was chosen.",
         call. = FALSE)
  }
  one <- function(v, arg, what) {
    if (!is.character(v) || !length(v) || anyNA(v)) {
      stop("`", arg, "` must be the name of a column of `covariates`.", call. = FALSE)
    }
    if (length(v) > 1L) {
      stop("`", arg, "` names ", length(v), " columns (", paste(v, collapse = ", "), "). ", what, call. = FALSE)
    }
    if (!is.data.frame(covariates) && !is.matrix(covariates)) {
      stop("`", arg, " = \"", v, "\"` needs `covariates` with a column '", v, "'.", call. = FALSE)
    }
    if (!v %in% colnames(covariates)) {
      stop("`", arg, "`: `covariates` has no column '", v, "'.", call. = FALSE)
    }
  }
  if (!is.null(species_slopes)) {
    one(species_slopes, "species_slopes", "One covariate can have species slopes. The others keep one common slope.")
    x <- as.data.frame(covariates)[[species_slopes]]
    if (!is.numeric(x)) stop("`species_slopes`: covariate '", species_slopes, "' must be numeric.", call. = FALSE)
    if (anyNA(x)) {
      stop("`species_slopes`: covariate '", species_slopes, "' has ", sum(is.na(x)), " gaps. A covariate with species ",
           "slopes must be complete: leave out the rows without it.", call. = FALSE)
    }
  }
  if (!is.null(row_group)) {
    one(row_group, "row_group", "One group effect is supported.")
    g <- as.data.frame(covariates)[[row_group]]
    if (anyNA(g) || any(!nzchar(trimws(as.character(g))))) {
      stop("`row_group`: column '", row_group, "' has gaps (NA or blank text). Give every row a group.", call. = FALSE)
    }
    if (length(unique(g)) < 3L) {
      stop("`row_group`: column '", row_group, "' has fewer than 3 groups, too few for the variance among groups. ",
           "Leave it in `covariates` without `row_group`.", call. = FALSE)
    }
    if (identical(row_group, species_slopes)) {
      stop("`row_group` and `species_slopes` name the same column.", call. = FALSE)
    }
  }
  if (!isFALSE(gnn)) {
    stop("`species_slopes` and `row_group` need the joint model without the network: use gnn = FALSE.", call. = FALSE)
  }
  # (a name for the group column that no other covariate starts with)
  tmp <- ".row_group"; while (any(startsWith(as.character(colnames(covariates)), tmp))) tmp <- paste0(tmp, "_")
  list(slope = species_slopes, x = slope_x, group = row_group, group_name = tmp, seed = seed)
}

# The group column as a factor under a name of its own, so that it is aligned
# with the rows like every other covariate; .rt_mark() takes it out again.
.rt_covariates <- function(covariates, ask) {
  if (is.null(ask$group)) return(covariates)
  covariates <- as.data.frame(covariates)
  at <- match(ask$group, names(covariates))
  covariates[[at]] <- factor(as.character(covariates[[at]])); names(covariates)[at] <- ask$group_name
  covariates
}

.rt_mark <- function(data, ask, rows = FALSE) {
  if (is.null(ask) && !rows) return(data)
  type <- vapply(data$trait_map, `[[`, "", "type"); name <- vapply(data$trait_map, `[[`, "", "name")
  # (without slopes and groups, several rows per species take classes too)
  ok <- c(.rt_types, if (is.null(ask) && isTRUE(data$multi_obs)) .cl_types)
  if (length(bad <- which(!type %in% ok))) {
    stop("Species slopes and group effects work for numeric traits only. Leave out ",
         paste0(name[bad], " (", type[bad], ")", collapse = ", "), ", or leave out species_slopes / row_group.",
         call. = FALSE)
  }
  if (!identical(.pigauto_shift_opt("model"), "two_part")) {
    stop("`species_slopes` and `row_group` need the joint model for all traits, but the older model was chosen ",
         "(by `trait_model` or by a setting that only the older model has).", call. = FALSE)
  }
  spec <- ask %||% list()
  if (!is.null(ask$group)) {
    own <- startsWith(colnames(data$covariates), paste0(ask$group_name, "."))
    g <- data$covariates[, own, drop = FALSE]
    spec$groups <- sub(paste0(ask$group_name, "."), "", colnames(g), fixed = TRUE)
    if (ncol(g)) spec$grp <- max.col(g, ties.method = "first")
    if (length(unique(spec$grp)) < 3L) {
      stop("`row_group`: fewer than 3 groups of '", ask$group, "' are left after rows of species outside the tree were ",
           "dropped, too few for the variance among groups. Check the species names, or leave out `row_group`.", call. = FALSE)
    }
    keep <- which(!own)
    data$covariates <- if (length(keep)) data$covariates[, keep, drop = FALSE]
    for (v in c("cov_means", "cov_sds", "cov_names", "cov_block")) data[[v]] <- if (length(keep)) data[[v]][keep]
  }
  if (!is.null(ask$slope) && !ask$slope %in% colnames(data$covariates)) {
    stop("`species_slopes`: covariate '", ask$slope, "' has the same value in every row.", call. = FALSE)
  }
  data$row_spec <- spec
  data
}

# impute() and multi_impute() fill repeated rows from one model, that of R/row_model.R (and
# tables with one row per species from the one of R/joint_latent_baseline.R). `row_spec`
# marks a table for it; empty: no species slopes and no groups.
# (The network has fits of its own and keeps the model in .fit_baseline_latent().)
.rt_same <- function(data) {
  if (!is.null(data$row_spec) || !isTRUE(data$multi_obs)) return(data)
  if (identical(getOption("pigauto.row_model"), "means")) return(data)      # (option for study: the model for species means)
  type <- vapply(data$trait_map, `[[`, "", "type")
  if (all(type %in% c(.rt_types, "multi_proportion", .cl_types))) data$row_spec <- list()
  data
}

# Can the table show how slopes differ among species? For each trait, x must
# vary within 10 or more species, and the scatter of rows must be separable from
# the slopes: some species with three rows, or two rows at different distances.
.rt_can_slope <- function(Y, w, sp) {
  few <- informative <- integer(ncol(Y)); mixed <- logical(ncol(Y))
  for (k in seq_len(ncol(Y))) {
    r <- !is.na(Y[, k]); s <- factor(sp[r]); v <- w[r]
    v <- v - (rowsum(v, s) / tabulate(s))[as.integer(s), 1L]
    ss <- rowsum(v^2, s)[, 1L]; on <- ss > 1e-8; n <- tabulate(s)
    informative[k] <- sum(on)
    mixed[k] <- sum(pmax(n[on] - 2L, 0L)) < 5L && (sum(on) < 2L || max(ss[on]) < 1.5 * min(ss[on]))
  }
  list(n = informative, few = informative < 10L, mixed = mixed)
}

# The model data for .rm_fit(): rows, design and tree in one order.
.rt_data <- function(data, tree, splits = NULL, tell = FALSE) {
  spec <- data$row_spec; Y <- data$X_scaled; attr(Y, "row_labels") <- NULL
  if (!is.null(splits)) { Y[splits$val_idx] <- NA; Y[splits$test_idx] <- NA }
  spp <- data$species_names; sp <- if (isTRUE(data$multi_obs)) as.integer(data$obs_to_species) else seq_len(nrow(Y))
  if (length(tree$tip.label) > length(spp)) tree <- ape::keep.tip(tree, spp)
  tip <- match(spp, tree$tip.label)
  # (a star tree: the tree part and the rest among species have the same form, so the data cannot tell lambda)
  star <- all(tree$edge.length[tree$edge[, 2L] > length(tree$tip.label)] == 0)
  Cx <- data$covariates; X <- matrix(1, nrow(Y), 1L); z <- NULL; slope_col <- NULL; can <- NULL; spare <- 0L
  if (!is.null(Cx)) {
    # (the covariate of the slopes always stays)
    keep <- union(spec$slope, colnames(.own_covariates(data)$C)); Cx <- as.matrix(Cx)
    if (!is.null(colnames(Cx))) Cx <- Cx[, keep, drop = FALSE]
    first <- match(spec$slope, colnames(Cx)); Cx <- Cx[, c(first, setdiff(seq_len(ncol(Cx)), first)), drop = FALSE]
    n_i <- tabulate(sp, length(spp)); between <- (rowsum(Cx, factor(sp, seq_along(spp))) / pmax(n_i, 1))[sp, , drop = FALSE]
    within <- Cx - between; within[abs(within) < 1e-10] <- 0
    between <- sweep(between, 2L, colMeans(between))
    # (numeric columns that say the same as those before them are left out. The columns of a factor all
    # stay, as in the model for one row per species: with one left out, a level that no measured row has
    # would be filled from whichever level that is, so the fill would change with the names of the levels)
    level <- is.na((data$cov_means %||% numeric(ncol(data$covariates)))[match(colnames(Cx), colnames(data$covariates))])
    if (length(level) != ncol(Cx)) level <- logical(ncol(Cx))
    parts <- cbind(1, within[, seq_along(first), drop = FALSE], between,
                   within[, setdiff(seq_len(ncol(Cx)), seq_along(first)), drop = FALSE])
    colnames(parts) <- c("", if (length(first)) "slope", rep("", 2L * ncol(Cx) - length(first)))
    level <- c(FALSE, level[seq_along(first)], level, level[setdiff(seq_len(ncol(Cx)), seq_along(first))])
    some <- c(TRUE, colSums(parts[, -1L, drop = FALSE]^2) > 1e-12 * nrow(Y))
    parts <- parts[, some, drop = FALSE]; level <- level[some]
    q <- qr(parts[, !level, drop = FALSE])
    own <- which(!level)[q$pivot[seq_len(q$rank)]]
    # (a level that mirrors another column says nothing new: with two levels, one column as for 0/1)
    U <- sweep(parts, 2L, sqrt(colSums(parts^2)), "/")
    for (j in which(level)) if (all(abs(crossprod(U[, own, drop = FALSE], U[, j])) < 1 - 1e-10)) own <- c(own, j)
    X <- parts[, sort(own), drop = FALSE]
    if (any(level)) spare <- ncol(X) - qr(X)$rank
    if ("slope" %in% colnames(X)) slope_col <- match("slope", colnames(X))
    if (length(first)) {
      can <- .rt_can_slope(Y, if (is.null(slope_col)) numeric(nrow(Y)) else within[, 1L], sp)
      if (!is.null(splits) && any(can$few | can$mixed)) {
        all <- .rt_can_slope(data$X_scaled, if (is.null(slope_col)) numeric(nrow(Y)) else within[, 1L], sp)
        if (!any(all$few | all$mixed)) {
          warning("These scores are for one common slope on '", spec$slope, "', not for species slopes: with the check ",
                  "values hidden, too few species show how slopes differ.", call. = FALSE)
        }
      }
      if (!any(can$few | can$mixed)) z <- if (identical(spec$x, "raw")) Cx[, 1L] - mean(Cx[, 1L]) else within[, 1L]
    }
  }
  dimnames(X) <- NULL
  if (tell && length(spec$slope)) .rt_tell(can, spec, colnames(Y))
  if (tell && !is.null(spec$grp) && (n_g <- length(unique(spec$grp))) * ncol(Y) > 400L) {
    message("'", spec$group, "' has ", n_g, " groups. The time rises steeply with groups times traits (minutes for 300 groups and ",
            "2 traits, much longer for 1,000). Join small groups, or leave out `row_group`, if this takes too long.")
  }
  if (tell) .tell_many_covariates(ncol(X) - 1L - spare, Y)
  d <- .rm_data(Y, X, tip[sp], tree, z, spec$grp, spare)
  d$flat <- data$row_fixed; d$slope_col <- slope_col; d$sp_row <- sp; d$tip <- tip; d$informative <- can$n; d$star <- star
  # With one row in every species, the part of a species that does not follow the
  # tree and the rest of the row are one and the same: the first is left out.
  # Only further rows of a species part them. With fewer than 10 of a trait both
  # stay in, with a prior (`few`, see .rm_fit()), and the chains need not agree
  # on the split of that trait (`thin`).
  extra <- function(r) sum(r) - length(unique(sp[r]))
  more <- extra(rowSums(!is.na(Y)) > 0); each <- apply(!is.na(Y), 2L, extra)
  if (isTRUE(data$multi_obs)) {
    d$single <- FALSE; d$few <- d$thin <- unname(each < 10L)
  } else {
    d$single <- more < 10L; d$thin <- unname(!d$single & each < 10L)
  }
  few <- setdiff(which(d$thin), data$row_fixed)
  if (tell && more > 0L && (d$single || length(few))) {
    message("Few repeated rows", if (!d$single) paste0(" of ", paste0("'", colnames(Y)[few], "'", collapse = ", ")),
            ": with fewer than 10 rows beyond the first of each species, the difference between species that does not ",
            "follow the tree cannot be told from the scatter of rows.")
  }
  d
}

.rt_tell <- function(can, spec, traits) {
  if (any(can$few)) {
    message("Species slopes on '", spec$slope, "' are left out, and every species gets the common slope: '",
            spec$slope, "' varies within fewer than 10 species with measured rows of ",
            paste0("'", traits[can$few], "' (", can$n[can$few], ")", collapse = ", "), ".",
            if (!all(can$few | can$mixed)) " All traits share this choice. To keep slopes for the others, leave these traits out.")
  } else if (any(can$mixed)) {
    message("Species slopes on '", spec$slope, "' are left out, and every species gets the common slope: nearly every ",
            "species has two rows at the same distance, so differences in slope look the same as scatter of rows. ",
            "Traits: ", paste0("'", traits[can$mixed], "'", collapse = ", "), ".")
  } else if (min(can$n) < 50L) {
    message("Only ", min(can$n), " species show how a trait changes with '", spec$slope, "'. With fewer than 50, ",
            "the variance of the species slopes is rough.")
  }
}

# The best fit (f) and the mean and variance of every cell (q); with `chains` over draws (ch) of the variances.
.rt_fill <- function(data, d, chains) {
  f <- .rm_fit(d); q <- .rm_predict(d, f); ch <- NULL
  if (chains) {
    # The variances are estimates too: their spread over the draws goes into the SE.
    ch <- .rt_chains(data, d, f); P <- .rm_pick(ch, .rt_n_draws(d, ch))
    if (!ch$ok) {
      warning("The draws of the variances did not settle, so standard errors and intervals are less sure. ",
              "These data say too little about some variance; try fewer traits or covariates.", call. = FALSE)
    }
    each <- lapply(seq_len(nrow(P)), function(i) {
      m <- f$pr$mats(P[i, ]); .rm_predict(d, c(list(mats = m), .rm_pass(d, m, 1L)))[c("mu", "var", "fit")]
    })
    over <- function(v) Reduce(`+`, lapply(each, v)) / length(each)
    # The fill is the mean over the draws, as in multi_impute(), not the value at the best fit: with
    # variances that are poorly known (one value per species, a species without one) the two differ.
    # Draws that did not settle (multi_impute() then stops) are used for the standard errors only.
    mu <- if (ch$ok) over(function(e) e$mu) else q$mu
    q$var <- pmax(q$var, over(function(e) e$var + (e$mu - mu)^2))
    if (ch$ok) { q$mu <- mu; q$fit <- over(function(e) e$fit) }
  }
  f$star <- d$star
  list(f = f, q = q, ch = ch)
}

# The fit in the form of .fit_baseline_latent(). `chains`: also draw, for the
# interval of the common slope.
.rt_baseline <- function(data, tree, splits = NULL, chains = FALSE) {
  if (.cl_has(data)) return(.cl_baseline(data, tree, splits, draws = chains))
  seen <- data$X_scaled; if (!is.null(splits)) { seen[splits$val_idx] <- NA; seen[splits$test_idx] <- NA }
  thin <- colSums(!is.na(seen)) < 3L
  if (any(thin) && !is.null(splits)) {
    # Too few values of a trait are left without the check cells: they are
    # scored with the mean of the trait, the others with the model.
    p <- ncol(seen); nm <- colnames(seen); some <- NULL
    hide <- seen; for (k in which(thin)) hide[, k] <- NA
    if (!all(thin)) {
      part <- data; part$X_scaled <- hide[, !thin, drop = FALSE]; some <- .rt_baseline(part, tree)
    }
    out <- list(cols = seq_len(p), latent_cols = seq_len(p), covariates = !is.null(data$covariates))
    wide <- function(M, n, fill) { W <- matrix(fill, n, p, dimnames = list(NULL, nm)); if (!is.null(M)) W[, !thin] <- M; W }
    S <- length(data$species_names); n <- nrow(seen)
    out$mu <- wide(some$mu, S, 0)
    # (the mean of the values that are left: 0 is the mean with the check cells)
    for (k in which(thin)) if (any(!is.na(seen[, k]))) out$mu[, k] <- mean(seen[, k], na.rm = TRUE)
    out$se <- out$se_model <- wide(some$se, S, 1)
    rownames(out$mu) <- rownames(out$se) <- rownames(out$se_model) <- data$species_names
    if (isTRUE(data$multi_obs)) {
      out$row_shift <- unname(wide(some$row_shift, n, 0)); out$row_se <- out$row_se_model <- wide(some$row_se, n, 1)
    }
    out$lambda <- stats::setNames(rep(0, p), nm); if (!is.null(some)) out$lambda[!thin] <- some$lambda
    A <- B <- diag(0.5, p); dimnames(A) <- dimnames(B) <- list(nm, nm)
    if (!is.null(some)) { A[!thin, !thin] <- some$fit$Sigma_phy; B[!thin, !thin] <- some$fit$Sigma_res }
    out$fit <- list(Sigma_phy = A, Sigma_res = B, lambda = out$lambda, mean = stats::setNames(rep(0, p), nm), prior = NULL,
                    converged = TRUE, engine = list(L = matrix(0, 1L, p, dimnames = list(NULL, nm))))
    return(out)
  }
  .rt_enough(seen, data); fx <- .rt_fixed(seen, data)
  if (!is.null(fx)) { data$X_scaled <- fx$X; data$row_fixed <- fx$k }
  d <- .rt_data(data, tree, splits, tell = chains); r <- .rt_fill(data, d, chains); f <- r$f; q <- r$q; ch <- r$ch
  p <- ncol(d$Y); nm <- colnames(data$X_scaled); multi <- isTRUE(data$multi_obs); sp <- d$sp_row
  if (!is.null(fx)) {
    q$mu <- fx$spread(q$mu); q$var <- fx$spread(q$var); q$fit[, fx$k] <- q$mu[, fx$k]
    # a gap in a species with a measured value gets that value, as in multi_impute()
    known <- fx$spread(d$Y)
    for (k in fx$k) { r <- which(is.na(seen[, k]) & !is.na(known[, k])); q$mu[r, k] <- known[r, k]; q$var[r, k] <- 1e-8 }
  }
  S <- length(data$species_names)
  mean_sp <- function(M) { m <- rowsum(M, factor(sp, seq_len(S))) / pmax(tabulate(sp, S), 1); matrix(m, S) }
  mu <- if (multi) mean_sp(q$fit) else q$mu
  se <- if (multi) sqrt(vapply(seq_len(p), function(k) f$uv[k + nrow(f$u) * (k - 1L), d$tip], numeric(S))) else sqrt(q$var)
  se <- matrix(se, S)
  for (k in fx$k) se[, k] <- sqrt(q$var[match(seq_len(S), sp), k])
  # (for the parts of a composition: how the errors of its columns go together)
  par <- .rt_params(f, nm); D <- nrow(f$u); own <- as.vector(outer(seq_len(p), D * (seq_len(p) - 1L), `+`))
  W <- f$mats$W
  par$species_cov <- matrix(t(f$uv[own, d$tip, drop = FALSE]), S) + if (multi) 0 else rep(as.vector(W), each = S)
  dimnames(mu) <- dimnames(se) <- list(data$species_names, nm)
  row_se <- sqrt(q$var); colnames(row_se) <- nm
  list(mu = mu, se = se, se_model = se, cols = seq_len(p), lambda = par$lambda, fit = par, kind = rep("measured", p),
       meas = seq_len(p), within = if (multi) diag(W) else rep(0, p), row_W = if (multi) W,
       latent_cols = seq_len(p), row_shift = if (multi) unname(q$mu - mu[sp, , drop = FALSE]),
       row_se = if (multi) row_se, row_se_model = if (multi) row_se, covariates = !is.null(data$covariates),
       row_model = if (chains) .rt_summary(data, d, f, ch))
}

# (the worse of the two groups of values that the chains must agree on)
.rt_sampling <- function(ch) {
  c(list(chains = ch$chains, rhat = max(ch$rhat, ch$rest$rhat), ess = min(ch$ess, ch$rest$ess), ok = ch$ok),
    if (!is.null(ch$khat)) list(khat = ch$khat), if (!is.null(ch$way)) list(way = ch$way),
    if (!is.null(ch$from)) c(list(from = ch$from), if (!is.null(ch$moved)) list(moved = ch$moved)))
}

# Traits that (almost) never share a row: how they go together within a row
# cannot be seen, although the fills depend on it.
.rt_apart <- function(X) {
  both <- crossprod(!is.na(X)); at <- which(both < 10 & lower.tri(both), arr.ind = TRUE)
  if (!nrow(at)) return(NULL)
  paste0("Fewer than 10 rows have both ", paste0("'", colnames(X)[at[, 2L]], "' and '", colnames(X)[at[, 1L]], "'", collapse = ", or both "),
         ", so the data do not show how these go together within a row. If they were measured on the same individuals, ",
         "put them in one row; if not, fill them in separate runs. ")
}

.rt_enough <- function(X, data) {
  thin <- colSums(!is.na(X)) < 3L
  # (a zero-heavy count that is 0 in all measured rows has no sizes to model: its gaps are filled with 0)
  for (tm in data$trait_map) if (tm$type == "zi_count" && !any(X[, tm$latent_cols[1L]] > 0, na.rm = TRUE)) thin[tm$latent_cols[2L]] <- FALSE
  if (any(thin)) {
    stop("The model for several rows per species needs 3 or more measured values of every trait. Too few: ",
         paste(unique(.rt_column_names(data)[thin]), collapse = ", "), ". Leave these traits out.", call. = FALSE)
  }
}

# A trait with one value per species (the body mass of a species in a table with several rows
# of each) has no scatter of rows, and the model for rows has no best fit for one. Such a trait
# is one measurement per species: only the first measured row of a species is kept as data, and
# afterwards every row of the species gets the value of that row (`ref`; without a measured row,
# that of its first row). A count can be the same in a few rows by chance.
.rt_fixed <- function(X, data) {
  if (!isTRUE(data$multi_obs)) return(NULL)
  sp <- as.integer(data$obs_to_species); type <- .rt_column_types(data)
  # (a class can be the same by chance in far more species than a number)
  least <- ifelse(type %in% .cl_types, 20L, ifelse(type == "continuous", 1L, 5L))
  same <- vapply(seq_len(ncol(X)), function(k) {
    y <- X[, k]; r <- which(!is.na(y)); again <- length(unique(sp[r][duplicated(sp[r])]))
    again >= least[k] && all(abs(y[r] - y[r[match(sp[r], sp[r])]]) <= 1e-8 * max(stats::sd(y[r]), 1e-300, na.rm = TRUE))
  }, NA)
  # (the columns of an unordered trait go together)
  for (tm in data$trait_map) if (tm$type == "categorical") same[tm$latent_cols] <- all(same[tm$latent_cols])
  fixed <- which(same)
  if (!length(fixed)) return(NULL)
  ref <- matrix(match(sp, sp), nrow(X), length(fixed))
  for (h in seq_along(fixed)) {
    r <- which(!is.na(X[, fixed[h]])); first <- r[match(sp, sp[r])]
    ref[!is.na(first), h] <- first[!is.na(first)]; X[setdiff(r, first), fixed[h]] <- NA
  }
  if (length(data$row_spec$slope)) {
    stop("`species_slopes` needs traits that differ among the rows of a species. One value per species: ",
         paste(unique(.rt_column_names(data)[fixed]), collapse = ", "), ". Fill such a trait in a table without ",
         "`species_slopes`.", call. = FALSE)
  }
  list(X = X, k = fixed, spread = function(Y) { for (h in seq_along(fixed)) Y[, fixed[h]] <- Y[ref[, h], fixed[h]]; Y })
}

# (species in which both traits of a pair were measured)
.rt_pair_counts <- function(X, data) {
  if (isTRUE(data$multi_obs)) X <- ifelse(rowsum(+(!is.na(X)), as.integer(data$obs_to_species)) > 0, 1, NA)
  .mip_pair_counts(X)
}

# Draws of the covariances behind a standard error. 20 left about 4 % of noise in the SEs of a table of
# 64 rows; in a long table the covariances are known better and each draw takes longer.
.rt_n_draws <- function(d, ch) if (sum(d$use) > 5000L) 20L else if (identical(ch$way, "weighted")) 200L else 40L
.rt_chains <- function(data, d, f, need = 200L) {
  withr::local_seed(as.integer(data$row_spec$seed %||% 1L))
  # (without covariance draws to spare .rm_draws() makes 40)
  .rt_sampler()(d, f, need = need, keep = 20L)
}
# (option for study: "chains", the Markov chains of .rm_chains(), the default up to 0.14.0)
.rt_sampler <- function() if (identical(getOption("pigauto.row_sampler", "reml"), "chains")) function(d, f, need, keep) .rm_chains(d, f, need = need) else .rm_draws

# Covariances of the species values, named as in the model for one row per species.
.rt_params <- function(f, nm) {
  K <- length(nm); i <- seq_len(K); cut <- function(M) { M <- M[i, i, drop = FALSE]; dimnames(M) <- list(nm, nm); M }
  A <- cut(f$mats$SP); B <- cut(f$mats$SS)
  if (all(B == 0)) B <- cut(f$mats$W)
  list(Sigma_phy = A, Sigma_res = B, lambda = stats::setNames(if (isTRUE(f$star)) rep(NA_real_, K) else diag(A) / pmax(diag(A) + diag(B), 1e-12), nm),
       mean = stats::setNames(f$b[(i - 1L) * (length(f$b) - K * f$n_group) / K + 1L], nm), prior = NULL,
       converged = f$converged, engine = list(L = matrix(0, 1L, K, dimnames = list(NULL, nm))))
}

# Slopes and variances in the units of the data (log scale for a trait on the log scale).
.rt_summary <- function(data, d, f, ch) {
  spec <- data$row_spec; K <- d$K; p <- ncol(d$X); i <- seq_len(K); tm <- data$trait_map
  name <- vapply(tm, `[[`, "", "name"); unit <- vapply(tm, function(t) t$sd %||% 1, 0)
  logged <- vapply(tm, function(t) isTRUE(t$log_transform) || t$type %in% c("count", "proportion"), NA)
  out <- list(slope = spec$slope, slope_x = spec$x, group = spec$group, species_slopes = d$slopes,
              sampling = .rt_sampling(ch), transformed = name[logged])
  if (!is.null(d$slope_col)) {
    by <- unit / data$cov_sds[[spec$slope]]; at <- (i - 1L) * p + d$slope_col
    ci <- apply(ch$slope, 2L, stats::quantile, c(0.025, 0.975), names = FALSE)
    if (!isTRUE(ch$ok)) ci[] <- NA
    out$slopes <- data.frame(trait = name, slope = if (isTRUE(ch$ok)) colMeans(ch$slope) * by else f$b[at] * by,
                             lower = ci[1L, ] * by, upper = ci[2L, ] * by)
    if (d$slopes) {
      v <- function(M) diag(M)[K + i]; tot <- f$mats$SP + f$mats$SS
      out$slopes$variance <- v(tot) * by^2
      out$slopes$variance_tree <- v(f$mats$SP) * by^2; out$slopes$variance_other <- v(f$mats$SS) * by^2
      out$slopes$cor_level <- vapply(i, function(k) tot[k, K + k] / sqrt(max(tot[k, k] * tot[K + k, K + k], 1e-24)), 0)
      out$slopes$species <- d$informative
      m <- length(f$b); q <- m + 1L; D <- 2L * K
      own <- function(f, k) {
        A <- array(f$u, c(D, q, d$S)); g <- -t(matrix(A[K + k, seq_len(m), d$tip], m)); g[, at[k]] <- g[, at[k]] + 1
        cbind(A[K + k, q, d$tip] + drop(g %*% f$b), f$uv[K + k + D * (K + k - 1L), d$tip] + rowSums((g %*% f$Vb) * g))
      }
      # (as for the fills: the spread over draws of the variances goes into the SE)
      P <- .rm_pick(ch, .rt_n_draws(d, ch)); draws <- lapply(seq_len(nrow(P)), function(j) .rm_pass(d, f$pr$mats(P[j, ]), 1L))
      out$by_species <- do.call(rbind, lapply(i, function(k) {
        b <- own(f, k); V <- Reduce(`+`, lapply(draws, function(e) { e <- own(e, k); e[, 2L] + (e[, 1L] - b[, 1L])^2 })) / length(draws)
        data.frame(row.names = NULL, species = data$species_names, trait = name[k],
                   slope = by[k] * b[, 1L], se = by[k] * sqrt(pmax(b[, 2L], V)))
      }))
    }
  }
  if (d$G) out$groups <- data.frame(trait = name, variance = diag(f$mats$SG) * unit^2, groups = length(unique(d$grp[d$use])))
  out
}

.rt_lines <- function(x) {
  if (is.null(x)) return(NULL)
  n <- function(v) formatC(v, digits = 3, format = "g"); s <- x$slopes
  c(if (!is.null(s)) c(
      paste0("  Slope on '", x$slope, "' within species",
             if (length(on <- intersect(s$trait, x$transformed))) paste0(" (transformed scale: ", paste(on, collapse = ", "), ")"), ":\n"),
      paste0("    ", s$trait, ": ", n(s$slope), ifelse(is.na(s$lower), " (no interval: the draws did not settle)",
             paste0(" (95% interval ", n(s$lower), " to ", n(s$upper), ")")), "\n"),
      if (x$species_slopes) c("  Species slopes: variance (part that follows the tree, other part), correlation with the level\n",
        paste0("    ", s$trait, ": ", n(s$variance), " (", n(s$variance_tree), ", ", n(s$variance_other), "), ",
               sprintf("%.2f", s$cor_level), "; ", s$species, " species show it\n")) else
        if (!is.null(x$slope)) "  Species slopes: left out, too little data; every species has the common slope\n"),
    if (!is.null(x$groups)) c(paste0("  Variance among groups ('", x$group, "', ", x$groups$groups[1L], " groups):\n"),
      paste0("    ", x$groups$trait, ": ", n(x$groups$variance), "\n")))
}

# Filled tables for repeated rows and covariates: `m` draws of every gap.
.multi_impute_rows <- function(traits, tree, m, species_col, trait_types, log_transform, covariates, ask,
                               seed = NULL, ignored_args = character(0), multi_proportion_groups = NULL, verbose = FALSE) {
  if (!is.null(seed)) { withr::local_preserve_seed(); set.seed(seed) }
  .hold_model("two_part")
  t0 <- proc.time()[[3L]]
  data <- preprocess_traits(traits, tree, species_col = species_col, trait_types = trait_types,
                            log_transform = log_transform, covariates = .rt_covariates(covariates, ask),
                            multi_proportion_groups = multi_proportion_groups)
  .mip_check_branches(tree)
  cm <- .composition_in(data)          # a composition is K - 1 measured columns (R/composition.R)
  if (!is.null(multi_proportion_groups) && !is.null(ask)) {
    stop("`species_slopes` and `row_group` do not take compositions. Leave these columns out.", call. = FALSE)
  }
  whole <- data
  if (!is.null(cm)) data <- cm$data
  data <- .rt_mark(data, ask, rows = TRUE); X <- data$X_scaled; attr(X, "row_labels") <- NULL
  if (!.any_gap(data)) {
    .stop_no_gaps()
  }
  if (length(ignored_args)) {
    message("The datasets are drawn from the joint model for all traits, which does not use: ",
            paste(ignored_args, collapse = ", "), ".")
  }
  .rt_enough(X, data); fx <- .rt_fixed(X, data)
  if (!is.null(fx)) {
    data$X_scaled <- fx$X; data$row_fixed <- fx$k
    message("One value per species: ", paste0("'", unique(.rt_column_names(data)[fx$k]), "'", collapse = ", "),
            ". In each dataset all rows of a species get the same value of such a trait.")
  }
  cls <- .cl_has(data)                # classes: the same model, with latent values (R/row_classes.R)
  d <- if (cls) .cl_data(data, tree, tell = TRUE) else .rt_data(data, tree, tell = TRUE)
  need <- max(200L, m)
  .local_steps(verbose)
  .say_step("Step 1 of 2: fitting the joint model for all rows and drawing its variances and covariances (the longest step).", verbose)
  drawn <- cls && length(d$cells)     # (class traits with one value only leave nothing to draw)
  if (drawn) { run <- .cl_run(d, m); f <- run$f; ch <- run$ch } else { f <- .rm_fit(d); ch <- .rt_sampler()(d, f, need = need, keep = m) }
  if (!isTRUE(ch$ok)) {
    stop("multi_impute(): the draws did not settle", if (!drawn && !is.null(ch$ess)) sprintf(
           " (R-hat %.3f, worth %.0f independent draws)", max(ch$rhat, ch$rest$rhat), min(ch$ess, ch$rest$ess)),
         ", so no completed data sets were made. ", .rt_apart(X), "These data say too little about some variance. Try fewer traits or covariates",
         if (d$slopes) ", or leave out `species_slopes`", ".", call. = FALSE)
  }
  if (length(apart <- .rt_apart(X))) {
    warning(apart, "In these data sets that part comes from the prior.", call. = FALSE)
  }
  if (!isTRUE(f$converged)) {
    warning("The best fit of the variances did not fully converge. The completed data sets come from draws that settled and can be pooled, but the ",
            "variances and species slopes in `$posterior$row_model` are less sure.", call. = FALSE)
  }
  P <- if (!drawn) .rm_pick(ch, m)
  out_X <- whole$X_scaled; attr(out_X, "row_labels") <- NULL
  kept <- .joint_keep(out_X, whole, traits, species_col, m)
  .say_step(paste0("Step 2 of 2: filling ", m, " completed data sets."), verbose)
  tick <- .progress_bar(m, "Data sets", verbose, wait = 5)
  add <- function(Y) {
    if (!is.null(fx)) Y <- fx$spread(Y)
    dimnames(Y) <- dimnames(X)
    if (!is.null(cm)) {
      Z <- .composition_back(Y, cm); Z[!is.na(out_X)] <- out_X[!is.na(out_X)]; Y <- Z
      dimnames(Y) <- dimnames(out_X)
    }
    kept$add(Y); tick(kept$done)
  }
  back <- if (cls) .cl_back(data, d) else identity
  if (drawn) .cl_tables(data, d, f, ch$v, add) else for (i in seq_len(m)) add(back(.rm_complete(d, P[i, ], f$pr)))
  .table_notes(traits, whole, kept$datasets)
  f$star <- d$star
  fit <- if (cls) .cl_fitted(.cl_wide(d, f, colnames(X)), d$m) else .rt_params(f, colnames(X))
  posterior <- list(converged = isTRUE(f$converged), sampling = .rt_sampling(ch),
                    params = .composition_params(.latent_params(fit, colnames(X), c("lambda", "mean")), fit, cm),
                    pair_counts = .rt_pair_counts(if (cls) .step_columns(X, data$trait_map)[, d$m, drop = FALSE] else X, data),
                    row_model = .rt_summary(data, d, f, ch))
  .joint_mi_object(kept, out_X, whole, traits, tree, species_col, posterior, t0)
}

# Many covariate columns for the values measured: the result is little more than a guess.
.tell_many_covariates <- function(p, Y) {
  n <- min(colSums(!is.na(Y)))
  if (p > n / 2) {
    warning("There are ", p, " covariate columns, but only ", n, " measured values of one trait. Fills can then be poor and ",
            "their intervals wide. Use fewer covariates (each level of a factor is a column",
            "; with several rows per species, a covariate that varies within species takes two).", call. = FALSE)
  }
  invisible()
}
