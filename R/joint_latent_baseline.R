# Baseline from ONE latent multivariate normal for all trait types, with a
# tree part and a non-tree part (.joint_pmm_tree()). Each trait has its own
# tree signal. How each type enters:
#
#   continuous, count, proportion   latent value = the (transformed, z-scored)
#                                   measurement
#   yes/no                          threshold column, cut point 0, free mean
#   ordered classes                 threshold column, cut points from the class
#                                   frequencies (ordinal_thresholds()), free mean
#   K unordered classes             K - 1 threshold columns (Hadfield & Nakagawa
#                                   2010), here as nested steps: the commonest
#                                   class or not; if not, the second or not; ...
#                                   (hidden in species of an earlier class); see
#                                   .class_steps(). They are correlated with each
#                                   other and with every other trait
#   zero-heavy count                yes/no column for "not zero" and a measured
#                                   column for the size (hidden when zero)
#   composition of K parts          K - 1 measured columns: orthonormal
#                                   log-ratios (R/composition.R)
#
# Covariates (always fully measured): a numeric covariate is a further
# measured column of the same normal, with its own tree and non-tree
# covariance with every trait; the columns of a factor and covariates with
# two values go into the mean of every trait, and so do all covariates when
# there are many for the number of species (see .latent_covariates()). With
# several rows per species a covariate is split in its species mean (handled
# as above) and the deviation of a row from that mean;
# the slope on the deviation is the pooled within-species slope of each
# measured trait, and it moves the fill of a row (`row_shift`).
#
# The latent scale of a threshold column is fixed by total variance 1.
# Returns NULL when nothing can be fitted; otherwise mu and se for the latent
# columns it covers (`cols`), in the conventions of fit_baseline().
# for_draws: only the fit is wanted, for .joint_pmm_tree_draws(). What makes the
# standard errors honest (the part from estimating the covariances, the wider SEs of
# .latent_spread(), the gate of a zero-heavy count) is then left out, and `se` is not
# to be used. The fit itself is the same.
.fit_baseline_latent <- function(data, tree, splits = NULL, fits = 0L,
                                 covariances = NULL, for_draws = FALSE) {
  if (!isTRUE(data$composition) && !is.null(cm <- .composition_in(data, splits))) {
    return(.composition_latent(cm, tree, fits, covariances, for_draws))
  }
  if (length(data$row_spec)) return(.rt_baseline(data, tree, splits, chains = fits == 0L))
  if (!is.null(data$row_spec)) {
    out <- tryCatch(.rt_baseline(data, tree, splits, chains = fits == 0L), error = function(e) {
      if (fits == 0L) warning("The model for several rows per species could not be fitted to these data, so a simpler version of it ",
                              "was fitted to the species means. Rows of one species then differ only through their covariates and the other traits measured in them. ",
                              "Fewer traits, or merged rare classes, usually help. (Reason: ", conditionMessage(e), ")", call. = FALSE)
      NULL
    })
    if (!is.null(out)) return(out)
  }
  multi <- isTRUE(data$multi_obs)
  if (multi) {
    # Several rows per species: the model is for the species value; a row is
    # the species value plus within-species noise (see .latent_rows()).
    X <- data$X_scaled
    if (!is.null(splits)) { X[splits$val_idx] <- NA; X[splits$test_idx] <- NA }
    sp <- as.integer(data$obs_to_species)
    spp <- data$species_names
  } else {
    agg <- aggregate_to_species(data, splits = splits)
    X <- agg$X_species
    spp <- data$species_names %||% rownames(X)
    sp <- seq_len(nrow(X))
  }
  if (is.null(spp) || !all(spp %in% tree$tip.label)) return(NULL)
  if (length(tree$tip.label) > length(spp)) tree <- ape::keep.tip(tree, spp)
  n <- length(spp)
  if (!multi) rownames(X) <- spp

  col <- integer(0); kind <- character(0); cuts <- list(); owner <- list(); steps <- list()
  counts <- list(); within <- numeric(0)
  L <- noise <- matrix(NA_real_, n, 0L)
  add <- function(j, values, kd, ct, tm, cnt = NULL, vw = 0, nz = NULL) {
    col <<- c(col, j); kind <<- c(kind, kd); cuts[length(cuts) + 1L] <<- list(ct)
    owner[[length(owner) + 1L]] <<- tm
    counts[length(counts) + 1L] <<- list(cnt); within <<- c(within, vw)
    L <<- cbind(L, values); noise <<- cbind(noise, if (is.null(nz)) rep(0, n) else nz)
  }
  cv <- .latent_covariates(data, sp, n)
  row_shift <- NULL
  row_val <- list()             # rows of the measured columns (covariate slope taken out)
  row_var <- if (multi) matrix(NA_real_, nrow(X), ncol(X))
  row_df <- numeric(0)
  slope_map <- list()
  measured <- function(j, tm) {
    r <- .latent_rows(X[, j], sp, n, dev = cv$dev)
    v <- r$mean
    # (with rows that differ, species with equal means are data like any other)
    if (sum(!is.na(v)) >= 3L && (isTRUE(stats::sd(v, na.rm = TRUE) > 0) || isTRUE(r$within > 0))) {
      add(j, v, "measured", NULL, tm, vw = r$within, nz = r$noise)
      if (multi && (r$within > 0 || r$explained)) row_var[, j] <<- ifelse(is.na(r$slope_var), NA, 0)
      slope_map[length(col)] <<- list(r$slope_map)
      row_df[length(col)] <<- r$df
      xr <- X[, j]
      if (!is.null(r$slope)) {
        if (is.null(row_shift)) row_shift <<- matrix(0, nrow(X), ncol(X))
        row_shift[, j] <<- drop(cv$dev %*% r$slope)
        xr <- xr - row_shift[, j]
      }
      row_val[[length(col)]] <<- xr
    }
  }
  # A class that never differs between the rows of a species is fitted as
  # one row per species. That is the limit the model with row noise goes to
  # (the more the species values vary, the better it fits), without a finite
  # maximum. It makes the other rows of a species certain, so it takes
  # enough species with two or more rows. One answer for all columns of a trait.
  one_value <- function(cls) {
    ok <- !is.na(cls)
    tab <- table(sp[ok], cls[ok])
    all(rowSums(tab > 0) <= 1) && sum(rowSums(tab) > 1) >= 20L
  }
  # Threshold column from the class (1..C) of every row.
  classes <- function(j, cls, C, kd, ct, tm, fixed = one_value(cls)) {
    ok <- !is.na(cls)
    cnt <- matrix(0, n, C)
    tab <- table(factor(sp[ok], seq_len(n)), factor(cls[ok], seq_len(C)))
    cnt[] <- tab
    if (sum(rowSums(cnt) > 0) < 3L || sum(colSums(cnt) > 0) < 2L) return(invisible())
    has <- ifelse(rowSums(cnt) > 0, max.col(cnt, ties.method = "first"), NA_integer_)
    if (!multi || fixed) return(add(j, has, kd, ct, tm))
    # Rows of one species can differ, so a row is the species value plus
    # noise of variance 1 and the variance of the species value is fitted.
    add(j, has, kd, ct, tm, cnt = cnt, vw = 1)
  }
  # Traits enter by name, and classes by label, so that the search (and the
  # last digits of its result) is the same for any order of columns or levels.
  by_label <- function(x) order(x, method = "radix")
  tm_names <- vapply(data$trait_map, function(tm) as.character(tm$name), character(1))
  for (tm in data$trait_map[by_label(tm_names)]) {
    lc <- tm$latent_cols
    if (tm$type %in% c("continuous", "count", "proportion")) {
      measured(lc, tm)
    } else if (tm$type == "binary") {
      if (all(X[, lc] %in% c(0, 1, NA))) classes(lc, X[, lc] + 1L, 2L, "binary", 0, tm)
    } else if (tm$type == "ordinal") {
      k <- ordinal_class(X[, lc], tm)
      if (any(k$lower != k$upper, na.rm = TRUE)) next
      ct <- ordinal_thresholds(X[, lc], tm)
      if (is.null(ct)) next
      ct <- pmin(pmax(ct, -8), 8)
      ct <- cummax(ct) + 1e-6 * seq_along(ct)       # strictly increasing
      classes(lc, k$lower, length(tm$levels), "ordinal", ct, tm)
    } else if (tm$type == "categorical") {
      if (!all(X[, lc] %in% c(0, 1, NA))) next
      st <- .class_steps(X[, lc, drop = FALSE], tm$levels); steps[[tm$name]] <- st
      fixed <- one_value(st$class)
      for (i in seq_len(ncol(st$step))) classes(lc[st$order[i]], st$step[, i] + 1L, 2L, "class", 0, tm, fixed)
    } else if (tm$type == "zi_count") {
      if (all(X[, lc[1]] %in% c(0, 1, NA))) {
        classes(lc[1], X[, lc[1]] + 1L, 2L, "binary", 0, tm)
      }
      measured(lc[2], tm)
    }
  }
  if (!length(col)) return(NULL)
  # Several rows per species: traits measured in the same row share what is
  # particular to that row (the individual, the day). The covariance of the
  # traits within a row is taken from rows around their species means, and
  # each species then enters with one message: the sum over its rows, gaps
  # and all (see .latent_row_messages()).
  rows <- NULL
  meas <- which(kind == "measured")
  if (multi && length(meas) >= 2L) {
    rows <- .latent_row_messages(do.call(cbind, row_val[meas]), sp, n, within[meas],
                                 row_df[meas], if (!is.null(row_shift)) cv$dev)
    if (!is.null(rows)) {
      L[, meas] <- rows$mean; noise[, meas] <- rows$var; within[meas] <- diag(rows$W)
    }
  }
  cv <- .latent_covariates(data, sp, n, K = length(col))
  nm_l <- colnames(X)[col]
  for (h in seq_len(NCOL(cv$columns))) {
    add(NA_integer_, cv$columns[, h], "cov", NULL, NULL)
    nm_l <- c(nm_l, paste0("cov:", colnames(cv$columns)[h]))
  }
  design <- cv$design
  if (!is.null(design)) rownames(design) <- spp
  # Two columns can have the same name: the zero part of a count `z` is
  # called z_gate, and so may be another trait.
  dimnames(L) <- list(spp, make.unique(nm_l))
  # The columns of one composition are tied to each other by construction, so
  # their pairs stay out of the prior of the correlations. (The steps of an
  # unordered trait are not: each is a yes/no trait like any other.)
  grp <- rep(NA_integer_, length(kind))
  for (i in which(kind == "measured")) {
    if (!is.null(owner[[i]]$composition)) grp[i] <- -owner[[i]]$composition
  }
  # (one fit and the draws take about as long as the two fits of impute())
  if (fits > 0L || for_draws) .say_slow(n, ncol(L), all(kind %in% c("measured", "cov")), if (!for_draws) fits else if (all(kind %in% c("measured", "cov"))) 2L else
    if (identical(getOption("pigauto.class_draws"), "normal")) 3L else 12L)   # (the draws cost as much as so many fits)
  trait <- colnames(L)
  own <- which(kind != "cov")
  own_name <- setdiff(own, which(kind == "class"))          # (a step of an unordered trait stands for itself)
  trait[own_name] <- vapply(owner[own_name], function(tm) tm$name, "")
  # (the covariances of one species between columns: for zero-inflated counts
  # and compositions)
  any_zi <- !for_draws && (isTRUE(data$composition) ||
    any(vapply(owner[own], function(tm) tm$type == "zi_count", NA)) || anyDuplicated(vapply(owner[kind == "class"], function(tm) tm$name, "")) > 0L)
  # `covariances`: Sigma_phy and Sigma_res of an earlier fit of these columns,
  # given for the folds of the network. With threshold traits a new search in
  # each fold takes most of the time of a call, so they are used as they are.
  # They were fitted with the fold, which makes its errors a little small
  # (coverage 0 to 1 point lower). Measured traits alone are fitted anew.
  start <- NULL; iter_max <- 500L
  # (not where the steps of an unordered trait stand for other classes than in that fit: another order, or a class
  # that no species of this fold has)
  same_steps <- identical(lapply(steps, `[[`, "order"), covariances$step_order %||% lapply(steps, `[[`, "order"))
  if (same_steps && setequal(colnames(L), colnames(covariances$Sigma_phy)) &&
      !all(vapply(cuts, is.null, TRUE))) {
    start <- lapply(covariances[c("Sigma_phy", "Sigma_res")], function(S) S[colnames(L), colnames(L), drop = FALSE])
    iter_max <- 0L
  }
  fit <- tryCatch(
    if (multi) {
      .joint_pmm_tree(L, tree, cuts = cuts, start = start, iter_max = iter_max, obs_noise = noise,
                      counts = counts, within = within, design = design,
                      design_scale = cv$design_scale, prior_group = grp, trait = trait,
                      need_cov = any_zi,
                      obs_cov = if (!is.null(rows)) {
                        K <- ncol(L); oc <- matrix(0, n, K * K)
                        at <- as.vector(outer(meas, meas, function(i, j) i + K * (j - 1L)))
                        oc[, at] <- rows$cov
                        oc
                      })
    } else .joint_pmm_tree(L, tree, cuts = cuts, start = start, iter_max = iter_max, design = design,
                           design_scale = cv$design_scale,
                           prior_group = grp, trait = trait, need_cov = any_zi, par_var = !for_draws),
    error = function(e) NULL)
  if (is.null(fit)) return(NULL)

  p <- ncol(X)
  spread <- if (for_draws) matrix(1, n, length(kind)) else .latent_spread(fit, kind == "measured", if (!is.null(rows)) {
    list(V = do.call(cbind, row_val[meas]), sp = sp, W = rows$W, at = meas)
  })
  mu <- se <- se_model <- matrix(NA_real_, n, p, dimnames = list(spp, colnames(X)))
  class_shift <- NULL
  done <- logical(p)
  # Probabilities stay inside (0, 1) for the logit and log scales, without
  # the 1% floor of the older routes, which gave rare classes too much.
  clip <- function(q) pmin(pmax(q, 1e-4), 1 - 1e-4)
  # The size of a zero-inflated count is wanted for a count that is not zero,
  # so the latent size is conditioned on a latent gate above 0 (both normal):
  # what that adds to the mean, and takes from the variance.
  # A gate that is measured and has no spread between rows is in the fit already.
  zi_mean <- zi_var <- matrix(0, n, length(kind)); zi <- list()
  for (i in which(kind == "measured")) {
    if (owner[[i]]$type != "zi_count" || is.null(fit$species_cov)) next
    g <- match(owner[[i]]$latent_cols[1L], col)
    if (is.na(g)) next
    v <- fit$var[, g] + within[g]; a <- fit$mu[, g] / sqrt(v)
    m <- exp(stats::dnorm(a, log = TRUE) - stats::pnorm(a, log.p = TRUE))
    use <- v > 0 & (is.na(L[, g]) | within[g] > 0)
    z <- list(g = g, cov = fit$species_cov[, i + length(kind) * (g - 1L)],
              mean = ifelse(use, m / sqrt(v), 0), var = ifelse(use, m * (m + a) / v, 0))
    zi_mean[, i] <- z$cov * z$mean; zi_var[, i] <- z$cov^2 * z$var
    zi[[as.character(i)]] <- z
  }
  for (i in which(kind != "cov")) {
    j <- col[i]; nm <- colnames(L)[i]
    if (kind[i] == "measured") {
      # With several rows per species: the species value, and the spread
      # of a further row around it. `spread` widens the SE of a gap where
      # the model errs more than it says.
      mu[, j] <- fit$mu[, i] + zi_mean[, i]
      se[, j] <- sqrt(pmax(fit$var[, i] * spread[, i]^2 + within[i] - zi_var[, i], 0))
      se_model[, j] <- sqrt(pmax(fit$var[, i] + within[i] - zi_var[, i], 0))
    } else if (kind[i] == "binary") {
      mu[, j] <- stats::qlogis(clip(fit$prob[[nm]][, 2L])); se[, j] <- 0
    } else if (kind[i] == "ordinal") {
      tm <- owner[[i]]
      # The latent fill is the expected class number, which has the smaller
      # error. The filled class is the median one: a lower and a higher class
      # are each at most as likely as not, which puts it on average the
      # fewest classes from the truth (the most likely class can be an outer
      # one). `class_shift` takes predict() from the one to the other.
      P <- fit$prob[[nm]]
      cls <- 1 + rowSums(t(apply(P, 1L, cumsum))[, -ncol(P), drop = FALSE] < 0.5 - 1e-9)
      ev <- drop(P %*% seq_len(ncol(P)))
      mu[, j] <- (ev - 1 - tm$mean) / tm$sd
      # SD of the class number
      se[, j] <- sqrt(pmax(drop(P %*% seq_len(ncol(P))^2) - ev^2, 0)) / tm$sd
      if (is.null(class_shift)) class_shift <- matrix(0, n, p)
      class_shift[, j] <- (cls - ev) / tm$sd
    }
    done[j] <- kind[i] != "class"
  }
  # Unordered classes: the probability of a class is that of all steps before it being "no", and its own "yes".
  for (tm in data$trait_map) {
    if (tm$type != "categorical" || is.null(st <- steps[[tm$name]])) next
    lc <- tm$latent_cols; here <- match(lc[st$order[seq_along(st$share)]], col); on <- which(!is.na(here)); h <- here[on]
    if (!length(on)) next
    K <- length(kind); v <- sweep(fit$var[, h, drop = FALSE], 2L, within[h], "+")
    C <- array(0, c(n, length(h), length(h)))
    if (length(h) > 1L && is.null(fit$species_cov) && !for_draws) {      # (the draws give the shares themselves)
      warning("The covariance between the classes of '", tm$name, "' could not be worked out, so their probabilities are less sure.", call. = FALSE)
    }
    if (length(h) > 1L && !is.null(fit$species_cov)) for (a in seq_along(h)) C[, , a] <- fit$species_cov[, h + K * (h[a] - 1L)]
    for (a in seq_along(h)) C[, a, a] <- v[, a]
    # (the mean that gives the probability of the fit for this step alone)
    m <- vapply(seq_along(h), function(a) stats::qnorm(clip(fit$prob[[colnames(L)[h[a]]]][, 2L])) * sqrt(pmax(v[, a], 1e-12)), numeric(n))
    probs <- .step_probs(matrix(m, n), C, on, st, length(lc))
    probs <- pmax(probs, 1e-4)
    mu[, lc] <- log(probs / rowSums(probs)); se[, lc] <- 0
    done[lc] <- TRUE
  }
  # Variance of a row: that of the species value, of the covariate slope and
  # the row's own around the species value. The last comes from `df` degrees of
  # freedom and, with q other traits of the row as predictors, is too small by
  # the factor `few`: for the variance and the q slopes estimated from the same
  # rows, and for the t instead of the normal distribution. No SEs for a trait
  # with too few rows, alone or together with another trait, to know it.
  few <- function(df, q) {
    df <- pmax(df, q + 3)
    df * (df - 1) / ((df - q - 1) * (df - q - 2))
  }
  df2 <- if (is.null(rows)) matrix(Inf, length(meas), length(meas)) else rows$df
  diag(df2) <- row_df[meas]
  for (i in if (multi) seq_along(meas)) {
    j <- col[meas[i]]
    row_var[, j] <- if (min(df2[i, ]) >= max(10, .row_se_min_df * length(meas))) {
      row_var[, j] + fit$var[sp, meas[i]] - zi_var[sp, meas[i]] + within[meas[i]] * few(df2[i, i], 0)
    } else NA_real_
  }
  # A hidden cell of a row with other traits measured: the species value
  # plus what those traits say about the row, W[h, o] W[o, o]^-1 (row - species).
  # Its variance: with C = [1, -B], C V C' of the species values (V: their
  # covariance) and what the measured traits leave of the row's own part.
  if (!is.null(rows)) {
    W <- rows$W; V <- do.call(cbind, row_val[meas]); S <- fit$mu[, meas, drop = FALSE]
    if (is.null(row_shift)) row_shift <- matrix(0, nrow(X), ncol(X))
    pat <- !is.na(V)
    key <- apply(pat, 1L, function(z) paste(which(z), collapse = "."))
    for (k in unique(key)) {
      o <- which(pat[match(k, key), ]); h <- setdiff(seq_along(meas), o)
      if (!length(o) || !length(h)) next
      r <- which(key == k)
      # from the traits that share enough rows with the hidden one
      B <- matrix(0, length(h), length(o))
      for (i in seq_along(h)) {
        u <- which(is.finite(df2[h[i], o]))
        if (length(u)) B[i, u] <- solve(W[o[u], o[u], drop = FALSE], W[o[u], h[i]])
      }
      row_shift[r, col[meas[h]]] <- row_shift[r, col[meas[h]]] +
        (V[r, o, drop = FALSE] - S[sp[r], o, drop = FALSE]) %*% t(B)
      Vs <- function(a, b) fit$species_cov[sp[r], meas[a] + ncol(L) * (meas[b] - 1L), drop = FALSE]
      for (i in seq_along(h)) {
        b <- B[i, ]; w <- W[h[i], h[i]]
        u <- o[is.finite(df2[h[i], o])]; at <- c(h[i], u)
        d <- (w - sum(b * W[o, h[i]])) * few(min(df2[at, at]), length(u)) -
          w * few(df2[h[i], h[i]], 0)
        for (k2 in which(b != 0)) {       # (all zero: the species values are not needed)
          d <- d - 2 * b[k2] * Vs(h[i], o[k2]) + b[k2] * drop(Vs(o[k2], o) %*% b)
        }
        z <- zi[[as.character(meas[h[i]])]]
        if (!is.null(z)) {
          # The size in this row is species value + b (row - species), and the
          # species values of the other traits go with the gate too.
          other <- drop(fit$species_cov[sp[r], meas[o] + ncol(L) * (z$g - 1L), drop = FALSE] %*% b)
          to <- z$cov[sp[r]] - other
          row_shift[r, col[meas[h[i]]]] <- row_shift[r, col[meas[h[i]]]] - other * z$mean[sp[r]]
          d <- d - (to^2 - z$cov[sp[r]]^2) * z$var[sp[r]]
        }
        row_var[r, col[meas[h[i]]]] <- row_var[r, col[meas[h[i]]]] + d
      }
    }
  }
  if (multi && any(lengths(slope_map[meas]) > 0L)) {
    row_var[, col[meas]] <- row_var[, col[meas], drop = FALSE] +
      .slope_row_var(fit, do.call(cbind, row_val[meas]), sp, slope_map[meas], cv$dev,
                     rows$W %||% diag(within[meas], length(meas)), df2, meas, !is.null(rows))
  }
  if (multi && length(meas) && !is.null(fit$engine$V_par)) {
    # (fit$var has this part already, for species without any value of a trait)
    if (!is.null(fit$par_extra)) {
      row_var[, col[meas]] <- row_var[, col[meas], drop = FALSE] - fit$par_extra[sp, meas, drop = FALSE]
    }
    row_var[, col[meas]] <- row_var[, col[meas], drop = FALSE] +
      .par_row_var(fit, do.call(cbind, row_val[meas]), sp,
                   rows$W %||% diag(within[meas], length(meas)), df2, meas)
  }
  # A species value that the model is too sure of widens the SE of its rows too.
  row_wide <- row_var
  for (i in if (multi) meas) {
    row_wide[, col[i]] <- row_var[, col[i]] + (fit$var[, i] * (spread[, i]^2 - 1))[sp]
  }
  lambda <- stats::setNames(rep(NA_real_, p), colnames(X))
  lambda[col[kind != "cov"]] <- fit$lambda[kind != "cov"]
  no <- is.na(se_model); se_model[no] <- se[no]
  list(mu = mu, se = se, se_model = se_model, cols = which(done), lambda = lambda, fit = fit, steps = steps,
       latent_cols = col[kind != "cov"], kind = kind, within = within,
       meas = meas, row_W = rows$W,
       row_shift = row_shift, class_shift = class_shift,
       row_se = if (multi) sqrt(pmax(row_wide, 0)),
       row_se_model = if (multi) sqrt(pmax(row_var, 0)),
       covariates = !is.null(data$covariates))
}

# An unordered trait with K classes as K - 1 yes/no columns, in steps: the first class or not; the second or not, for
# those that are not in the first; and so on. The last step decides between the last two classes. A species in an earlier
# class has nothing to say in later steps (NA). Every pattern that can occur is one class, so the likelihood
# is that of the classes, and K classes take K - 1 columns of the normal distribution, as in the multinomial model of
# Hadfield & Nakagawa (2010) and Mizuno et al. (2025). (One column per class against the rest, as before, gives weight to
# patterns that cannot occur, and its columns nearly repeat each other.) The classes go from the commonest to the
# rarest, ties by label, so that later steps lose as few species as they can. With another order the
# probabilities of a class moved by 0.03 to 0.05 on average, and were as good (dev/release-0.14.0/class-steps.md).
# hot: 0/1 columns, one per level. Returned: class (number of the level), order (of the levels that were seen), step
# (rows x (K - 1), 0/1/NA), share (part of "yes" in each step).
.class_steps <- function(hot, levels) {
  cls <- ifelse(rowSums(is.na(hot)) > 0, NA_integer_, max.col(replace(hot, is.na(hot), 0), ties.method = "first"))
  size <- tabulate(cls, ncol(hot))
  o <- order(-size, order(order(levels, method = "radix"))); o <- o[size[o] > 0]
  at <- match(cls, o); k <- max(length(o) - 1L, 0L)
  step <- vapply(seq_len(k), function(i) ifelse(at < i, NA, as.numeric(at == i)), numeric(length(cls)))
  step <- matrix(step, length(cls), k)
  list(class = cls, order = o, step = step, share = colMeans(step, na.rm = TRUE))
}

# Probability of each class (rows x classes) from the means m (rows x steps) and covariances C (rows x steps x steps)
# of the latent values of its steps. After each step the later ones are conditioned on its "no", with the mean and variance
# of a normal distribution cut at 0 (Mendell & Elston 1974); without covariance this is the product of the steps.
# at: which steps these are; the others have too few species for the model and get their share.
.step_probs <- function(m, C, at, st, classes) {
  n <- nrow(m); out <- matrix(0, n, classes); left <- rep(1, n)
  for (i in seq_along(st$share)) {
    a <- match(i, at)
    if (is.na(a)) q <- rep(st$share[i], n) else {
      s <- sqrt(pmax(C[, a, a], 1e-12)); z <- m[, a] / s; q <- stats::pnorm(z)
      r <- exp(stats::dnorm(z, log = TRUE) - stats::pnorm(-z, log.p = TRUE)); shrink <- r * (r - z)
      for (b in seq_len(ncol(m))[-seq_len(a)]) {
        c_b <- C[, b, a] / s; m[, b] <- m[, b] - c_b * r
        for (d in seq_len(ncol(m))[-seq_len(a)]) C[, b, d] <- C[, b, d] - c_b * C[, d, a] / s * shrink
      }
    }
    out[, st$order[i]] <- left * q; left <- left * (1 - q)
  }
  out[, st$order[length(st$order)]] <- left
  out
}

# The table with the steps in the columns of the unordered traits (NA in the columns that no step has).
.step_columns <- function(X, trait_map) {
  for (tm in trait_map) if (tm$type == "categorical") {
    lc <- tm$latent_cols; st <- .class_steps(X[, lc, drop = FALSE], tm$levels)
    X[, lc] <- NA; X[, lc[st$order[seq_len(ncol(st$step))]]] <- st$step
  }
  X
}

# The most likely class (number of the level) of each row of P; ties by label, whatever the order of the levels.
.top_class <- function(P, levels) {
  o <- order(levels, method = "radix")
  o[max.col(P[, o, drop = FALSE], ties.method = "first")]
}

# The class of each row from its steps (yes: rows x steps): that of the first "yes", else the last class.
.step_class <- function(yes, order) {
  cls <- rep(if (length(order)) order[length(order)] else 1L, nrow(yes))
  for (i in rev(seq_len(ncol(yes)))) cls[yes[, i]] <- order[i]
  cls
}

# Weights of the measured traits of a row in the fill of its hidden ones: one
# matrix (hidden x measured, 0 elsewhere) per pattern of measured traits.
.row_weights <- function(pat, W, df2) {
  m <- ncol(pat)
  key <- apply(pat, 1L, function(z) paste(which(z), collapse = "."))
  B <- lapply(unique(key), function(k) {
    o <- which(pat[match(k, key), ]); b <- matrix(0, m, m)
    for (h in setdiff(seq_len(m), o)) {
      u <- o[is.finite(df2[h, o])]
      if (length(u)) b[h, u] <- solve(W[u, u, drop = FALSE], W[u, h])
    }
    b
  })
  list(B = B, row_of = match(key, unique(key)))
}

# Variance that estimating the covariances between species adds to the
# prediction of every row and measured trait (rows x length(meas)). The
# prediction is S_h + B (row - S_o), so its derivative is that of S_h - B S_o,
# with the species values S of the measured traits as uncertain as the others.
# One tree pass per main axis of the covariance of the parameters, for the axes
# that carry 99.9% of it when there are many.
.par_row_var <- function(fit, V, sp, W, df2, meas) {
  en <- fit$engine; back <- order(en$ord)
  w <- .row_weights(!is.na(V), W, df2)
  value <- function(par) {
    p <- en$mats(par)
    sweep(en$pass(p$A, p$Sr, TRUE)$mu[back, meas, drop = FALSE], 2L, en$scale[meas], "*")
  }
  eg <- eigen(en$V_par, symmetric = TRUE); d <- pmax(eg$values, 0)
  axes <- if (length(d) <= 100L) which(d > 0) else seq_len(which(cumsum(d) >= 0.999 * sum(d))[1L])
  S0 <- value(en$par); out <- matrix(0, nrow(V), length(meas))
  for (j in axes) {
    g <- ((value(en$par + 1e-4 * eg$vectors[, j]) - S0) / 1e-4)[sp, , drop = FALSE]
    now <- g
    for (k in seq_along(w$B)) if (any(w$B[[k]] != 0)) {
      r <- which(w$row_of == k)
      now[r, ] <- g[r, , drop = FALSE] - g[r, , drop = FALSE] %*% t(w$B[[k]])
    }
    out <- out + d[j] * now^2
  }
  out
}

# Variance that the estimated within-species slopes of the covariates add to the
# prediction of every row and measured trait (rows x length(meas)).
# A slope is used three times: it is taken out of the measured rows, which moves
# the species values (also those of relatives and of other traits); it is put
# back for the row to predict; and it is taken out of the other traits of that
# row. The prediction is linear in the slopes, with the fitted covariances fixed,
# so one tree pass per trait and direction of its slopes gives the derivative.
# The slopes of two traits share rows, so their errors go together: covariance
# W[i, k] A_i' A_k, with slope_i = A_i' v_i.
.slope_row_var <- function(fit, V, sp, maps, dev, W, df2, meas, joint) {
  en <- fit$engine; n <- nrow(en$Y); m <- length(meas); back <- order(en$ord)
  has <- which(lengths(maps) > 0L)
  pat <- !is.na(V); mats <- en$mats(en$par)
  w <- .row_weights(pat, W, df2); B <- w$B; row_of <- w$row_of
  zero <- ifelse(is.na(en$Y), NA, 0)
  D <- list(); noise <- list(); own <- integer(0)
  for (i in has) {
    # (each covariate in the unit of its slope's error, so that none is lost)
    unit <- sqrt(colSums(maps[[i]]^2)); unit[unit == 0] <- 1
    s <- svd(sweep(maps[[i]], 2L, unit, "/")); dev_i <- sweep(dev, 2L, unit, "*")
    for (q in which(s$d > 1e-9 * s$d[1L])) {
      z <- drop(dev_i %*% s$v[, q])
      d <- ifelse(pat, 0, NA); d[pat[, i], i] <- -z[pat[, i]]
      # (without correlations within a row the message is the mean of the rows)
      msg <- if (joint) .row_message(d, sp, n, W)$mean else {
        s1 <- rowsum(ifelse(pat, d, 0), sp) / rowsum(+pat, sp)
        s1[match(seq_len(n), as.integer(rownames(s1))), , drop = FALSE]
      }
      y <- zero
      y[, meas] <- ifelse(is.na(zero[, meas]), NA, sweep(msg, 2L, en$scale[meas], "/")[en$ord, ])
      S <- sweep(en$pass(mats$A, mats$Sr, TRUE, y = y)$mu[back, meas, drop = FALSE], 2L, en$scale[meas], "*")
      g <- S[sp, , drop = FALSE]
      rest <- ifelse(pat, d, 0) - g * pat                 # (row - species) of the measured traits
      for (k in seq_along(B)) {
        r <- which(row_of == k)
        if (any(B[[k]] != 0)) g[r, ] <- g[r, , drop = FALSE] + rest[r, , drop = FALSE] %*% t(B[[k]])
      }
      g[, i] <- g[, i] + z
      D[[length(D) + 1L]] <- g; noise[[length(noise) + 1L]] <- s$d[q] * s$u[, q]; own <- c(own, i)
    }
  }
  C <- crossprod(do.call(cbind, noise)) * W[own, own, drop = FALSE]
  out <- matrix(0, nrow(V), m)
  for (h in seq_len(m)) {
    g <- vapply(D, function(x) x[, h], numeric(nrow(V)))
    out[, h] <- rowSums((g %*% C) * g)
  }
  pmax(out, 0)
}

# How much wider the errors of the gaps are than the model says: one factor
# (1 or more) per species and column for the SE of a gap; 1 elsewhere.
#
# The SE of the model is right when the data follow the model. In real data the
# errors can be larger in one part of the table (large birds, say), and when
# the gaps lie in that part the intervals are too narrow. Leaving out one
# measured cell at a time does not show this: such cells sit where the
# measured cells are, and their species keep their other measurements. So
# measured cells are hidden the way the gaps are:
#   1. a ridge logistic regression per trait says how alike a species is to
#      those with a gap in that trait, from the values of the other traits;
#   2. each species in turn (a tenth of them at a time) gets the gaps of one
#      of the three species with gaps most like it, and these cells are
#      predicted from the fitted model (one tree pass each time, 30 in all);
#   3. squared error / variance is regressed on the likeness of step 1 (gamma,
#      log link). Twenty extra cells with ratio 1 and a penalty on the slope
#      pull the result to the model where there is little to learn from. The
#      ratio is not taken below 1.
# The factor is the root of the ratio at the likeness of the gap, times the t
# quantile over the normal one, with as many degrees of freedom as there are
# measured cells like the gaps (effective number, plus the twenty). Where errors
# are larger among the relatives of a gap than elsewhere, .clade_spread() widens further.
# With several correlated traits per row (`rows`), the message of a species mixes
# its traits, so cells are hidden in the rows and the message is made again; the
# hidden value to compare with is the mean of the rows of that trait alone.
# No random numbers are used, and the filled values do not change. Species take
# turns by their likeness to the species with gaps, and when that is equal by
# the size of their values and by their place in the tree, so names and the
# order of the rows do not matter.
.latent_spread <- function(fit, measured, rows = NULL) {
  en <- fit$engine; hid <- en$hidden
  n <- nrow(hid); K <- ncol(hid)
  out <- matrix(1, n, K)
  gaps <- which(measured & colSums(hid) > 0)
  if (!length(gaps)) return(out)
  Z <- scale(fit$mu[en$ord, , drop = FALSE]); Z[!is.finite(Z)] <- 0   # tip order, as in engine
  like <- matrix(0, n, K)
  for (j in gaps) {
    like[, j] <- .ridge_logit(cbind(1, Z[, -j, drop = FALSE]), hid[, j], max(1, K / 2))
  }
  near <- rowMeans(like[, gaps, drop = FALSE])
  size <- rowSums(abs(en$Y), na.rm = TRUE)
  place <- .tree_place(en$top, ifelse(is.na(en$Y), 0, en$Y))
  turn <- order(order(signif(near, 8), signif(size, 8), signif(place[, 1L], 8),
                      signif(rowSums(abs(place[, -1L, drop = FALSE])), 8), method = "radix"))
  donor <- which(rowSums(hid) > 0)
  donor <- .three_nearest(near, turn, donor)
  m <- en$mats(en$par)
  truth <- en$Y; truth_var <- en$noise
  if (!is.null(rows)) {
    at <- rows$at; s <- en$scale[at]
    seen <- !is.na(rows$V); own <- matrix(0, n, length(at)); cnt <- own
    sums <- rowsum(ifelse(seen, rows$V, 0), rows$sp); cnts <- rowsum(+seen, rows$sp)
    i <- as.integer(rownames(sums)); own[i, ] <- sums; cnt[i, ] <- cnts
    truth[, at] <- sweep(sweep(own / cnt, 2L, en$centre[at]), 2L, s, "/")[en$ord, ]
    truth_var[, at] <- sweep(1 / cnt, 2L, diag(rows$W) / s^2, "*")[en$ord, ]
    cells <- as.vector(outer(at, at, function(i, j) i + K * (j - 1L)))
  }
  ratio <- times <- matrix(0, n, K)
  for (r in 1:3) for (k in 0:9) {
    now <- which(turn %% 10L == k)
    hide <- matrix(FALSE, n, K)
    hide[now, ] <- hid[donor[r, now], ]
    hide <- hide & !hid
    w <- which(hide & measured[col(hide)])
    if (!length(w)) next
    y <- en$Y; y[hide] <- NA
    nz <- en$noise; nz[hide] <- 0
    nf <- en$noise_off
    if (!is.null(rows)) {
      tip <- which(rowSums(hide[, at, drop = FALSE]) > 0); one <- en$ord[tip]
      i <- which(rows$sp %in% one); V <- rows$V[i, , drop = FALSE]
      V[hide[tip, at, drop = FALSE][match(rows$sp[i], one), , drop = FALSE]] <- NA
      g <- .row_message(V, match(rows$sp[i], one), length(one), rows$W)
      y[tip, at] <- sweep(sweep(g$mean, 2L, en$centre[at]), 2L, s, "/")
      v <- g$var; v[is.na(v)] <- 0; nz[tip, at] <- sweep(v, 2L, s^2, "/")
      if (!is.null(nf)) nf[tip, cells] <- sweep(g$cov, 2L, as.vector(tcrossprod(s)), "/")
    }
    q <- tryCatch(en$pass(m$A, m$Sr, TRUE, y = y, nz = nz, nf = nf), error = function(e) NULL)
    if (is.null(q)) next
    r2 <- (truth[w] - q$mu[w])^2 / (q$var[w] + truth_var[w])
    ok <- is.finite(r2); w <- w[ok]
    ratio[w] <- ratio[w] + r2[ok]; times[w] <- times[w] + 1
  }
  for (j in gaps) {
    i <- which(times[, j] > 0)
    x <- like[, j] - mean(like[, j])
    odds <- exp(x[i])
    b <- .gamma_slope(c(x[i], numeric(20)), c(ratio[i, j] / times[i, j], rep(1, 20)))
    h <- which(hid[, j])
    at <- pmin(pmax(x, min(x[i], 0) - 1), max(x[i], 0) + 1)
    like_gap <- exp(b[1L] + b[2L] * at)
    near_gap <- .clade_spread(en$top, i, ratio[i, j] / times[i, j] / like_gap[i])
    df <- 20 + if (length(i)) sum(odds)^2 / sum(odds^2) else 0
    out[h, j] <- sqrt(pmax(like_gap[h], 1) * near_gap[h]) * stats::qt(0.975, df) / stats::qnorm(0.975)
  }
  out[order(en$ord), , drop = FALSE]
}

# How much larger the squared standardised errors are around each tip than in the
# whole table (1 or more), from those of the tips `at` (`r`). Some groups of relatives
# vary more than the rest (gulls and auks, #422), which one rate for the tree misses.
# The mean of r over the relatives is pulled to 1 by `pull` extra cells; a relative
# counts exp(-distance / reach). Reach and pull are those that best predict each r
# from the others (normal log-likelihood). They must beat "the same everywhere" by
# 5 units: close relatives are predicted from each other, so their errors are alike
# by chance too.
.clade_spread <- function(top, at, r) {
  n <- top$n_tip; out <- rep(1, n)
  if (length(at) < 20L) return(out)
  X <- matrix(0, n, 2L); X[at, 1L] <- r; X[at, 2L] <- 1
  depth <- numeric(length(top$child) + 1L)
  for (e in seq_along(top$child)) depth[top$child[e]] <- depth[top$parent[e]] + top$edge_length[e]
  best <- sum(-0.5 * r) + 5
  for (reach in c(0.05, 0.1, 0.2, 0.4) * max(depth)) {
    S <- .relatives_sum(top, X, reach)
    for (pull in c(5, 10, 20, 40)) {
      v <- (pull + S[, 1L]) / (pull + S[, 2L])
      fits <- sum(-0.5 * (log(v[at]) + r / v[at]))
      if (fits > best) { best <- fits; out <- v }
    }
  }
  pmax(out, 1)
}

# For every tip the sum of the rows of X over the other tips, each times
# exp(-distance / reach). One pass up the tree and one down.
.relatives_sum <- function(top, X, reach) {
  n <- top$n_tip; w <- exp(-top$edge_length / reach)
  up <- matrix(0, length(top$child) + 1L, ncol(X)); up[seq_len(n), ] <- X
  for (e in rev(seq_along(top$child))) {
    up[top$parent[e], ] <- up[top$parent[e], ] + w[e] * up[top$child[e], ]
  }
  down <- matrix(0, nrow(up), ncol(X))
  for (e in seq_along(top$child)) {
    p <- top$parent[e]; i <- top$child[e]
    down[i, ] <- w[e] * (down[p, ] + up[p, ] - w[e] * up[i, ])
  }
  down[seq_len(n), , drop = FALSE]
}

# For every value of `near`, the three of `donor` whose value is closest; of
# equally close ones those with the lowest `turn` (recycled when there are fewer
# than three). One sort serves all: the three are among the donors with the three
# closest values on either side, and of donors with one value the first three.
.three_nearest <- function(near, turn, donor) {
  donor <- donor[order(near[donor], turn[donor])]
  v <- near[donor]; first <- which(!duplicated(v)); u <- v[first]
  size <- diff(c(first, length(v) + 1L))
  below <- findInterval(near, u)
  at <- outer(below, -2:3, "+")
  at[at < 1L | at > length(u)] <- NA
  cand <- do.call(cbind, lapply(0:2, function(k) {
    g <- first[at] + k; g[k >= size[at]] <- NA
    matrix(donor[g], nrow(at))
  }))
  i <- row(cand); ok <- which(!is.na(cand)); i <- i[ok]; cand <- cand[ok]
  o <- order(i, abs(near[cand] - near[i]), turn[cand])
  cand <- cand[o]; start <- which(!duplicated(i[o]))
  k <- rep_len(seq_len(min(3L, length(donor))), 3L)
  matrix(cand[outer(k - 1L, start, "+")], 3L)
}

# Linear predictor of a logistic regression with a ridge penalty on all
# coefficients but the first.
.ridge_logit <- function(X, y, ridge) {
  P <- diag(c(0, rep(ridge, ncol(X) - 1L)), ncol(X))
  b <- c(stats::qlogis(mean(y)), numeric(ncol(X) - 1L))
  for (i in 1:25) {
    p <- stats::plogis(pmin(pmax(drop(X %*% b), -12), 12)); w <- p * (1 - p)
    step <- drop(solve(crossprod(X * sqrt(w)) + P, crossprod(X, y - p) - P %*% b))
    b <- b + step
    if (max(abs(step)) < 1e-8) break
  }
  drop(X %*% b)
}

# Intercept and slope of log E(r) on x for squared standardised errors r
# (gamma with shape 1/2), with a normal prior on the slope (variance 1/2).
.gamma_slope <- function(x, r) {
  X <- cbind(1, x); b <- c(log(mean(r)), 0); P <- c(0, 2)
  for (i in 1:50) {
    u <- r / exp(drop(X %*% b)) / 2
    step <- drop(solve(crossprod(X * sqrt(u)) + diag(P), crossprod(X, u - 0.5) - P * b))
    step <- step / max(1, abs(step))
    b <- b + step
    if (max(abs(step)) < 1e-8) break
  }
  b
}

# Rows of one measured column to species: mean of the rows, the pooled
# within-species variance (rows around their species mean, over all species
# with two or more rows) with its degrees of freedom, and the variance of each
# mean.
# dev: deviations of the covariates of each row from their species mean.
# Then the pooled within-species slope on them is taken out: the species
# mean is the value at the species' mean covariates, and the within-species
# variance is what the slope leaves. `slope_var`: the variance that estimating
# the slope adds to the value of each row when its species mean is kept as it is
# (NA: the row needs an effect that is not known); see .slope_row_var().
.latent_rows <- function(v, sp, n, dev = NULL) {
  ok <- !is.na(v)
  ni <- tabulate(sp[ok], n)
  m <- rep(NA_real_, n)
  if (any(ok)) {
    rs <- rowsum(v[ok], sp[ok])
    at <- as.integer(rownames(rs))
    m[at] <- rs[, 1L] / ni[at]
  }
  df <- sum(ok) - sum(ni > 0)
  res <- v[ok] - m[sp[ok]]
  raw <- if (df >= 1L) sum(res^2) / df else 0
  slope <- NULL; slope_var <- 0; slope_map <- NULL
  # Differences between two estimable values of the covariates have a known
  # effect; a row that needs any other has none, and so no variance.
  if (!is.null(dev) && df >= 1L) {
    Z <- dev[ok, , drop = FALSE]
    zbar <- matrix(0, n, ncol(Z))
    zs <- rowsum(Z, sp[ok]); at <- as.integer(rownames(zs))
    zbar[at, ] <- zs / ni[at]
    Zc <- Z - zbar[sp[ok], , drop = FALSE]
    # A covariate that varies only where this trait is not measured says
    # nothing here; what is left of it is rounding, which qr() cannot know.
    Zc[, colSums(Zc^2) <= 1e-16 * colSums(dev^2)] <- 0
    # The columns of a factor sum to one, so one of them is redundant here.
    # Of all equivalent slopes the smallest are taken: a level without
    # information is then the average of the others, whatever its name.
    q <- qr(Zc)
    if (q$rank > 0L) {
      # (with too few rows for all slopes there are none, and what the
      # covariates do is part of the variance within species)
      fitted <- df > q$rank
      if (fitted) {
        slope <- .least_norm(q, qr.coef(q, res))
        # slope = t(slope_map) %*% v, with a row for every row of the table
        # (from the same decomposition, so that no direction is used without its error)
        slope_map <- matrix(0, length(v), ncol(dev)); i <- seq_len(q$rank)
        B <- matrix(0, ncol(dev), nrow(Zc))
        B[q$pivot[i], ] <- backsolve(qr.R(q)[i, i, drop = FALSE], t(qr.Q(q)[, i, drop = FALSE]))
        slope_map[ok, ] <- t(.least_norm(q, B))
        res <- res - drop(Zc %*% slope)
        m <- m - drop(zbar %*% slope)
        df <- df - q$rank
      }
      k <- seq_len(q$rank); R <- qr.R(q)
      at_row <- (dev - zbar[sp, , drop = FALSE])[, q$pivot, drop = FALSE]
      slope_var <- if (fitted) colSums(backsolve(R[k, k, drop = FALSE], t(at_row[, k, drop = FALSE]),
                                                 transpose = TRUE)^2) else numeric(nrow(at_row))
      beyond <- at_row[, -k, drop = FALSE] - at_row[, k, drop = FALSE] %*%
        backsolve(R[k, k, drop = FALSE], R[k, -k, drop = FALSE])
      slope_var[rowSums(abs(beyond) > 1e-6) > 0] <- NA_real_
    } else {
      slope_var <- ifelse(rowSums(abs(dev - zbar[sp, , drop = FALSE]) > 1e-6) > 0, NA_real_, 0)
    }
  }
  vw <- if (df >= 1L) sum(res^2) / df else 0
  # `explained`: rows of a species differ, and the covariates say all about it
  explained <- !is.null(slope) && isTRUE(raw > 1e-10 * stats::var(v[ok]))
  if (!isTRUE(vw > 1e-10 * stats::var(v[ok]))) vw <- 0   # constant within species, up to rounding
  # Covariates explain everything: rows and species alike. The model needs some
  # variance; the least that counts is taken, so that the slopes are still used.
  if (vw == 0 && !is.null(slope) &&
      isTRUE(stats::var(m, na.rm = TRUE) <= 1e-10 * stats::var(v[ok]))) vw <- 1e-10 * stats::var(v[ok])
  list(mean = m, within = vw, noise = ifelse(ni > 0, vw / pmax(ni, 1L), 0),
       slope = slope, slope_var = vw * slope_var, slope_map = slope_map, df = df, explained = explained)
}

# Fewest degrees of freedom of the within-species variance (rows minus species
# with rows), for each measured trait in the model, for which SEs of single rows
# are given; never fewer than 10. With fewer, 95% intervals held as little as 83%
# in simulations with six traits.
.row_se_min_df <- 5L

# Weight, in rows, of "no correlation" in the estimate of the correlations
# within a row. It keeps the estimate away from a singular matrix.
.row_prior <- 0.3

# Rows of several measured traits to one message per species.
# V: rows x traits (NA = not measured in that row); vw: the pooled
# within-species variance of each trait and `df1` its degrees of freedom (from
# .latent_rows()).
# The correlations of the traits within a row come from all rows of species
# with two or more rows at once, gaps and all (within_rows_cpp()). Taken pair by
# pair they need not go together, and a matrix that has to be repaired is nearly
# singular: SEs then came out many times too small. No two traits with at least 10
# degrees of freedom in the rows they share: no correlations. With W the
# covariance within a row, a row that measured the traits o says
# N(species value[o], W[o, o]); the product over the rows of a species is
# one normal message with precision sum of W[o, o]^-1 (in place) and the
# mean that goes with it. Two traits that share too few rows can still be tied
# through a third one; their correlation then rests on the weakest link of the
# best chain of traits between them. Without any chain it is zero. The same W
# serves the species values and the prediction of a cell from its row.
# Returns per species the mean and variance for
# each trait and the covariances (n x K^2), W, and the degrees of freedom
# behind each correlation (Inf where there is no chain), or NULL when no two
# traits go together (then the means of the rows are the message, as before).
.latent_row_messages <- function(V, sp, n, vw, df1 = NULL, dev = NULL) {
  K <- ncol(V)
  if (K < 2L || any(!is.finite(vw)) || all(vw <= 0)) return(NULL)
  size <- apply(V, 2L, stats::var, na.rm = TRUE)
  vw <- pmax(vw, 1e-8 * size)                 # a trait that is constant within species
  df2 <- matrix(Inf, K, K)                    # df behind each correlation in use
  for (a in seq_len(K - 1L)) for (b in (a + 1L):K) {
    ok <- !is.na(V[, a]) & !is.na(V[, b])
    ni <- tabulate(sp[ok], n); df <- sum(pmax(ni - 1L, 0L))
    # (covariate slopes within species take their degrees of freedom here too)
    if (!is.null(dev) && df >= 10L) {
      Z <- dev[ok, , drop = FALSE]
      Z <- Z - (rowsum(Z, sp[ok]) / ni[ni > 0])[as.character(sp[ok]), , drop = FALSE]
      Z[, colSums(Z^2) <= 1e-16 * colSums(dev^2)] <- 0
      df <- df - qr(Z)$rank
    }
    if (df < 10L) next
    dv <- function(x) x - (rowsum(x, sp[ok]) / ni[ni > 0])[as.character(sp[ok]), 1L]
    da <- dv(V[ok, a]); db <- dv(V[ok, b])
    # A trait that is constant within species has no such correlation.
    # (nor has one that the covariates explain altogether: size 0)
    if (!isTRUE(min(sum(da^2) / size[a], sum(db^2) / size[b]) >= 1e-10 * df)) next
    df2[a, b] <- df2[b, a] <- df
  }
  on <- which(rowSums(is.finite(df2)) > 0)
  if (!length(on)) return(NULL)
  link <- ifelse(is.finite(df2), df2, 0)
  for (k in on) link <- pmax(link, outer(link[, k], link[k, ], pmin))   # weakest link of the best chain
  df2 <- ifelse(link > 0, link, Inf); diag(df2) <- Inf
  R <- diag(K)
  raw <- colSums(!is.na(V)) - colSums(rowsum(+!is.na(V), sp) > 0)
  for (on in unique(lapply(on, function(a) sort(unique(c(a, which(link[a, ] > 0))))))) {
    many <- which(sp %in% which(tabulate(sp[rowSums(!is.na(V[, on, drop = FALSE])) > 0], n) > 1L))
    Z <- V[many, on, drop = FALSE]; at <- match(sp[many], unique(sp[many]))
    Z <- sweep(Z, 2L, sqrt(vw[on]), "/")
    # around a value of each species, for the precision of the sums
    Z <- Z - apply(Z, 2L, function(z) stats::ave(z, at, FUN = function(x) mean(x, na.rm = TRUE)))
    seen <- !is.na(Z); Z[!seen] <- 0; storage.mode(seen) <- "integer"
    est <- within_rows_cpp(Z, seen, at - 1L, max(at), diag(length(on)), .row_prior, 500L, 1e-5)
    if (all(is.finite(est$W))) {
      R[on, on] <- stats::cov2cor(est$W)
      # The variances too: those of the measured cells alone are off when the gaps
      # of a trait depend on another one. Covariate slopes cost degrees of freedom.
      vw[on] <- vw[on] * diag(est$W) * if (is.null(df1)) 1 else (raw / pmax(df1, 1))[on]
    }
  }
  W <- R * tcrossprod(sqrt(vw))
  c(.row_message(V, sp, n, W), list(W = W, df = df2))
}

# One normal message per species (mean, variances, covariances of the traits)
# from its rows, for a known covariance W within a row. Linear in V.
.row_message <- function(V, sp, n, W) {
  K <- ncol(V)
  # Inverse on the correlation scale: a trait that hardly varies within
  # species has a variance many orders of magnitude below the others.
  inv <- function(M) {
    s <- 1 / sqrt(diag(M)); solve(M * tcrossprod(s)) * tcrossprod(s)
  }
  m <- v <- matrix(NA_real_, n, K); cv <- matrix(0, n, K * K)
  pat <- !is.na(V)
  key <- apply(pat, 1L, function(z) paste(which(z), collapse = "."))
  P <- lapply(split(seq_len(nrow(V)), key), function(r) {
    o <- which(pat[r[1L], ])
    if (!length(o)) return(NULL)
    list(o = o, P = inv(W[o, o, drop = FALSE]), rows = r)
  })
  Lam <- array(0, c(n, K, K)); eta <- matrix(0, n, K)
  for (g in P) {
    if (is.null(g)) next
    o <- g$o; cnt <- tabulate(sp[g$rows], n)
    for (i in seq_along(o)) for (j in seq_along(o)) Lam[, o[i], o[j]] <- Lam[, o[i], o[j]] + cnt * g$P[i, j]
    e <- rowsum(V[g$rows, o, drop = FALSE] %*% g$P, sp[g$rows])
    at <- as.integer(rownames(e))
    eta[at, o] <- eta[at, o] + e
  }
  for (b in seq_len(n)) {
    s <- which(diag(Lam[b, , ]) > 0)
    if (!length(s)) next
    N <- inv(matrix(Lam[b, s, s], length(s)))
    m[b, s] <- N %*% eta[b, s]
    v[b, s] <- diag(N)
    full <- matrix(0, K, K); full[s, s] <- N
    cv[b, ] <- as.vector(full)
  }
  list(mean = m, var = v, cov = cv)
}

# The covariates without those that say nothing new, in an order that depends on their
# values alone. `level`: the columns of a factor.
.own_covariates <- function(data) {
  C <- data$covariates
  C <- as.matrix(C)
  # By name, so that the order of the covariates does not matter.
  ord <- order(colnames(C) %||% seq_len(ncol(C)), method = "radix")
  C <- C[, ord, drop = FALSE]
  # A numeric covariate that is a linear function of those before it (a copy in
  # another unit) adds nothing. The columns of a factor stay: no level is special.
  level <- is.na((data$cov_means %||% rep(0, ncol(C)))[ord])
  Z <- apply(C, 2L, function(v) {
    v <- v / max(abs(v), 1e-300); v <- v - mean(v); v / max(sqrt(sum(v^2)), 1e-300)
  })
  # Which of several dependent covariates stay must not depend on their names or on
  # the order of the rows: first those with the fewest different values, then by the
  # shape of the values and, when that is equal (the same values at other species),
  # by where they are, with the species in the order of their names.
  who <- as.character(data$obs_species %||% rownames(data$X_scaled) %||% seq_len(nrow(Z)))
  at <- match(who, sort(unique(who), method = "radix")) / nrow(Z)
  # The last word: the sum in every species, without the sign, and then how the
  # covariate goes with each of the others.
  pattern <- apply(round(rowsum(Z, at), 6), 2L, function(v) {
    first <- v[v != 0]
    paste(v * (if (length(first)) sign(first[1L]) else 1) + 0, collapse = " ")
  })
  with_others <- apply(signif(abs(crossprod(Z, Z * at)), 6), 1L, function(v) paste(sort(v), collapse = " "))
  shape <- order(apply(C, 2L, function(v) length(unique(v))), signif(colSums(abs(Z)), 8),
                 signif(colSums(abs(Z)^3), 8), signif(colSums(abs(Z) * at), 8),
                 signif(abs(colSums(Z * at)), 8), pattern, with_others, method = "radix")
  copy <- logical(ncol(C))
  # A factor that divides the rows as an earlier one does is a copy as well.
  block <- (data$cov_block %||% seq_len(ncol(C)))[ord]
  parts <- list()
  for (b in unique(block[level])) {
    at_b <- which(block == b)
    code <- max.col(C[, at_b, drop = FALSE], ties.method = "first"); code <- match(code, unique(code))
    if (length(at_b) > 1L && list(code) %in% parts) copy[at_b] <- TRUE else parts <- c(parts, list(code))
  }
  # A factor with two groups is the same thing as 0/1, so it follows the rule for
  # numbers. (More groups inside larger ones, as genera in families, all stay: the
  # larger group helps where the smaller one has no data.)
  groups <- vapply(split(seq_along(block), block), function(i)
    sum(colSums(Z[, i, drop = FALSE]^2) > 0.5), 1L)[as.character(block)]
  pair <- level & groups == 2L
  kept <- which(!copy & level & !pair & colSums(Z^2) > 0.5)
  for (b in unique(block[shape][pair[shape] & !copy[shape]])) {
    at_b <- which(block == b); j <- at_b[colSums(Z[, at_b, drop = FALSE]^2) > 0.5]
    r <- if (length(kept)) qr.resid(qr(Z[, kept, drop = FALSE]), Z[, j[1L]]) else Z[, j[1L]]
    if (sum(r^2) < 1e-16) copy[at_b] <- TRUE else kept <- c(kept, j)
  }
  for (j in shape[!level[shape]]) {
    r <- if (length(kept)) qr.resid(qr(Z[, kept, drop = FALSE]), Z[, j]) else Z[, j]
    if (sum(Z[, j]^2) > 0.5 && sum(r^2) < 1e-16) copy[j] <- TRUE else if (sum(Z[, j]^2) > 0.5) kept <- c(kept, j)
  }
  list(C = C[, !copy, drop = FALSE], level = level[!copy])
}

# Covariates for the latent fit: species means of the numeric covariates as
# further columns, the columns of factors and of covariates with two values
# as a design for the means, and, with several rows per species, the
# deviations of each row from its species mean. design_scale: the unit of the
# effect of each design column. For the columns of a factor sqrt(2): then the
# difference between any two levels has the prior SD that the effect of a
# covariate with two values has, and no level is special.
.latent_covariates <- function(data, sp, n, K = 0L) {
  C <- data$covariates
  if (is.null(C)) return(list(columns = NULL, design = NULL, dev = NULL))
  own <- .own_covariates(data); C <- own$C; level <- own$level
  mean_sp <- rowsum(C, sp) / tabulate(sp, n)
  mean_sp <- mean_sp[order(as.integer(rownames(mean_sp))), , drop = FALSE]
  dev <- C - mean_sp[sp, , drop = FALSE]
  # (what is left of equal values after taking their mean is rounding)
  dev[abs(dev) <= rep(8 * .Machine$double.eps * apply(abs(C), 2L, max), each = nrow(C))] <- 0
  # (what counts as constant is judged against the spread of the covariate)
  spread <- apply(C, 2L, function(v) if (max(v) > min(v)) stats::sd(v) else 0)
  unit <- ifelse(level, sqrt(2), spread)
  inside <- spread > 0 & colSums(dev^2) > 1e-16 * spread^2 * nrow(C)
  dev <- sweep(dev, 2L, unit, `/`)[, inside, drop = FALSE]
  # A covariate with two values is the same thing as a factor with two
  # levels or as 0/1, so both go into the mean.
  two <- apply(C, 2L, function(v) length(unique(v)) == 2L)
  is_factor <- level | two
  # Many covariates for the number of species: as columns they would add
  # more covariance parameters than the data can carry, so all go into the
  # mean. (pigauto.joint_cov_route = "a" or "b" forces one route; for study.)
  route <- getOption("pigauto.joint_cov_route", "auto")
  # (one without differences between species is not used, so it does not count)
  varies <- spread > 0 & apply(mean_sp, 2L, stats::sd) > 1e-8 * spread
  q <- K + sum(!is_factor & varies)
  if (identical(route, "a") || (identical(route, "auto") && q * (q + 1) > n / 2)) {
    is_factor[] <- TRUE
  }
  columns <- mean_sp[, !is_factor & varies, drop = FALSE]
  in_mean <- is_factor & varies
  design <- mean_sp[, in_mean, drop = FALSE]
  # (species means of rows with two values can have more than two)
  unit <- ifelse(level, sqrt(2), ifelse(two, apply(C, 2L, .effect_unit), apply(mean_sp, 2L, stats::sd)))[in_mean]
  list(columns = if (ncol(columns)) columns, design = if (ncol(design)) design,
       design_scale = if (ncol(design)) unit,
       dev = if (ncol(dev)) dev)
}

# Covariance matrices and other entries (`keep`) of a joint fit for the user,
# with the traits in the order of the data (`cols`) and covariates last.
.latent_params <- function(fit, cols, keep) {
  o <- order(match(names(fit$lambda), cols))
  by_trait <- function(x) if (is.matrix(x)) x[, o, drop = FALSE] else x[o]
  out <- c(list(Sigma_phy = fit$Sigma_phy[o, o, drop = FALSE],
                Sigma_res = fit$Sigma_res[o, o, drop = FALSE]), fit[keep])
  out$lambda <- by_trait(out$lambda)
  out$mean <- by_trait(out$mean)
  if (is.matrix(out$prior$centre)) out$prior$centre <- out$prior$centre[o, o, drop = FALSE]
  out
}

# Settings that only the older model (0.13.0) has, as set in this call. The
# joint model for all traits (version B) has no use for them, so setting one
# selects the older model. An invalid value counts too: the older code then
# gives its usual error. Settings that change nothing for this table
# (`discrete_lambda` without a class or zero-heavy trait, "soft" with one row
# per species) are left out.
.older_model_args <- function(data, lambda_mode, lambda_fixed, discrete_lambda,
                              em_iterations, joint_solver, predict_method,
                              joint_refine_iter, multi_obs_aggregation,
                              predict_route) {
  # (an abbreviation such as "est" is allowed)
  full <- function(x, name) {
    tryCatch(match.arg(x, eval(formals(fit_baseline)[[name]])), error = function(e) x)
  }
  lambda_mode <- full(lambda_mode, "lambda_mode")
  discrete_lambda <- full(discrete_lambda, "discrete_lambda")
  joint_solver <- full(joint_solver, "joint_solver")
  predict_method <- full(predict_method, "predict_method")
  multi_obs_aggregation <- full(multi_obs_aggregation, "multi_obs_aggregation")
  types <- vapply(data$trait_map, function(tm) tm$type, character(1))
  names_t <- vapply(data$trait_map, function(tm) tm$name, character(1))
  discrete <- any(types %in% c("binary", "ordinal", "categorical", "zi_count"))
  zero <- function(x) is.numeric(x) && length(x) == 1L && x %in% 0
  show <- function(name, x) paste0("`", name, " = ", deparse(x[1L]), "`")
  dl <- discrete_lambda[1L]; agg <- multi_obs_aggregation[1L]
  c(if (identical(predict_method, "per_column")) show("predict_method", predict_method),
    if (!identical(lambda_mode[1L], "estimate")) show("lambda_mode", lambda_mode),
    if (!is.null(lambda_fixed)) "`lambda_fixed`",
    if (!identical(dl, "estimate") && (discrete || !identical(dl, "fixed_1"))) {
      show("discrete_lambda", dl)
    },
    if (!zero(em_iterations)) show("em_iterations", em_iterations),
    if (!identical(joint_solver[1L], "inhouse")) show("joint_solver", joint_solver),
    if (!zero(joint_refine_iter)) show("joint_refine_iter", joint_refine_iter),
    if (!identical(agg, "hard") && (isTRUE(data$multi_obs) || !identical(agg, "soft"))) {
      show("multi_obs_aggregation", agg)
    },
    if (!is.null(predict_route) &&
        !(all(predict_route %in% "exact") && all(names(predict_route) %in% names_t) &&
          !is.null(names(predict_route)))) "`predict_route`")
}

# Holds the older model for the rest of the calling function when `args` has
# such a setting, so that the held-out cells are those of that model too.
.hold_older <- function(data, args, env = parent.frame()) {
  if (!identical(.pigauto_shift_opt("model"), "two_part")) return(invisible())
  set <- .older_model_args(
    data, lambda_mode = args$lambda_mode %||% "estimate", lambda_fixed = args$lambda_fixed,
    discrete_lambda = args$discrete_lambda %||% "estimate",
    em_iterations = args$em_iterations %||% 0L, joint_solver = args$joint_solver %||% "inhouse",
    predict_method = args$predict_method %||% "auto",
    joint_refine_iter = args$joint_refine_iter %||% 0L,
    multi_obs_aggregation = args$multi_obs_aggregation %||% "hard",
    predict_route = args$predict_route)
  if (length(set)) {
    .say_older_model(set)
    .hold_model("shared", env)
  }
  invisible()
}

# Notes about which model ran carry a class, so that a function that fits many
# times (one tree or fold after another) can say them once.
.say_older_model <- function(set) {
  # The first time in a session the deprecation warning says this instead.
  if (.warn_older(set)) return(invisible())
  message(structure(class = c("pigauto_model_note", "simpleMessage", "message", "condition"),
    list(message = paste0(
      paste(set, collapse = ", "), if (length(set) > 1L) " are settings" else " is a setting",
      " of the older model (pigauto 0.13.0), so that model is used, not the ",
      "joint model for all traits. Leave ",
      if (length(set) > 1L) "them" else "it", " out to use the joint model.\n"),
      call = NULL)))
}
# Said before the first of `fits` fits when they will take more than five
# minutes. The rule is from impute() runs on one core (two fits each) with 0.14.0
# on Totoro: 5 columns took 188 s with 100,000 species, and 11 mixed columns 376 s
# with 50,000. A harder table of 11 columns (traits that say almost the same, up to
# 90% missing) took 207 s, 29 minutes and about 2.6 hours with 10,000, 50,000 and
# 100,000 species: that is the upper end.
.say_slow <- function(n, K, numeric, fits) {
  mins <- fits * 0.0009 * (n + 400) * (K / 5)^1.8 * (if (numeric) 0.7 else 1) / 60
  most <- mins * max(3, if (fits > 3L) min(5, n / 8000) else n / 8000)
  if (most <= 10) return(invisible())
  say <- function(m) if (m > 120) paste(round(m / 60, 1), "hours") else paste(ceiling(m), if (m > 1) "minutes" else "minute")
  message(structure(class = c("pigauto_model_note", "simpleMessage", "message", "condition"),
    list(message = paste0(
      "The joint model for all traits has ", K, " columns here ",
      if (!numeric) "(an unordered trait with K classes counts as K - 1) ",
      "and ", format(n, big.mark = ","), " species. Expect roughly ",
      say(mins), " to ", say(most), " on one core, depending on the data. Fewer traits or classes make it much faster.\n"),
      call = NULL)))
}
.muffle_model_notes <- function(expr) {
  withCallingHandlers(expr, pigauto_model_note = function(m) {
    invokeRestart("muffleMessage")
  })
}

# What the user must know about the joint model for all traits, from the fit
# that fills the table (`out`; NULL when it could not be made). `earlier`: the
# fit with the check cells hidden, which gives the scores and the intervals.
.warn_two_part <- function(out, earlier, data, tree, curve_note = TRUE) {
  left_out <- function(who) message(structure(
    class = c("pigauto_model_note", "simpleMessage", "message", "condition"),
    list(message = paste0(
      "Not in the joint model for all traits (one class only, too few measured values, ",
      "or a composition with too few complete rows), so filled by the older model, one trait at a time: ",
      paste0("'", who, "'", collapse = ", "), ".\n"), call = NULL)))
  if (is.null(out)) {
    # Nothing to fit: only traits with one measured value or class.
    alone <- vapply(data$trait_map, function(tm) {
      x <- data$X_scaled[, tm$latent_cols, drop = FALSE]
      nrow(unique(x[!is.na(x[, 1L]), , drop = FALSE])) < 2L
    }, logical(1))
    if (all(alone)) {
      return(left_out(vapply(data$trait_map, function(tm) tm$name, character(1))))
    }
    warning("The joint model for all traits could not be fitted to these data. ",
            "pigauto used its older method (one tree signal shared by the traits) ",
            "instead.", call. = FALSE)
    return(invisible())
  }
  lat <- out$joint_latent
  if (!isTRUE(lat$converged)) {
    warning("The joint model for all traits did not fully converge. The filled ",
            "values come from its last step; check them, or try fewer traits.",
            if (anyDuplicated(data$obs_to_species)) " If some rows are copies of another row, remove them.",
            call. = FALSE)
  } else if (identical(earlier$joint_model, "fallback") ||
             (!is.null(earlier$joint_latent) && !isTRUE(earlier$joint_latent$converged))) {
    warning("The joint model for all traits was fitted and gives the filled values, ",
            "but with the check cells hidden it ",
            if (identical(earlier$joint_model, "fallback")) {
              "could not be fitted, and the older method was used there."
            } else "did not fully converge.",
            " Error estimates and conformal intervals come from that second fit, so ",
            "read them with care.", call. = FALSE)
  }
  if (length(lat$traits_not_in_model)) left_out(lat$traits_not_in_model)
  if (length(lat$zi_part)) message(structure(
    class = c("pigauto_model_note", "simpleMessage", "message", "condition"),
    list(message = paste0(
      "Zero-inflated counts with one of their two parts in the joint model for all traits (all measured ",
      "values are above zero, or too few are); the older model fills the other part: ",
      paste0("'", names(lat$zi_part), "' (in the joint model: ", lat$zi_part, ")", collapse = ", "),
      ".\n"), call = NULL)))
  if (curve_note) .warn_curved(data, tree, lat$lambda)
  empty <- tryCatch(.empty_groups(data, tree), error = function(e) NULL)
  if (length(empty)) {
    message(structure(class = c("pigauto_model_note", "simpleMessage", "message", "condition"),
      list(message = paste0(
        "Whole groups of related species have no measured value: ",
        paste0("'", names(empty), "' (largest group: ", empty, " species)", collapse = ", "),
        ". These values rest on distant relatives, and their uncertainty assumes that the group ",
        "evolved at the same rate as the others. Measuring a few species in each group is the best check.\n"),
        call = NULL)))
  }
  invisible()
}

# `weight`: the calibrated weight of the column network, per latent column. A
# trait that the network helps to fill needs no warning. NULL without it.
.warn_curved <- function(data, tree, lambda, weight = NULL, regression = FALSE) {
  curved <- tryCatch(.curved_traits(data, tree, lambda, either = regression), error = function(e) character())
  # A regression on completed data sets uses the relation itself. One filled value uses it only through other traits measured in
  # the same species.
  if (length(curved) && regression) {
    curved <- unique(curved)      # (a composition has several columns)
    warning(structure(class = c("pigauto_curve_warning", "simpleWarning", "warning", "condition"), list(message = paste0(
      "Curved relation between traits: ", paste0("'", curved, "'", collapse = ", "), ". The completed data sets are drawn from a model with straight lines, ",
      "so a regression that needs the curve (such as one with a squared term) can come out too straight. Plot these traits against the others, ",
      "and try a transformation such as a log. If your regression has a squared term, see \"A squared term\" in the article 'Regression with filled traits' ",
      "(nothing more to do if the square is already a trait of its own)."), call = NULL)))
    return(invisible())
  }
  if (length(curved)) {
    known <- vapply(data$trait_map, function(tm) !is.na(data$X_scaled[, tm$latent_cols[1L]]), logical(nrow(data$X_scaled)))
    colnames(known) <- vapply(data$trait_map, function(tm) tm$name, "")
    curved <- Filter(function(v) any(!known[, v] & rowSums(known) > 0), curved)
  }
  if (!is.null(weight)) {
    filled <- vapply(data$trait_map, function(tm) any(weight[tm$latent_cols] > 0), logical(1))
    curved <- setdiff(curved, vapply(data$trait_map, function(tm) tm$name, "")[filled])
  }
  if (length(curved)) {
    text <- paste0("Curved relation between traits: ", paste0("'", curved, "'", collapse = ", "),
            if (is.null(weight)) ". The" else
              ". The network did not improve these fills and has no weight there. The",
            " joint model draws straight lines, so filled values can be shifted and their ",
            "intervals too narrow where species lie outside the measured range of the other ",
            "traits. Plot these traits against the others, and try a transformation such as a log",
            if (is.null(weight)) ", or `gnn = TRUE`, a network that can learn a curve",
            ". See \"One joint model for all traits\" in ?impute.")
    warning(structure(class = c("pigauto_curve_warning", "simpleWarning", "warning", "condition"),
                      list(message = text, call = NULL)))
  }
  invisible()
}

# Traits with gaps that are curved in the other numeric traits, tested on the
# species measured for all of them. An F test of the squares, on contrasts of
# the tree with the trait's own lambda (so it is fast for large trees), at 1%
# over all the traits tested. The squares must also explain 5% of what is left.
# `either`: also traits without a gap that are curved in a trait with gaps (a regression uses these too).
.curved_traits <- function(data, tree, lambda, either = FALSE) {
  if (isTRUE(data$multi_obs)) return(character())
  tms <- Filter(function(tm) tm$type %in% c("continuous", "count", "proportion"), data$trait_map)
  # (a trait outside the joint model has no lambda)
  tms <- Filter(function(tm) colnames(data$X_scaled)[tm$latent_cols[1L]] %in% names(lambda), tms)
  if (length(tms) < 2L) return(character())
  col <- vapply(tms, function(tm) as.integer(tm$latent_cols[1L]), 1L)
  nm <- vapply(tms, function(tm) tm$name, "")
  X <- data$X_scaled
  gaps <- which(colSums(is.na(X[, col, drop = FALSE])) > 0)
  if (!length(gaps)) return(character())
  open <- gaps
  if (either) gaps <- seq_along(col)
  # One other trait at a time: tables with many gaps have few complete rows.
  p <- vapply(gaps, function(g) {
    others <- setdiff(if (g %in% open) seq_along(col) else open, g)
    min(1, vapply(others, function(o) {
      tryCatch(.curve_p(X[, col[g]], X[, col[o]], tree, lambda[[colnames(X)[col[g]]]]),
               error = function(e) 1)
    }, 0) * (length(col) - 1L))
  }, 0)
  nm[gaps][p * length(gaps) < 0.01]
}
.curve_p <- function(y, x, tree, lambda, share = 0.05) {
  ok <- which(is.finite(y) & is.finite(x))
  if (length(ok) < 20L || length(unique(x[ok])) < 5L) return(1)
  sp <- names(y)[ok]
  tr <- ape::multi2di(ape::keep.tip(tree, sp), random = FALSE)
  n <- length(tr$tip.label)
  lambda <- if (is.finite(lambda)) min(max(lambda, 0), 0.99) else 0.99
  h <- ape::node.depth.edgelength(tr)
  tip <- tr$edge[, 2L] <= n
  tr$edge.length <- ifelse(tip, h[tr$edge[, 2L]] - lambda * h[tr$edge[, 1L]],
                           lambda * tr$edge.length)
  z <- as.numeric(scale(x[ok]))
  con <- function(v) ape::pic(stats::setNames(v, sp)[tr$tip.label], tr)
  D <- cbind(con(z), con(z^2))
  r <- con(y[ok])
  if (!all(is.finite(D)) || !all(is.finite(r))) return(1)
  rss0 <- sum(stats::lm.fit(D[, 1L, drop = FALSE], r)$residuals^2)
  rss1 <- sum(stats::lm.fit(D, r)$residuals^2)
  if (!is.finite(rss1) || !(rss0 > 0) || (rss0 - rss1) < share * rss0) return(1)
  df <- length(r) - 2L
  stats::pf((rss0 - rss1) / (rss1 / df), 1, df, lower.tail = FALSE)
}

# For each trait the size of the largest clade without a measured value, when
# scattered gaps would leave such a clade in fewer than one table in 100.
.empty_groups <- function(data, tree) {
  X <- data$X_scaled
  sp <- if (isTRUE(data$multi_obs)) data$species_names[data$obs_to_species] else rownames(X)
  # Only species and gaps of the user's table: the prepared data also have a row
  # for each tip without data.
  given <- if (is.null(data$input_row_order)) rep(TRUE, nrow(X)) else !is.na(data$input_row_order)
  if (sum(tree$tip.label %in% sp[given]) < 3L) return(NULL)
  tr <- stats::reorder(ape::keep.tip(tree, tree$tip.label[tree$tip.label %in% sp[given]]), "postorder")
  n <- length(tr$tip.label); N <- n + tr$Nnode
  size <- c(rep(1, n), rep(0, tr$Nnode))
  for (e in seq_len(nrow(tr$edge))) {
    size[tr$edge[e, 1L]] <- size[tr$edge[e, 1L]] + size[tr$edge[e, 2L]]
  }
  out <- lapply(data$trait_map, function(tm) {
    if (!anyNA(X[given, tm$latent_cols[1L]])) return(NULL)
    seen <- c(tr$tip.label %in% sp[!is.na(X[, tm$latent_cols[1L]])], rep(FALSE, tr$Nnode))
    miss <- mean(!seen[seq_len(n)])
    for (e in seq_len(nrow(tr$edge))) {
      if (seen[tr$edge[e, 2L]]) seen[tr$edge[e, 1L]] <- TRUE
    }
    empty <- size[!seen]
    if (!length(empty)) return(NULL)
    big <- max(empty)
    if (big >= 5 && sum(miss^size[(n + 1L):N][size[(n + 1L):N] >= big]) < 0.01) big
  })
  names(out) <- vapply(data$trait_map, function(tm) tm$name, "")
  unlist(out)
}

# Baseline under version B: the latent fit gives every column it covers.
# Columns it does not cover (a trait with too few measured values or one class
# only) get their one-trait route; only then is the
# older code run. Returns NULL when the latent fit cannot be made.
.fit_baseline_two_part <- function(data, tree, splits, core_args, auto = FALSE,
                                   fits = 0L, covariances = NULL) {
  # Every fit starts from the same values. Starting the fit on all measured
  # cells from the one with the check cells held out would make the filled
  # values depend (in the 4th digit) on which cells the seed held out.
  lat <- .fit_baseline_latent(data, tree, splits, fits, covariances)
  if (is.null(lat) || !length(lat$cols)) return(NULL)
  p <- ncol(data$X_scaled)
  trait_names <- vapply(data$trait_map, function(tm) tm$name, character(1))
  covered <- vapply(data$trait_map, function(tm) all(tm$latent_cols %in% lat$cols), TRUE)
  if (length(lat$cols) < p) {
    out <- withCallingHandlers(do.call(.fit_baseline_core, core_args),
      pigauto_ovr_warning = function(w) {
        if (w$trait %in% trait_names[covered]) invokeRestart("muffleWarning")
      })
    out$mu[, lat$cols] <- lat$mu[, lat$cols]
    out$se[, lat$cols] <- lat$se[, lat$cols]
    out$path[covered] <- "two_part"
    if (lat$covariates) out$covariates_used[lat$cols] <- TRUE
    out$predict_method_by_trait[covered] <- "exact"
    attributes(out$lambda_per_trait)[c("lambda_block", "lambda_by_route", "joint_lambda",
                                       "ordinal_bm_lambda")] <- NULL
  } else {
    if (identical(core_args$model, "OU")) message("OU is not yet supported; using BM.")
    out <- list(mu = lat$mu, se = lat$se,
                path = stats::setNames(rep("two_part", length(trait_names)), trait_names),
                lambda_per_trait = stats::setNames(rep(NA_real_, p), colnames(data$X_scaled)),
                lambda_block = NA_real_, lambda_mode = "estimate",
                discrete_lambda = core_args$discrete_lambda[1L],
                predict_method_by_trait = stats::setNames(rep("exact", length(trait_names)),
                                                          trait_names),
                covariates_used = if (lat$covariates) rep(TRUE, p))
  }
  # Random draws around the fills keep the spread of the model itself: a wider
  # one would add noise to fills averaged over draws, and to pooled slopes.
  out$se_model <- out$se
  out$se_model[, lat$cols] <- lat$se_model[, lat$cols]
  known <- lat$latent_cols
  out$lambda_per_trait[setdiff(lat$cols, known)] <- NA_real_   # (a class that was never seen)
  out$lambda_per_trait[known] <- lat$lambda[known]
  out$lambda_block <- NA_real_
  out$predict_method_used <- if (auto) "auto" else "exact"
  if (auto) {
    # No route is chosen, so every held-out cell is free for calibration.
    out$score_val_idx <- if (is.null(splits)) integer(0) else splits$val_idx
    out$route_val_n <- stats::setNames(integer(length(trait_names)), trait_names)
    first <- vapply(data$trait_map, function(tm) as.integer(tm$latent_cols[1L]), 1L)
    out$score_val_n <- stats::setNames(
      tabulate(ceiling(out$score_val_idx / nrow(data$X_scaled)), p)[first], trait_names)
  }
  out$row_shift <- lat$row_shift
  out$row_se <- lat$row_se
  out$row_se_model <- lat$row_se_model
  out$class_shift <- lat$class_shift
  out$row_class_shift <- lat$row_class_shift
  out$row_model <- lat$row_model
  out$joint_model <- "two_part"
  out$by_row <- !is.null(data$row_spec)          # (the model for several rows per species, which the network cannot use with classes)
  out$joint_latent <- .latent_params(
    lat$fit, colnames(data$X_scaled),
    c("lambda", "mean", "prior", "converged", "n_outer", "n_iter", "score"))
  out$joint_latent$step_order <- lapply(lat$steps, `[[`, "order")
  # Species in which each pair of columns was measured: with none, the
  # non-tree covariance of the pair comes from the prior.
  seen <- !is.na(lat$fit$engine$L[, names(out$joint_latent$lambda), drop = FALSE])
  # (the model for the rows does not keep the values in its fit: from the table)
  out$joint_latent$pair_counts <- if (!is.null(data$row_spec)) {
    cm <- .composition_in(data, splits)
    X <- if (is.null(cm)) data$X_scaled else cm$data$X_scaled
    if (is.null(cm)) X[c(splits$val_idx, splits$test_idx)] <- NA
    trait_map <- if (is.null(cm)) data$trait_map else cm$data$trait_map
    .rt_pair_counts(.step_columns(X, trait_map)[, colnames(seen), drop = FALSE], data)
  } else crossprod(seen)
  # A zero-inflated count can have one of its two parts in the model.
  part <- vapply(data$trait_map, function(tm) {
    if (tm$type != "zi_count" || sum(tm$latent_cols %in% lat$cols) != 1L) return("")
    c("the chance of a zero", "the size")[tm$latent_cols %in% lat$cols]
  }, "")
  out$joint_latent$traits_not_in_model <- unname(trait_names[!covered & part == ""])
  out$joint_latent$zi_part <- stats::setNames(part, trait_names)[part != ""]
  out
}

# For every tip the shared path with all tips (first column), and the same
# weighted by each column of Y: the tree covariance times (1, Y), without making
# that matrix. Two tips have the same only when they can change places.
.tree_place <- function(top, Y) {
  n <- top$n_tip; N <- length(top$child) + 1L
  sums <- matrix(0, N, ncol(Y) + 1L); sums[seq_len(n), ] <- cbind(1, Y)
  for (e in rev(seq_along(top$child))) {
    sums[top$parent[e], ] <- sums[top$parent[e], ] + sums[top$child[e], ]
  }
  path <- matrix(0, N, ncol(sums))
  for (e in seq_along(top$child)) {
    path[top$child[e], ] <- path[top$parent[e], ] + top$edge_length[e] * sums[top$child[e], ]
  }
  path[seq_len(n), , drop = FALSE]
}
