# Which columns each network reads. -------------------------------------------------------
#
# One network for all traits reads every column, and with few species it cannot learn to leave out
# those that say nothing. So each trait gets its own small network, which reads only the columns that
# help to explain what the baseline missed. A trait for which no column helps gets no network.

# What the baseline missed, on the scale of the loss: n x (latent columns of the trait).
.baseline_misses <- function(truth, mu, tm) {
  switch(tm$type,
    binary = truth - stats::plogis(mu),
    categorical = { e <- exp(mu - apply(mu, 1L, max)); truth - e / rowSums(e) },
    zi_count = cbind(truth[, 1L] - stats::plogis(mu[, 1L]), truth[, 2L] - mu[, 2L]),
    truth - mu)
}

# A column as terms for a smooth curve: up to the 4th power of its normal scores, or one term fewer than it has different values.
.curve_terms <- function(x) {
  k <- length(unique(x))
  if (k < 6L) return(outer((x - mean(x)) / max(stats::sd(x), 1e-12), seq_len(max(k - 1L, 1L)), `^`))
  z <- stats::qnorm((rank(x) - 0.5) / length(x))
  cbind(z, z^2, z^3, z^4)
}

# Smallest p-value of the F tests that the columns of B explain those of Y beyond the columns of A (and a constant).
.explains <- function(Y, B, A = NULL) {
  q0 <- qr(cbind(rep(1, nrow(Y)), A)); q1 <- qr(cbind(1, A, B))
  df1 <- q1$rank - q0$rank; df2 <- nrow(Y) - q1$rank
  if (df1 < 1L || df2 < 10L) return(1)
  r0 <- colSums(qr.resid(q0, Y)^2); r1 <- colSums(qr.resid(q1, Y)^2)
  p <- stats::pf((r0 - r1) / df1 / (r1 / df2), df1, df2, lower.tail = FALSE)
  min(1, min(p[is.finite(p)], 1) * ncol(Y))
}

#' Columns that help to explain what the baseline missed in one trait
#'
#' Each other trait and each covariate is tested by itself, with a curve and by whether it was measured, and each pair of
#' columns by its product, for traits that depend on two columns only together.
#' @param Y Matrix from `.baseline_misses()`, NA where it may not be used.
#' @param X Values of all candidates. @param seen Which of them may be read. @param of Candidate number of each column of X.
#' @param empty Which values of X are known to be missing (and not only kept from this network).
#' @param most Products are tried for at most this many columns, those with the smallest p-values for the mean or the spread.
#' @return Logical, one for each candidate.
#' @noRd
.useful_columns <- function(Y, X, seen, of, skip, level = 0.1, level_pairs = 0.05, empty = NULL, most = 30L) {
  k <- max(of); use <- logical(k); Y[!is.finite(Y)] <- NA
  rows <- stats::complete.cases(Y); test <- setdiff(seq_len(k), skip); found <- rep(1, k)
  if (sum(rows) < 20L || !length(test)) return(use)
  # With one candidate there is nothing to choose, and with few rows the test would miss some curves.
  if (length(test) == 1L) { use[test] <- TRUE; return(use) }
  spread <- apply(Y, 2L, function(y) abs(y - mean(y, na.rm = TRUE)))
  score <- matrix(NA_real_, nrow(X), ncol(X)); hint <- rep(1, ncol(X))
  for (s in test) {
    cols <- which(of == s); p <- numeric()
    # Columns measured in the same rows are tested together. The size of a zero-heavy count is empty where the count is 0, so
    # it is tested apart from the zeros.
    together <- vapply(cols, function(j) match(TRUE, vapply(cols, function(i) identical(seen[, i], seen[, j]), NA)), 1L)
    for (g in split(cols, together)) {
      ok <- rows & seen[, g[1L]]
      if (sum(ok) < 20L) next
      p <- c(p, .explains(Y[ok, , drop = FALSE], if (length(g) == 1L) .curve_terms(X[ok, g]) else X[ok, g, drop = FALSE]))
      for (j in g) {
        score[ok, j] <- if (length(unique(X[ok, j])) < 3L) X[ok, j] - mean(X[ok, j]) else stats::qnorm((rank(X[ok, j]) - 0.5) / sum(ok))
        hint[j] <- min(p[length(p)], .explains(spread[ok, , drop = FALSE], cbind(score[ok, j], score[ok, j]^2)))
      }
    }
    if (!is.null(empty)) for (g in cols[!duplicated(together)]) {
      ok <- rows & (seen[, g] | empty[, g]); flag <- empty[ok, g]
      if (min(sum(flag), sum(!flag)) >= 10L) p <- c(p, .explains(Y[ok, , drop = FALSE], cbind(flag + 0)))
    }
    if (length(p)) found[s] <- min(1, min(p) * length(p))
  }
  # (Benjamini and Hochberg's rule: with well-behaved misses about a tenth of the chosen columns are useless, with those of
  # rare classes more. The weight of the network, set with other cells, decides whether what it learned is used.)
  use[test] <- stats::p.adjust(found[test], "BH") < level
  able <- which(of %in% test & colSums(!is.na(score)) > 0L)
  if (level_pairs > 0 && length(unique(of[able])) > 1L) {
    all_pairs <- choose(length(able), 2L) - sum(choose(table(of[able]), 2L))
    if (length(able) > most) able <- sort(able[order(hint[able])[seq_len(most)]])
    pairs <- utils::combn(able, 2L); pairs <- pairs[, of[pairs[1L, ]] != of[pairs[2L, ]], drop = FALSE]
    for (m in seq_len(ncol(pairs))) {
      two <- of[pairs[, m]]; a <- score[, pairs[1L, m]]; b <- score[, pairs[2L, m]]
      ok <- rows & !is.na(a) & !is.na(b)
      if (sum(ok) < 20L || all(use[two])) next
      if (.explains(Y[ok, , drop = FALSE], a[ok] * b[ok], cbind(a[ok], b[ok], a[ok]^2, b[ok]^2)) < level_pairs / all_pairs) use[two] <- TRUE
    }
  }
  use
}

# Joins small networks, one for each trait, into one ColumnGraphNet that gives the same answers: its hidden units are theirs side
# by side (`blocks`), and what a network does not read or answer has weight 0. `parts` has NULL for a trait without a network
# in this fold.
.join_nets <- function(parts, reads, reads_cov, own, p, n_cov, width, dropout, device) {
  J <- length(parts)
  big <- ColumnGraphNet(input_dim = p, hidden_dim = as.integer(width * J), n_user_cov = n_cov, dropout = dropout, blocks = J)
  get <- function(x) as.matrix(x$cpu()); W1 <- matrix(0, width * J, 2L * p + n_cov); B1 <- numeric(nrow(W1))
  W2 <- array(0, c(J, width, width)); B2 <- matrix(0, J, width); W3 <- matrix(0, p, nrow(W1)); B3 <- numeric(p)
  for (j in seq_along(parts)) if (!is.null(parts[[j]])) {
    net <- parts[[j]]; at <- (j - 1L) * width + seq_len(width); inp <- c(reads[[j]], reads[[j]], reads_cov[[j]]); out <- own[[j]]
    W1[at, inp] <- get(net$enc1$weight)[, inp, drop = FALSE]; B1[at] <- as.numeric(net$enc1$bias$cpu())
    W2[j, , ] <- get(net$enc2$weight); B2[j, ] <- as.numeric(net$enc2$bias$cpu())
    W3[out, at] <- get(net$column_out$weight)[out, , drop = FALSE]; B3[out] <- as.numeric(net$column_out$bias$cpu())[out]
  }
  put <- function(par, v) par$copy_(torch::torch_tensor(v, dtype = torch::torch_float()))
  torch::with_no_grad({
    put(big$enc1$weight, W1); put(big$enc1$bias, B1); put(big$enc2$weight, if (J > 1L) W2 else W2[1L, , ]); put(big$enc2$bias, if (J > 1L) B2 else B2[1L, ])
    put(big$column_out$weight, W3); put(big$column_out$bias, B3)
  })
  big$to(device = device)
}

#' One small network for each fold and trait, and what it reads
#'
#' The choice for fold k uses only the cells network k is trained on, so the predictions in fold k stay honest.
#' @param empty Logical matrix, the cells without a value. @param covariate_names Names for `table`.
#' @return List: `nets`, and for each `can_hide`, `seen` (as for `.train_column_nets()`) and `reads_cov`;
#'   `table` (folds x traits x candidates, what was chosen) and `join()`, which gives one network for each fold.
#' @noRd
# Which cells are empty, as far as one fold may know. The size of a zero-heavy count is also empty where the count is 0, and
# that gives the value away, so it only counts as empty where the fold may read the count, or where the count was not measured.
.empty_for <- function(empty, seen, trait_map) {
  for (tm in trait_map) if (identical(tm$type, "zi_count")) {
    zero <- tm$latent_cols[1L]; size <- tm$latent_cols[2L]
    empty[, size] <- empty[, zero] | (seen[, zero] & empty[, size])
  }
  empty
}

.own_networks <- function(new_model, t_X, t_loss, t_mu, can_hide, seen, trait_map, t_covariates, empty = NULL, covariate_names = NULL) {
  X <- as.matrix(t_X$cpu()); truth <- as.matrix(t_loss$cpu()); mu <- as.matrix(t_mu$cpu()); n <- nrow(X); p <- ncol(X)
  C <- if (!is.null(t_covariates)) as.matrix(t_covariates$cpu()); n_cov <- NCOL(C) * !is.null(C); traits <- length(trait_map)
  of <- integer(p); for (j in seq_len(traits)) of[trait_map[[j]]$latent_cols] <- j
  candidates <- cbind(X, C); of_all <- c(of, traits + seq_len(n_cov))
  known <- c(vapply(trait_map, function(tm) tm$name %||% "", ""), covariate_names %||% rep("", n_cov))
  chosen <- array(FALSE, c(length(seen), traits, traits + n_cov), list(NULL, known[seq_len(traits)], known))
  always <- matrix(TRUE, n, n_cov)
  for (k in seq_along(seen)) for (j in seq_len(traits)) {
    gone <- if (!is.null(empty)) cbind(.empty_for(empty, seen[[k]], trait_map), !always)
    lc <- trait_map[[j]]$latent_cols; cells <- can_hide[[k]][, lc, drop = FALSE]
    Y <- .baseline_misses(truth[, lc, drop = FALSE], mu[, lc, drop = FALSE], trait_map[[j]])
    Y[!cells] <- NA
    # (the size of a zero-heavy count is empty where the count is 0, so its two parts are tested one by one)
    parts <- if (identical(trait_map[[j]]$type, "zi_count")) seq_len(ncol(Y)) else list(seq_len(ncol(Y)))
    for (part in parts) {
      chosen[k, j, ] <- chosen[k, j, ] | .useful_columns(Y[, part, drop = FALSE], candidates, cbind(seen[[k]], always), of_all, j,
                                                         level = 0.1 / length(parts), level_pairs = 0.05 / length(parts), empty = gone)
    }
  }
  jobs <- which(apply(chosen, 1:2, any), arr.ind = TRUE); active <- sort(unique(jobs[, 2L]))
  reads <- lapply(seq_len(nrow(jobs)), function(m) which(chosen[jobs[m, 1L], jobs[m, 2L], of]))
  reads_cov <- lapply(seq_len(nrow(jobs)), function(m) chosen[jobs[m, 1L], jobs[m, 2L], -seq_len(traits)])
  own_cols <- function(j) trait_map[[j]]$latent_cols
  only <- function(M, cols) { M[, setdiff(seq_len(p), cols)] <- FALSE; M }
  nets <- lapply(reads, function(x) new_model())
  list(nets = nets, table = chosen, reads_cov = reads_cov,
       can_hide = lapply(seq_len(nrow(jobs)), function(m) only(can_hide[[jobs[m, 1L]]], own_cols(jobs[m, 2L]))),
       seen = lapply(seq_len(nrow(jobs)), function(m) only(seen[[jobs[m, 1L]]], reads[[m]])),
       join = function(p, device) lapply(seq_along(seen), function(k) {
         if (!length(active)) return(new_model())
         m <- vapply(active, function(j) match(TRUE, jobs[, 1L] == k & jobs[, 2L] == j), 1L)
         width <- nets[[1L]]$enc2$weight$size(1)
         .join_nets(lapply(m, function(i) if (!is.na(i)) nets[[i]]), lapply(m, function(i) if (!is.na(i)) seq_len(p) %in% reads[[i]]),
                    lapply(m, function(i) if (!is.na(i)) reads_cov[[i]]), lapply(active, own_cols), p, n_cov, width, nets[[1L]]$drop$p, device)
       }))
}
