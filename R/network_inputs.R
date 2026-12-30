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

# A column as terms for a smooth curve (up to the 4th power of its normal scores), or as it is with few different values.
.curve_terms <- function(x) {
  if (length(unique(x)) < 6L) return(cbind(x))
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
#' Each other trait and each covariate is tested by itself, with a curve, and each pair by its product, for traits that
#' depend on two columns only together.
#' @param Y Matrix from `.baseline_misses()`, NA where it may not be used.
#' @param X Values of all candidates. @param seen Which of them may be read. @param of Candidate number of each column of X.
#' @return Logical, one for each candidate.
#' @noRd
.useful_columns <- function(Y, X, seen, of, skip, level = 0.1, level_pairs = 0.05) {
  k <- max(of); use <- logical(k); found <- rep(1, k); rows <- rowSums(is.finite(Y)) > 0L
  Y[!is.finite(Y)] <- NA
  test <- setdiff(seq_len(k), skip); score <- matrix(NA_real_, nrow(X), k)
  for (s in test) {
    cols <- which(of == s); ok <- rows & rowSums(!seen[, cols, drop = FALSE]) == 0L
    ok <- ok & stats::complete.cases(Y)
    if (sum(ok) < 20L) next
    x <- X[ok, cols, drop = FALSE]
    found[s] <- .explains(Y[ok, , drop = FALSE], if (length(cols) == 1L) .curve_terms(x[, 1L]) else x)
    v <- X[, cols[1L]]; v[!seen[, cols[1L]]] <- NA
    score[, s] <- stats::qnorm((rank(v, na.last = "keep") - 0.5) / sum(!is.na(v)))
  }
  # (at most about a tenth of the chosen columns are expected to be useless: Benjamini and Hochberg's rule)
  use[test] <- stats::p.adjust(found[test], "BH") < level
  if (length(test) > 1L && level_pairs > 0) {
    pairs <- utils::combn(test, 2L)
    for (m in seq_len(ncol(pairs))) {
      a <- score[, pairs[1L, m]]; b <- score[, pairs[2L, m]]
      ok <- rows & !is.na(a) & !is.na(b) & stats::complete.cases(Y)
      if (sum(ok) < 20L || all(use[pairs[, m]])) next
      if (.explains(Y[ok, , drop = FALSE], a[ok] * b[ok], cbind(a[ok], b[ok], a[ok]^2, b[ok]^2)) < level_pairs / ncol(pairs)) use[pairs[, m]] <- TRUE
    }
  }
  use
}

# Joins small networks, one for each trait, into one ColumnGraphNet that gives the same answers: its hidden units are theirs side
# by side, and what a network does not read or answer has weight 0. `parts` has NULL for a trait without a network in this fold.
.join_nets <- function(parts, reads, reads_cov, own, p, n_cov, width, dropout, device) {
  big <- ColumnGraphNet(input_dim = p, hidden_dim = as.integer(width * length(parts)), n_user_cov = n_cov, dropout = dropout)
  get <- function(x) as.matrix(x$cpu()); W1 <- matrix(0, width * length(parts), 2L * p + n_cov); B1 <- numeric(nrow(W1))
  W2 <- matrix(0, nrow(W1), nrow(W1)); B2 <- numeric(nrow(W1)); W3 <- matrix(0, p, nrow(W1)); B3 <- numeric(p)
  for (j in seq_along(parts)) if (!is.null(parts[[j]])) {
    net <- parts[[j]]; at <- (j - 1L) * width + seq_len(width); inp <- c(reads[[j]], reads[[j]], reads_cov[[j]]); out <- own[[j]]
    W1[at, inp] <- get(net$enc1$weight)[, inp, drop = FALSE]; B1[at] <- as.numeric(net$enc1$bias$cpu())
    W2[at, at] <- get(net$enc2$weight); B2[at] <- as.numeric(net$enc2$bias$cpu())
    W3[out, at] <- get(net$column_out$weight)[out, , drop = FALSE]; B3[out] <- as.numeric(net$column_out$bias$cpu())[out]
  }
  put <- function(par, v) par$copy_(torch::torch_tensor(v, dtype = torch::torch_float()))
  torch::with_no_grad({
    put(big$enc1$weight, W1); put(big$enc1$bias, B1); put(big$enc2$weight, W2); put(big$enc2$bias, B2)
    put(big$column_out$weight, W3); put(big$column_out$bias, B3)
  })
  big$to(device = device)
}

#' One small network for each fold and trait, and what it reads
#'
#' The choice for fold k uses only the cells network k is trained on, so the predictions in fold k stay honest.
#' @return List: `nets`, and for each `can_hide`, `seen` (as for `.train_column_nets()`) and `reads_cov`;
#'   `table` (folds x traits x candidates, what was chosen) and `join()`, which gives one network for each fold.
#' @noRd
.own_networks <- function(new_model, t_X, t_loss, t_mu, can_hide, seen, trait_map, t_covariates) {
  X <- as.matrix(t_X$cpu()); truth <- as.matrix(t_loss$cpu()); mu <- as.matrix(t_mu$cpu()); n <- nrow(X); p <- ncol(X)
  C <- if (!is.null(t_covariates)) as.matrix(t_covariates$cpu()); n_cov <- NCOL(C) * !is.null(C); traits <- length(trait_map)
  of <- integer(p); for (j in seq_len(traits)) of[trait_map[[j]]$latent_cols] <- j
  candidates <- cbind(X, C); of_all <- c(of, traits + seq_len(n_cov))
  known <- c(vapply(trait_map, function(tm) tm$name %||% "", ""), colnames(C) %||% rep("", n_cov))
  chosen <- array(FALSE, c(length(seen), traits, traits + n_cov), list(NULL, known[seq_len(traits)], known))
  for (k in seq_along(seen)) for (j in seq_len(traits)) {
    lc <- trait_map[[j]]$latent_cols; cells <- can_hide[[k]][, lc, drop = FALSE]
    Y <- .baseline_misses(truth[, lc, drop = FALSE], mu[, lc, drop = FALSE], trait_map[[j]])
    Y[!cells] <- NA
    if (ncol(Y) > 1L && trait_map[[j]]$type == "zi_count") {
      # (the size is empty where the count is 0, so the two parts are tested one by one)
      for (part in 1:2) chosen[k, j, ] <- chosen[k, j, ] | .useful_columns(Y[, part, drop = FALSE], candidates, cbind(seen[[k]], matrix(TRUE, n, n_cov)), of_all, j)
    } else {
      chosen[k, j, ] <- .useful_columns(Y, candidates, cbind(seen[[k]], matrix(TRUE, n, n_cov)), of_all, j)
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
