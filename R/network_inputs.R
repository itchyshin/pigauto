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

# The columns of A (and a constant) taken out of Y, so that many sets of columns can be tested against the same A.
.given <- function(Y, A = NULL) {
  q <- qr(cbind(rep(1, nrow(Y)), A)); Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  list(q = q, left = qr.resid(q, Y), leverage = rowSums(Q^2), rank = q$rank)
}

# Smallest p-value of the F tests that the columns of B explain those of Y beyond the columns of A (and a constant).
# `robust` asks for a second test (Wald, with HC3 variances), which stays right when the spread of Y depends on the columns; the larger
# of the first p-value and a tenth of the second counts: a column missed costs more than a useless one read. It takes longer, so it is
# only done where the first p-value is below `robust`.
.explains <- function(Y, B, A = NULL, given = .given(Y, A), robust = 0) {
  B <- as.matrix(B); size <- sqrt(colSums((B - rep(colMeans(B), each = nrow(B)))^2)); R <- qr.resid(given$q, B)
  # (a constant column leaves only rounding error, which must not count as a column)
  keep <- sqrt(colSums(R^2)) > pmax(1e-7 * size, 1e-10 * sqrt(colSums(B^2)), 1e-19); if (!any(keep)) return(1)
  R <- R[, keep, drop = FALSE]; q <- qr(R / rep(sqrt(colSums(R^2)), each = nrow(R)))
  df1 <- q$rank; df2 <- nrow(Y) - given$rank - df1
  if (df1 < 1L || df2 < 10L) return(1)
  Q <- qr.Q(q)[, seq_len(df1), drop = FALSE]; b <- crossprod(Q, given$left); r1 <- pmax(colSums(given$left^2) - colSums(b^2), 0)
  p <- stats::pf(colSums(b^2) / df1 / (r1 / df2), df1, df2, lower.tail = FALSE)
  out <- min(1, min(p[is.finite(p)], 1) * ncol(Y))
  if (out >= robust) return(out)
  e <- (given$left - Q %*% b) / (1 - pmin(given$leverage + rowSums(Q^2), 0.99))
  p <- vapply(seq_len(ncol(Y)), function(j) {
    w <- tryCatch(sum(b[, j] * solve(crossprod(Q * e[, j]), b[, j])) / df1, error = function(err) NA_real_)
    stats::pf(w, df1, df2, lower.tail = FALSE)
  }, 0)
  max(out, min(1, min(p[is.finite(p)], 1) * ncol(Y)) / 10)
}

#' Columns that help to explain what the baseline missed in one trait
#'
#' Each other trait and each covariate is tested by itself, with a curve and by whether it was measured. Some columns matter only
#' together with others, so more tests follow: each pair of columns (`level_pairs`) and the products of three (`level_triples`), each column left after the curves of those already
#' found are taken out (`level_steps`; also by whether those curves differ where the column is missing), and the direction in which all columns vary together (`level_shared`), for a cause that shows a little
#' in many columns.
#' @param Y Matrix from `.baseline_misses()`, NA where it may not be used.
#' @param X Values of all candidates. @param seen Which of them may be read. @param of Candidate number of each column of X.
#' @param empty Which values of X are known to be missing (and not only kept from this network).
#' @param most Pairs are tried for at most this many candidates (products of three for 8), those with the smallest p-values for the mean or the spread.
#' @param few If no candidate is found and there are at most this many, all are read: with few species the tests can miss what a
#'   network finds, and the weight of the network, set with other cells, closes when it finds nothing.
#' @return Logical, one for each candidate.
#' @noRd
.useful_columns <- function(Y, X, seen, of, skip, level = 0.1, level_pairs = 0.05, empty = NULL, most = 30L, level_steps = 0.05, level_shared = 0.02,
                            level_triples = 0.05, most_rows = 3000L, few = 0L) {
  k <- max(of); use <- logical(k); Y[!is.finite(Y)] <- NA
  rows <- stats::complete.cases(Y); test <- setdiff(seq_len(k), skip); found <- rep(1, k)
  if (sum(rows) < 20L || !length(test)) return(use)
  # With one candidate there is nothing to choose, and with few rows the test would miss some curves.
  if (length(test) == 1L) { use[test] <- TRUE; return(use) }
  spread <- apply(Y, 2L, function(y) abs(y - mean(y, na.rm = TRUE)))
  score <- matrix(NA_real_, nrow(X), ncol(X)); hint <- rep(1, k)
  for (s in test) {
    cols <- which(of == s); p <- numeric()
    # Columns measured in the same rows are tested together. The size of a zero-heavy count is empty where the count is 0, so
    # it is tested apart from the zeros.
    together <- vapply(cols, function(j) match(TRUE, vapply(cols, function(i) identical(seen[, i], seen[, j]), NA)), 1L)
    for (g in split(cols, together)) {
      ok <- rows & seen[, g[1L]]
      if (sum(ok) < 20L) next
      p <- c(p, .explains(Y[ok, , drop = FALSE], if (length(g) == 1L) .curve_terms(X[ok, g]) else X[ok, g, drop = FALSE]))
      for (j in g) score[ok, j] <- if (length(unique(X[ok, j])) < 3L) X[ok, j] - mean(X[ok, j]) else stats::qnorm((rank(X[ok, j]) - 0.5) / sum(ok))
      hint[s] <- min(hint[s], p[length(p)], .explains(spread[ok, , drop = FALSE], cbind(score[ok, g], score[ok, g]^2)))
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
  # (the tests below take long with many rows, and 3,000 are enough to find an effect worth learning)
  if (sum(rows) > most_rows) { at <- which(rows); rows[-at[round(seq(1, length(at), length.out = most_rows))]] <- FALSE }
  # Each candidate as terms (0 where it is not known): `curve` for a smooth curve, `bend` for its products with others, `line` for straight products.
  able <- test[vapply(test, function(s) !all(is.na(score[, which(of == s)[1L]])), NA)]; terms <- vector("list", k)
  for (s in able) {
    cols <- which(of == s & colSums(!is.na(score)) > 0L)
    parts <- lapply(cols, function(j) { z <- score[, j]; two <- length(unique(z[!is.na(z)])) < 3L; z[is.na(z)] <- 0; if (two) cbind(z) else cbind(z, z^2, z^3, z^4) })
    pick <- function(m) do.call(cbind, lapply(parts, function(z) z[, seq_len(min(m, ncol(z))), drop = FALSE]))
    terms[[s]] <- list(known = !is.na(score[, cols[1L]]), gone = if (!is.null(empty)) empty[, cols[1L]] & is.na(score[, cols[1L]]), curve = pick(4L), bend = pick(2L), line = pick(1L))
  }
  # Factors with many classes have very many products: too many to test with these rows, and very slow.
  fits <- function(products, ok, others = 0L) products <= sum(ok) / 2 && products + others <= 200L
  times <- function(a, b, ok) do.call(cbind, lapply(seq_len(ncol(a)), function(j) a[ok, j] * b[ok, , drop = FALSE]))
  if (length(able) > 1L && max(level_pairs, level_triples) > 0) {
    top <- sort(able[order(hint[able])[seq_len(min(most, length(able)))]])
    if (level_pairs > 0) {
      limit <- level_pairs / choose(length(able), 2L) / 2; pairs <- utils::combn(top, 2L)
      for (m in seq_len(ncol(pairs))) {
        two <- pairs[, m]; a <- terms[[two[1L]]]; b <- terms[[two[2L]]]; ok <- rows & a$known & b$known
        if (sum(ok) < 20L || all(use[two]) || !fits(ncol(a$line) * ncol(b$line), ok)) next
        y <- Y[ok, , drop = FALSE]; rest <- .given(y, cbind(a$curve, b$curve)[ok, , drop = FALSE])
        if (.explains(y, times(a$line, b$line, ok), given = rest, robust = limit) < limit ||
            (fits(ncol(a$bend) * ncol(b$bend), ok) && .explains(y, times(a$bend, b$bend, ok), given = rest, robust = limit) < limit)) use[two] <- TRUE
      }
    }
    if (level_triples > 0 && length(top) > 2L) {
      top <- top[order(hint[top])[seq_len(min(8L, length(top)))]]; threes <- utils::combn(top, 3L); limit <- level_triples / ncol(threes)
      for (m in seq_len(ncol(threes))) {
        a <- terms[[threes[1L, m]]]; b <- terms[[threes[2L, m]]]; d <- terms[[threes[3L, m]]]; ok <- rows & a$known & b$known & d$known
        if (sum(ok) < 20L || all(use[threes[, m]])) next
        la <- ncol(a$line); lb <- ncol(b$line); ld <- ncol(d$line)
        if (!fits(la * lb * ld, ok, ncol(a$bend) + ncol(b$bend) + ncol(d$bend) + la * lb + la * ld + lb * ld)) next
        ab <- times(a$line, b$line, ok); y <- Y[ok, , drop = FALSE]
        rest <- .given(y, cbind(a$bend[ok, , drop = FALSE], b$bend[ok, , drop = FALSE], d$bend[ok, , drop = FALSE], ab, times(a$line, d$line, ok), times(b$line, d$line, ok)))
        if (.explains(y, times(ab, d$line[ok, , drop = FALSE], TRUE), given = rest, robust = limit) < limit) use[threes[, m]] <- TRUE
      }
    }
  }
  if (level_steps > 0) use <- .more_columns(Y, terms, able, use, found, rows, times, fits, level_steps, level_shared)
  if (!any(use) && length(test) <= few) use[test] <- TRUE
  use
}

# A strong column can hide a weaker one, and some columns matter only where another one has a certain value. So, once some columns
# are found, their curves and products are taken out and the others are tested again: by a curve of their own, and by how they change the
# effect of each column found. This is repeated until nothing is added. Last comes the direction shared by all columns.
.more_columns <- function(Y, terms, able, use, found, rows, times, fits, level, level_shared, rounds = 5L) {
  strongest <- function() {
    known <- able[use[able]]; known <- known[order(found[known])]
    terms[known[seq_len(min(length(known), max(1L, sum(rows) %/% 25L), 8L))]]   # (so that the test keeps enough rows)
  }
  taken_out <- function(base) {
    A <- do.call(cbind, lapply(base, function(b) cbind(b$curve, !b$known + 0)))
    # what the strongest columns do together is taken out too; left in, it would make useless columns look useful
    for (m in if (length(base) > 1L) seq_len(ncol(two <- utils::combn(length(base), 2L)))) {
      b1 <- base[[two[1L, m]]]$bend; b2 <- base[[two[2L, m]]]$bend
      if (ncol(A) + ncol(b1) * ncol(b2) > min(sum(rows) / 4, 100)) next
      A <- cbind(A, times(b1, b2, TRUE))
    }
    A
  }
  for (round in seq_len(rounds)) {
    left <- able[!use[able]]; base <- strongest(); if (!length(base) || !length(left)) break
    A <- taken_out(base); p <- rep(1, length(left)); all_rows <- NULL
    for (i in seq_along(left)) {
      new <- terms[[left[i]]]; ok <- rows & new$known
      if (sum(ok) < 20L) next
      y <- Y[ok, , drop = FALSE]
      rest <- if (!identical(ok, rows)) .given(y, A[ok, , drop = FALSE]) else all_rows <- all_rows %||% .given(y, A[ok, , drop = FALSE])
      each <- .explains(y, new$curve[ok, , drop = FALSE], given = rest)
      rest <- .given(y, cbind(A, new$curve)[ok, , drop = FALSE])
      each <- c(each, vapply(base, function(b) if (fits(ncol(b$bend) * ncol(new$line), ok)) .explains(y, times(b$bend, new$line, ok), given = rest, robust = level) else 1, 0))
      # A trait with gaps also matters by where it is missing: there the baseline could not use it, so it missed more of what
      # the columns found explain.
      either <- rows & (new$known | new$gone %||% FALSE); flag <- !new$known[either] + 0
      if (min(sum(flag), sum(!flag)) >= 10L) {
        y <- Y[either, , drop = FALSE]; rest <- .given(y, cbind(A[either, , drop = FALSE], flag))
        each <- c(each, vapply(base, function(b) if (fits(ncol(b$curve), either)) .explains(y, b$curve[either, , drop = FALSE] * flag, given = rest, robust = level) else 1, 0))
      }
      p[i] <- min(1, min(each) * length(each))
    }
    add <- left[stats::p.adjust(p, "BH") < level]; if (!length(add)) break
    use[add] <- TRUE; found[add] <- p[match(add, left)]
  }
  left <- able[!use[able]]
  if (level_shared > 0 && length(left) > 2L) {
    Z <- do.call(cbind, lapply(terms[able], `[[`, "line")); of <- rep(able, vapply(terms[able], function(b) ncol(b$line), 1L))
    keep <- apply(Z[rows, , drop = FALSE], 2L, stats::sd) > 1e-8; if (sum(keep) < 2L) return(use)
    Z <- scale(Z[, keep, drop = FALSE]); of <- of[keep]
    shared <- drop(Z %*% eigen(crossprod(Z), symmetric = TRUE)$vectors[, 1L]); base <- strongest(); y <- Y[rows, , drop = FALSE]
    if (.explains(y, .curve_terms(shared)[rows, , drop = FALSE], if (length(base)) taken_out(base)[rows, , drop = FALSE], robust = level_shared) < level_shared) {
      use[of[abs(stats::cor(Z, shared)) > 0.3]] <- TRUE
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

.own_networks <- function(new_model, t_X, t_loss, t_mu, can_hide, seen, trait_map, t_covariates, empty = NULL, covariate_names = NULL,
                          covariate_block = NULL) {
  X <- as.matrix(t_X$cpu()); truth <- as.matrix(t_loss$cpu()); mu <- as.matrix(t_mu$cpu()); n <- nrow(X); p <- ncol(X)
  C <- if (!is.null(t_covariates)) as.matrix(t_covariates$cpu()); n_cov <- NCOL(C) * !is.null(C); traits <- length(trait_map)
  of <- integer(p); for (j in seq_len(traits)) of[trait_map[[j]]$latent_cols] <- j
  # (the columns of one factor are one candidate: its classes matter together)
  block <- if (length(covariate_block) == n_cov) match(covariate_block, unique(covariate_block)) else seq_len(n_cov)
  candidates <- cbind(X, C); of_all <- c(of, traits + block)
  known <- c(vapply(trait_map, function(tm) tm$name %||% "", ""), covariate_names %||% rep("", n_cov)); known[nzchar(known)] <- make.unique(known[nzchar(known)])   # (a covariate can have the name of a trait)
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
      use <- .useful_columns(Y[, part, drop = FALSE], candidates, cbind(seen[[k]], always), of_all, j,
                             level = 0.1 / length(parts), level_pairs = 0.05 / length(parts), empty = gone,
                             level_steps = 0.05 / length(parts), level_shared = 0.02 / length(parts), level_triples = 0.05 / length(parts), few = 8L)
      chosen[k, j, ] <- chosen[k, j, ] | use[c(seq_len(traits), traits + block)]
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
