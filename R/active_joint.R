# Scores of suggest_next_observation() from the fitted joint model.
#
# In that model (R/tree_reml2.R) the latent values of the gaps have, given all measured cells, a normal distribution
# with a covariance P that does not depend on the values. Measuring gap s takes P[, s] P[s, s]^-1 P[s, ] away
# from P. One pass along the tree gives P[, s] / P[s, s]: with 0 in every measured cell and 1 in s, the fills are just that.
# So there is no table of all pairs of species, and the lambda of each trait, the links between traits, the covariates, the
# uncertainty of the means and the information in classes are all in the score.
#
# A class or a zero-heavy count tells less about its latent value than a measurement does. On average it takes a share `rho` of
# the reduction away (for a class: the variance between the means of its cut normal distributions, over the whole), which is what
# a measurement with error variance P[s, s] (1 / rho - 1) does.

# The joint model of a result with the pieces for the scores, or NULL when the result does not have it (with a
# message when that is not what the user chose).
.active_joint <- function(result) {
  data <- result$data; base <- result$fit$baseline_full %||% result$fit$baseline
  if (!identical(base$joint_model, "two_part") || is.null(result$tree)) return(NULL)
  if (!is.null(data$row_spec)) {
    message("The scores are the older ones, for one trait at a time: the model with `row_group` or `species_slopes` has none of its own.")
    return(NULL)
  }
  cm <- .composition_in(data)
  lat <- tryCatch(suppressMessages(suppressWarnings(.fit_baseline_latent(
    if (is.null(cm)) data else cm$data, result$tree, NULL, 0L, base$joint_latent[c("Sigma_phy", "Sigma_res", "step_order")]))),
    error = function(e) NULL)
  if (is.null(lat)) {
    warning("The fitted model could not be used again, so the scores are the older ones, for one trait at a time.", call. = FALSE)
    return(NULL)
  }
  en <- lat$fit$engine; m <- en$mats(en$par)
  run <- function(y, nz = en$noise) en$pass(m$A, m$Sr, TRUE, y = y, nz = nz)
  now <- run(en$Y)
  n <- nrow(en$Y); K <- ncol(en$Y); ord <- en$ord
  zero <- en$Y; zero[!en$hidden] <- 0
  # P[, (i, j)] as a matrix, species x columns.
  column <- function(i, j) {
    y <- zero; y[i, j] <- 1
    run(y)$mu * now$var[i, j]
  }
  # P b, for b in the hidden cells: a cell with error variance `big` and value `big` b adds b to the linear part.
  times <- function(b) {
    big <- 1e8; y <- zero; nz <- en$noise
    y[en$hidden] <- big * b[en$hidden]; nz[en$hidden] <- big
    run(y, nz)$mu
  }
  trait_map <- if (is.null(cm)) data$trait_map else cm$data$trait_map
  # Columns of the fit that belong to each trait of the table; NULL when the fit does not have it. A class step with too few
  # species for the fit is left out (`on`: the steps that are there), and a zero-heavy count without zeros has NA for its zero part.
  at <- lapply(data$trait_map, function(tm) {
    new <- if (is.null(cm)) tm$latent_cols else cm$map[[if (is.null(cm$map[[as.character(tm$latent_cols[1L])]])) paste0("keep", tm$latent_cols[1L]) else as.character(tm$latent_cols[1L])]]$new
    if (tm$type == "categorical") {
      st <- lat$steps[[tm$name]]
      new <- new[st$order[seq_along(st$share)]]
    }
    j <- match(new, lat$latent_cols)
    if (tm$type == "categorical") j <- j[!is.na(j)]
    if (!length(j) || anyNA(if (tm$type == "zi_count") j[2L] else j)) NULL else j
  })
  on <- lapply(lat$steps, function(st) NULL)
  for (tm in trait_map) if (tm$type == "categorical" && !is.null(st <- lat$steps[[tm$name]])) {
    on[[tm$name]] <- which(!is.na(match(tm$latent_cols[st$order[seq_along(st$share)]], lat$latent_cols)))
  }
  names(at) <- vapply(data$trait_map, function(tm) as.character(tm$name), "")
  # (covariance of the steps of an unordered trait within a species)
  cov_in <- lat$fit$species_cov
  if (!is.null(cov_in)) cov_in <- sweep(cov_in[ord, , drop = FALSE], 2L, as.vector(tcrossprod(en$scale)), "/")
  list(at = at, column = column, times = times, mu = now$mu, var = now$var, hidden = en$hidden, scale = en$scale,
       cuts = en$cuts, steps = lat$steps, on = on, species = data$species_names[ord], ord = ord, n = n, K = K, cov_in = cov_in, map = cm$map)
}

# For each hidden cell of an ordered trait: share of its latent variance that the class tells (`rho`), and variance of the
# number of the class on the scale of the table for one unit of latent variance (`weight`).
.active_ordered <- function(m, v, cuts, sd) {
  a <- c(-Inf, cuts, Inf); s <- sqrt(v)
  z <- outer(-m, a, "+") / s
  d <- stats::dnorm(z); p <- stats::pnorm(z)
  P <- pmax(p[, -1L, drop = FALSE] - p[, -length(a), drop = FALSE], 1e-300)
  k <- seq_len(ncol(P))
  list(rho = pmin(pmax(rowSums((d[, -length(a), drop = FALSE] - d[, -1L, drop = FALSE])^2 / P), 1e-8), 1),
       weight = pmax(drop(P %*% k^2) - drop(P %*% k)^2, 0) / sd^2 / v)
}

# Scores of all gaps in numeric, ordered, zero-heavy and composition traits: the variance that a measurement takes from all
# such gaps together, in units of the variance of each trait (of the number of the class for an ordered one). `traits`: descriptors
# of the traits to use; `open`: which rows of each are gaps that can be measured; `pick`: the traits to suggest (the
# gaps of the others count too).
# method "ranked": one row per gap; "one_at_a_time": the picks in order.
.active_variance <- function(jt, traits, open, pick, top_n, by, one_at_a_time) {
  n <- jt$n; K <- jt$K
  w <- rho <- matrix(0, n, K); rot <- list()
  cand <- list()
  for (k in seq_along(traits)) {
    tm <- traits[[k]]; j <- jt$at[[tm$name]]; r <- which(open[[k]])
    if (!length(r)) next
    if (tm$type == "zi_count") {
      p <- if (is.na(j[1L])) rep(1, length(r)) else stats::pnorm(jt$mu[r, j[1L]] / sqrt(jt$var[r, j[1L]]))
      j <- j[2L]; w[r, j] <- p * jt$scale[j]^2; rho[r, j] <- pmax(p, 1e-8)
    } else if (tm$type == "ordinal") {
      o <- .active_ordered(jt$mu[r, j], jt$var[r, j], jt$cuts[[j]], tm$sd)
      w[r, j] <- o$weight; rho[r, j] <- o$rho
    } else if (tm$type == "multi_proportion") {
      w[r, j] <- 1; rho[r, j] <- 1
      rot[[length(rot) + 1L]] <- list(j = j, M = crossprod(jt$map[[as.character(tm$latent_cols[1L])]]$A) * tcrossprod(jt$scale[j]))
    } else { w[r, j] <- jt$scale[j]^2; rho[r, j] <- 1 }
    if (pick[k]) cand[[length(cand) + 1L]] <- data.frame(row = r, k = k)
    traits[[k]]$j <- j
  }
  cand <- do.call(rbind, cand)
  if (is.null(cand)) return(NULL)
  weigh <- function(C) {
    out <- C * w
    for (g in rot) out[, g$j] <- (C[, g$j, drop = FALSE] * (w[, g$j[1L]] > 0)) %*% g$M
    out
  }
  # Per species: the columns with gaps, P among them, and C' W C for the columns C of P that belong to them.
  state <- lapply(split(cand$k, cand$row), function(k) list(j = sort(unlist(lapply(traits[k], `[[`, "j"))), k = k))
  rows <- as.integer(names(state))
  for (a in seq_along(state)) {
    i <- rows[a]; j <- state[[a]]$j
    C <- lapply(j, function(q) jt$column(i, q))
    state[[a]]$P <- matrix(vapply(C, function(x) x[i, j], numeric(length(j))), length(j))
    WC <- lapply(C, weigh)
    state[[a]]$B <- matrix(vapply(WC, function(x) vapply(C, function(y) sum(x * y), 0), numeric(length(j))), length(j))
  }
  # Reduction by the columns `on` of species a. Their own values are then known, so what is left of them goes too.
  gain <- function(a, on) {
    s <- state[[a]]; i <- rows[a]; q <- match(on, s$j); r <- rho[i, on]
    P <- s$P[q, q, drop = FALSE]
    G <- P + diag(diag(P) * (1 / r - 1), length(q))
    S <- tryCatch(chol2inv(chol(G)), error = function(e) NULL)
    if (is.null(S)) { diag(G) <- diag(G) * (1 + 1e-8) + 1e-12; S <- chol2inv(chol(G)) }
    left <- if (all(r == 1)) 0 else sum(diag(P - P %*% S %*% P) * w[i, on])
    max(sum(S * s$B[q, q, drop = FALSE]) + left, 0)
  }
  label <- function(a, k, d) data.frame(species = jt$species[rows[a]], trait = traits[[k]]$name, type = traits[[k]]$type,
                                        metric = "variance", delta = d, delta_var_total = d, delta_entropy_total = NA_real_)
  whole <- identical(by, "species")
  score <- function() do.call(rbind, lapply(seq_along(state), function(a) {
    k <- state[[a]]$k; if (!length(k)) return(NULL)
    if (whole) return(data.frame(a = a, k = NA_integer_, d = gain(a, unlist(lapply(traits[k], `[[`, "j")))))
    data.frame(a = a, k = k, d = vapply(k, function(h) gain(a, traits[[h]]$j), 0))
  }))
  if (!one_at_a_time) {
    s <- score()
    if (whole) return(data.frame(species = jt$species[rows[s$a]], delta_var_total = s$d, n = lengths(lapply(state, `[[`, "k"))[s$a]))
    out <- label(s$a, 1L, s$d)
    out$trait <- vapply(s$k, function(h) traits[[h]]$name, ""); out$type <- vapply(s$k, function(h) traits[[h]]$type, "")
    return(out)
  }
  picks <- list(); gone <- list()     # (gone: the parts U U' taken from P so far)
  while (length(picks) < top_n) {
    s <- score(); if (is.null(s)) break
    b <- s[which.max(s$d), ]; a <- b$a; i <- rows[a]
    k <- if (whole) state[[a]]$k else b$k
    on <- unlist(lapply(traits[k], `[[`, "j"))
    picks[[length(picks) + 1L]] <- if (whole) {
      data.frame(species = jt$species[i], delta_var_total = b$d, delta_entropy_total = 0, n_traits_missing = length(k))
    } else label(a, k, b$d)
    now <- function(j) { u <- jt$column(i, j); for (g in gone) u <- u - g$u * g$u[i, j]; u }        # (P[, s] at this point)
    noise <- diag(state[[a]]$P)[match(on, state[[a]]$j)] * (1 / rho[i, on] - 1)
    for (h1 in seq_along(on)) {
      u <- now(on[h1]); v <- u[i, on[h1]]
      u <- if (v > 0) u / sqrt(v + noise[h1]) else u * 0
      h <- jt$times(weigh(u)); for (g in gone) h <- h - g$u * sum(g$u * weigh(u))
      uwu <- sum(u * weigh(u))
      gone[[length(gone) + 1L]] <- list(u = u)
      for (c in seq_along(state)) {
        q <- state[[c]]$j; if (!length(q)) next
        uq <- u[rows[c], q]; hq <- h[rows[c], q]
        state[[c]]$P <- state[[c]]$P - tcrossprod(uq)
        state[[c]]$B <- state[[c]]$B - tcrossprod(hq, uq) - tcrossprod(uq, hq) + uwu * tcrossprod(uq)
      }
    }
    for (j in on[rho[i, on] < 1]) {               # (what is left of a gap with a known class is no gap any more)
      u <- now(j)
      for (c in seq_along(state)) if (length(q <- state[[c]]$j)) state[[c]]$B <- state[[c]]$B - w[i, j] * tcrossprod(u[rows[c], q])
      w[i, j] <- 0
    }
    keep <- setdiff(state[[a]]$k, k); state[[a]]$k <- keep
    q <- match(unlist(lapply(traits[keep], `[[`, "j")), state[[a]]$j); q <- sort(q)
    state[[a]]$P <- state[[a]]$P[q, q, drop = FALSE]; state[[a]]$B <- state[[a]]$B[q, q, drop = FALSE]
    state[[a]]$j <- state[[a]]$j[q]
  }
  do.call(rbind, picks)
}

# The gaps that .active_variance() scores, without a score (0): for the counts of by = "species".
.active_variance_rows <- function(traits, open, species) {
  do.call(rbind, lapply(which(vapply(open, any, NA)), function(k) {
    data.frame(species = species[open[[k]]], trait = traits[[k]]$name, type = traits[[k]]$type, metric = "variance",
               delta = 0, delta_var_total = 0, delta_entropy_total = NA_real_)
  }))
}

# Expected fall of the entropy of all gaps in yes/no and unordered traits (and of the zero part of zero-heavy counts) when the
# class of one of them becomes known. For each class that could be found, the latent values of the other gaps get the mean and
# variance given that class (the cut normal distribution, one step after the other), and with them new probabilities.
.active_entropy <- function(jt, traits, open, pick) {
  cols <- lapply(traits, function(tm) { j <- jt$at[[tm$name]]; if (tm$type == "categorical") j else j[1L] })
  use <- which(vapply(open, any, NA) & !vapply(cols, anyNA, NA)); if (!any(pick[use])) return(NULL)
  # Steps of each trait: their shares (for those that the fit does not have), and which the fit has.
  steps <- lapply(traits, function(tm) if (tm$type == "categorical") list(share = jt$steps[[tm$name]]$share, on = jt$on[[tm$name]]) else list(share = 0.5, on = 1L))
  H <- function(P) { P <- pmax(P, 1e-300); -rowSums(P * log(P)) }
  target <- lapply(use, function(k) {
    r <- which(open[[k]]); j <- cols[[k]]
    C <- array(0, c(length(r), length(j), length(j)))
    if (length(j) > 1L && !is.null(jt$cov_in)) for (a in seq_along(j)) C[, , a] <- jt$cov_in[r, j + jt$K * (j[a] - 1L)]
    for (a in seq_along(j)) C[, a, a] <- jt$var[r, j[a]]
    list(r = r, j = j, m = jt$mu[r, j, drop = FALSE], C = C, st = steps[[k]])
  })
  # Classes of a trait in the order of its steps: the first "yes" decides, and none is the last class.
  probs <- function(m, C, st) {
    S <- length(st$share)
    .step_probs(m, C, st$on, list(share = st$share, order = seq_len(S + 1L)), S + 1L)
  }
  out <- list()
  for (z in which(pick[use])) {
    k <- use[z]; j <- cols[[k]]; q <- length(j); st <- steps[[k]]
    d <- vapply(seq_along(target[[z]]$r), function(e) {
      i <- target[[z]]$r[e]
      U <- lapply(j, function(h) jt$column(i, h))
      V0 <- matrix(vapply(U, function(u) u[i, j], numeric(q)), q)
      m0 <- jt$mu[i, j]
      mean_P <- lapply(target, function(t) 0); fall <- 0; p_left <- 1; after <- lapply(target, function(t) 0)
      now <- lapply(target, function(t) list(m = t$m, C = t$C, X = array(vapply(U, function(u) u[t$r, t$j], numeric(length(t$r) * length(t$j))), c(length(t$r), length(t$j), q))))
      m <- m0; V <- V0; own <- numeric(0)       # (own: chance of each class of this gap)
      cut <- function(now, m, V, a, yes) {       # the values given that step a is yes or no
        s <- sqrt(max(V[a, a], 1e-12)); x <- m[a] / s; g <- if (yes) 1 else -1
        f <- exp(stats::dnorm(x, log = TRUE) - stats::pnorm(g * x, log.p = TRUE))
        by <- g * f / s; less <- f * (f + g * x) / s^2
        for (t in seq_along(now)) {
          c_a <- matrix(now[[t]]$X[, , a], nrow(now[[t]]$m))
          now[[t]]$m <- now[[t]]$m + c_a * by
          for (b in seq_len(ncol(c_a))) now[[t]]$C[, , b] <- now[[t]]$C[, , b] - less * c_a * c_a[, b]
          for (b in seq_len(q)) now[[t]]$X[, , b] <- now[[t]]$X[, , b] - less * c_a * V[a, b]
        }
        list(now = now, m = m + V[, a] * by, V = V - less * tcrossprod(V[, a]), p = stats::pnorm(g * x))
      }
      add <- function(now, p) for (t in seq_along(now)) {
        P <- probs(now[[t]]$m, now[[t]]$C, target[[t]]$st)
        mean_P[[t]] <<- mean_P[[t]] + p * P; after[[t]] <<- after[[t]] + p * H(P)
      }
      for (step in seq_along(st$share)) {
        a <- match(step, st$on)
        if (is.na(a)) {                          # (a step that the fit does not have: its share, and it tells nothing else)
          y <- p_left * st$share[step]; add(now, y); own <- c(own, y); p_left <- p_left - y
          next
        }
        y <- cut(now, m, V, a, TRUE); add(y$now, p_left * y$p); own <- c(own, p_left * y$p)
        y <- cut(now, m, V, a, FALSE); p_left <- p_left * y$p
        now <- y$now; m <- y$m; V <- y$V
      }
      add(now, p_left); own <- c(own, p_left)
      for (t in seq_along(target)) {
        before <- H(mean_P[[t]]); gone <- after[[t]]
        if (t == z) { before[e] <- H(matrix(own, 1L)); gone[e] <- 0 }      # (its own class is then known)
        fall <- fall + sum(before - gone)
      }
      fall
    }, 0)
    out[[z]] <- data.frame(species = jt$species[target[[z]]$r], trait = traits[[k]]$name, type = traits[[k]]$type, metric = "entropy",
                           delta = pmax(d, 0), delta_var_total = NA_real_, delta_entropy_total = pmax(d, 0))
  }
  do.call(rbind, out)
}
