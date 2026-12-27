# Prototype (NOT package code) of the general latent normal model with species slopes on one loading z.
#   y_jk = x_j' beta_k + a_ik + b_ik z_j + e_jk,  e_j ~ N(0, W);  u_i = (a_i1..a_iK, b_i1..b_iK)
#   vec(U) ~ N(0, SP %x% R + SS %x% I).  Restricted likelihood; each species enters by Lambda_i and eta_i.
tree_edges <- function(tree) { t <- ape::reorder.phylo(tree, "cladewise"); list(parent = t$edge[, 1], child = t$edge[, 2], len = t$edge.length) }
gp_data <- function(Y, X, z, sp, S, tree) {
  Y <- as.matrix(Y); K <- ncol(Y); p <- ncol(X); keep <- rowSums(!is.na(Y)) > 0
  Yk <- Y[keep, , drop = FALSE]; Xk <- X[keep, , drop = FALSE]; zk <- z[keep]; sk <- sp[keep]
  key <- apply(!is.na(Yk), 1, function(v) paste(which(v), collapse = " "))
  ag <- function(M, s) { o <- matrix(0, S, NCOL(M)); r <- rowsum(M, s); o[as.integer(rownames(r)), ] <- r; o }
  pats <- lapply(split(seq_along(key), key), function(r) { o <- which(!is.na(Yk[r[1], ])); y <- Yk[r, o, drop = FALSE]; x <- Xk[r, , drop = FALSE]; zz <- zk[r]; s <- sk[r]
    list(o = o, n = length(r), s0 = ag(rep(1, length(r)), s)[, 1], s1 = ag(zz, s)[, 1], s2 = ag(zz^2, s)[, 1],
         x0 = ag(x, s), x1 = ag(x * zz, s), y0 = ag(y, s), y1 = ag(y * zz, s), XX = crossprod(x), Xy = crossprod(x, y), yy = crossprod(y)) })
  list(Y = Y, X = X, z = z, sp = sp, S = S, K = K, p = p, pats = pats, edges = tree_edges(tree), sdy = apply(Y, 2, sd, na.rm = TRUE), sdz = max(sd(z), 1e-8))
}
gp_info <- function(d, W) {                          # Lambda, H (columns: beta of trait 1.., then y), M'W^-1M, log|W|
  K <- d$K; p <- d$p; q <- K * p + 1; D <- 2 * K; Lam <- array(0, c(D, D, d$S)); H <- array(0, c(D, q, d$S)); Q <- matrix(0, q, q); lw <- 0
  for (a in d$pats) { o <- a$o; Wi <- solve(W[o, o, drop = FALSE]); lw <- lw + a$n * as.numeric(determinant(W[o, o, drop = FALSE])$modulus)
    for (i in seq_along(o)) { Wy <- Wi[i, ]
      H[o[i], q, ] <- H[o[i], q, ] + a$y0 %*% Wy; H[K + o[i], q, ] <- H[K + o[i], q, ] + a$y1 %*% Wy
      ci <- (o[i] - 1) * p + 1:p; v <- a$Xy %*% Wy; Q[ci, q] <- Q[ci, q] + v; Q[q, ci] <- Q[q, ci] + v
      for (j in seq_along(o)) { g <- Wi[i, j]; cj <- (o[j] - 1) * p + 1:p
        Lam[o[i], o[j], ] <- Lam[o[i], o[j], ] + g * a$s0; Lam[K + o[i], K + o[j], ] <- Lam[K + o[i], K + o[j], ] + g * a$s2
        Lam[o[i], K + o[j], ] <- Lam[o[i], K + o[j], ] + g * a$s1; Lam[K + o[i], o[j], ] <- Lam[K + o[i], o[j], ] + g * a$s1
        H[o[i], cj, ] <- H[o[i], cj, ] + g * t(a$x0); H[K + o[i], cj, ] <- H[K + o[i], cj, ] + g * t(a$x1)
        Q[ci, cj] <- Q[ci, cj] + g * a$XX } }
    Q[q, q] <- Q[q, q] + sum(Wi * a$yy) }
  list(Lam = Lam, H = H, Q = Q, lw = lw)
}
gp_at <- function(d, SP, SS, W, what = 0L) {
  f <- gp_info(d, W); e <- d$edges; q <- d$K * d$p + 1; r <- slope_pass(f$Lam, f$H, SP, SS, e$parent, e$child, e$len, as.integer(what == 1), rep(0, q))
  V <- f$Q - r$Q; i <- seq_len(q - 1); U <- chol(V[i, i]); Vb <- chol2inv(U); b <- drop(Vb %*% V[i, q])
  c(list(ll = -0.5 * (f$lw + r$ld + 2 * sum(log(diag(U))) + V[q, q] - sum(b * V[i, q])), b = b, Vb = Vb, SP = SP, SS = SS, W = W, info = f), if (what == 1) r[c("mean", "var")])
}
# parameters: standard deviations (0 allowed) and partial correlations on the Fisher scale, for the columns in use
corr_of <- function(z, D) { L <- diag(D); if (D == 1) return(L); r <- tanh(z); k <- 1
  for (i in 2:D) { left <- 1; for (j in seq_len(i - 1)) { L[i, j] <- r[k] * sqrt(left); left <- left - L[i, j]^2; k <- k + 1 }; L[i, i] <- sqrt(max(left, 0)) }; tcrossprod(L) }
gp_par <- function(d, tree = TRUE, non = TRUE, slopeP = TRUE, slopeS = TRUE) {
  K <- d$K; use <- list(P = if (tree) seq_len(if (slopeP) 2 * K else K), S = if (non) seq_len(if (slopeS) 2 * K else K), W = seq_len(K))
  D <- lengths(use); nz <- D * (D - 1) / 2; at <- cumsum(c(0, rbind(D, nz))); sc <- c(d$sdy, d$sdy / d$sdz)
  is_sd <- rep(rep(c(TRUE, FALSE), 3), rbind(D, nz)); scale <- numeric(length(is_sd)); for (m in 1:3) scale[at[2 * m - 1] + seq_len(D[m])] <- sc[use[[m]]]
  mats <- function(th) { o <- lapply(1:3, function(m) { M <- matrix(0, if (m == 3) K else 2 * K, if (m == 3) K else 2 * K); if (D[m]) { s <- th[at[2 * m - 1] + seq_len(D[m])]
    M[use[[m]], use[[m]]] <- corr_of(th[at[2 * m] + seq_len(nz[m])], D[m]) * tcrossprod(s) }; M }); names(o) <- c("SP", "SS", "W"); o }
  th0 <- ifelse(is_sd, .5 * scale, 0); inW <- seq_along(th0) > at[5]; list(mats = mats, th0 = th0, is_sd = is_sd, scale = scale, low = ifelse(is_sd, ifelse(inW, 1e-3 * scale, 0), -3), up = ifelse(is_sd, Inf, 3))
}
gp_fit <- function(d, ...) {
  pr <- gp_par(d, ...); f <- function(th) { m <- pr$mats(th); v <- tryCatch(-gp_at(d, m$SP, m$SS, m$W)$ll, error = function(e) 1e10); if (is.finite(v)) v else 1e10 }
  run <- function(t0) nlminb(t0, f, lower = pr$low, upper = pr$up, control = list(iter.max = 300, eval.max = 600, rel.tol = 1e-9))
  o <- run(pr$th0); o2 <- run(ifelse(pr$is_sd, pmax(o$par, .15 * pr$scale), o$par / 2)); if (o2$objective < o$objective) o <- o2   # (second start: off the boundary)
  m <- pr$mats(o$par); c(gp_at(d, m$SP, m$SS, m$W, 1), list(th = o$par, pr = pr, conv = o$convergence))
}
# fills and predictive variances of all cells, given what is measured in the same row
gp_pred <- function(d, m) {
  K <- d$K; p <- d$p; q <- K * p + 1; n <- nrow(d$Y); mu <- va <- matrix(NA_real_, n, K); beta <- matrix(m$b, p)
  U <- t(m$mean[, q, ]) ; for (i in seq_len(q - 1)) U <- U - m$b[i] * t(matrix(m$mean[, i, ], 2 * K))
  key <- apply(!is.na(d$Y), 1, function(v) paste(which(v), collapse = " "))
  fit <- d$X %*% beta + U[d$sp, 1:K, drop = FALSE] + d$z * U[d$sp, K + 1:K, drop = FALSE]
  for (r in split(seq_len(n), key)) { o0 <- which(!is.na(d$Y[r[1], ])); for (h in seq_len(K)) { o <- setdiff(o0, h)
    B <- if (length(o)) solve(m$W[o, o, drop = FALSE], m$W[o, h]) else numeric(0); co <- numeric(K); co[h] <- 1; co[o] <- -B
    mu[r, h] <- fit[r, h] + if (length(o)) drop((d$Y[r, o, drop = FALSE] - fit[r, o, drop = FALSE]) %*% B) else 0
    va[r, h] <- m$W[h, h] - if (length(o)) sum(B * m$W[o, h]) else 0
    for (j in r) { cu <- c(co, co * d$z[j]); i <- d$sp[j]; g <- as.vector(outer(d$X[j, ], co)) - drop(cu %*% matrix(m$mean[, seq_len(q - 1), i], 2 * K))
      va[j, h] <- va[j, h] + drop(cu %*% m$var[, , i] %*% cu) + drop(g %*% m$Vb %*% g) } } }
  list(mu = mu, var = va, U = U)
}
# M completed Y: covariance parameters from a Markov chain (half-normal prior on SDs, zero included; normal(0,1) on Fisher z), then beta, u, rows
gp_draws <- function(d, m, M, burn = 3000, gap = 100) {
  pr <- m$pr; lp <- function(th) { if (any(th[pr$is_sd] < 0) || any(abs(th[!pr$is_sd]) > 4)) return(-Inf);   # (rejecting keeps the proposal symmetric; folding at zero does not)
    k <- pr$mats(th); v <- tryCatch(gp_at(d, k$SP, k$SS, k$W)$ll, error = function(e) -Inf)
    v - .5 * sum((th / ifelse(pr$is_sd, 2.5 * pr$scale, 1))^2) }
  n <- length(m$th); th <- m$th; th[pr$is_sd] <- pmax(th[pr$is_sd], .02 * pr$scale[pr$is_sd]); cur <- lp(th); sd0 <- ifelse(pr$is_sd, .05 * pr$scale, .2); ls <- 0; tot <- burn + gap * M
  keep <- matrix(0, tot, n); L <- diag(sd0, n); out <- vector("list", M); acc <- 0; K <- d$K; p <- d$p; q <- K * p + 1; e <- d$edges
  for (t in seq_len(tot)) { new <- th + exp(ls) * 2.38 / sqrt(n) * drop(L %*% rnorm(n)); v <- lp(new); a <- min(1, exp(v - cur)); if (is.na(a)) a <- 0
    if (runif(1) < a) { th <- new; cur <- v }; keep[t, ] <- th; if (t <= burn) { ls <- ls + (a - .25) / t^.6; if (t %% 500 == 0) { L <- tryCatch(t(chol(cov(keep[(t / 2):t, ]) + diag((1e-3 * sd0)^2, n))), error = function(e) L); ls <- 0 } } else acc <- acc + a / (tot - burn)
    if (t > burn && (t - burn) %% gap == 0) { k <- pr$mats(th); g <- gp_at(d, k$SP, k$SS, k$W); b <- g$b + drop(t(chol(g$Vb)) %*% rnorm(q - 1))
      u <- t(slope_pass(g$info$Lam, g$info$H, k$SP, k$SS, e$parent, e$child, e$len, 2L, c(-b, 1))$u); fit <- d$X %*% matrix(b, p) + u[d$sp, 1:K, drop = FALSE] + d$z * u[d$sp, K + 1:K, drop = FALSE]
      Y <- d$Y; E <- matrix(rnorm(length(Y)), ncol = K) %*% chol(k$W); key <- apply(!is.na(Y), 1, function(v) paste(which(v), collapse = " "))
      for (r in split(seq_len(nrow(Y)), key)) { o <- which(!is.na(Y[r[1], ])); h <- setdiff(1:K, o); if (!length(h)) next
        # conditioning by adding the gap between measured and simulated values of the row
        Y[r, h] <- fit[r, h, drop = FALSE] + E[r, h, drop = FALSE] + if (length(o)) (Y[r, o, drop = FALSE] - fit[r, o, drop = FALSE] - E[r, o, drop = FALSE]) %*% solve(k$W[o, o, drop = FALSE], k$W[o, h, drop = FALSE]) else 0 }
      out[[(t - burn) / gap]] <- Y } }
  attr(out, "accept") <- acc; attr(out, "chain") <- keep[-seq_len(burn), , drop = FALSE]; out
}
