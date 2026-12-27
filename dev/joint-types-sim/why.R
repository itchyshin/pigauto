# why are slopes on a filled class too flat: parameter draws, the class rule, or the fit? args: cores tables
a <- as.integer(commandArgs(TRUE)); .libPaths(c("lib/remlt", .libPaths())); suppressMessages(library(pigauto)); options(width = 200)
src <- parse("rev/remlt_sim.R"); for (e in src) { s <- paste(deparse(e), collapse = " "); if (grepl("^(nT|pgls|des) <- ", s)) eval(e) }
P <- asNamespace("pigauto"); S <- expand.grid(n = c(100, 300), lam = c(.5, 1), type = c("yes", "ord", "class"), stringsAsFactors = FALSE)
one <- function(i, it) { st <- S[i, ]; set.seed(77000 * i + it); n <- st$n; type <- st$type; rho <- .6
  tr <- ape::rphylo(n, 1, 0); tr$tip.label <- paste0("s", 1:n); R <- cov2cor(ape::vcv(tr)); C <- chol(st$lam * R + (1 - st$lam) * diag(n) + diag(1e-10, n))
  G <- matrix(rho, 5, 5); G[4:5, ] <- G[, 4:5] <- 0; diag(G) <- 1; L <- crossprod(C, matrix(rnorm(n * 5), n)) %*% chol(G)
  x <- switch(type, yes = factor(ifelse(L[, 3] > .3, "yes", "no")), ord = factor(findInterval(L[, 3], c(-.6, .6)) + 1, levels = 1:3, ordered = TRUE), class = factor(c("a", "b", "c")[max.col(L[, 3:5])], levels = c("a", "b", "c")))
  full <- data.frame(v = L[, 1], y = L[, 2], x = x, row.names = tr$tip.label); d <- full; for (j in 2:3) d[runif(n) < .3, j] <- NA
  dat <- suppressMessages(P$preprocess_traits(d, tr, log_transform = FALSE)); lat <- P$.fit_baseline_latent(dat, tr); X <- dat$X_scaled; rownames(X) <- dat$species_names; miss <- is.na(X)
  E <- eigen(R, symmetric = TRUE); f0 <- c(pgls(full$y, des(full$x, type), E)$b[-1], pgls(full$v, des(full$x, type), E)$b[-1], pgls(full$y, cbind(1, x = full$v), E)$b[-1])
  hid <- which(is.na(d$x)); tv <- as.integer(full$x)[hid]; both <- is.na(d$x) & is.na(d$y); K <- nlevels(full$x); out <- cal <- NULL
  modelp <- NULL; ix <- match(rownames(full)[hid], rownames(X)); tm <- dat$trait_map[[3]]; if (type == "class") modelp <- exp(lat$mu[ix, tm$latent_cols]) else if (type == "yes") { q <- plogis(lat$mu[ix, tm$latent_cols]); modelp <- cbind(1 - q, q) }
  for (arm in c("draw", "plug")) { set.seed(it); D <- P$.joint_pmm_tree_draws(lat$fit, 100L, par_draw = arm == "draw")
    tabs <- lapply(D, function(z) { Xk <- X; Xk[miss] <- P$.joint_draw_latent(z, lat, X, dat$trait_map)[miss]; P$build_completed(d, P$decode_from_latent(Xk, dat$trait_map, rownames(X))$imputed, input_row_order = dat$input_row_order, trait_map = dat$trait_map)$completed })
    b <- rowMeans(vapply(tabs[1:20], function(q) c(pgls(q$y, des(q$x, type), E)$b[-1], pgls(q$v, des(q$x, type), E)$b[-1], pgls(q$y, cbind(1, x = q$v), E)$b[-1]), f0))
    sc <- function(q) if (type == "class") q$x[both] == "a" else as.numeric(q$x[both]); rr <- if (sum(both) > 4) mean(vapply(tabs, function(q) suppressWarnings(cor(sc(q), q$y[both])), 0), na.rm = TRUE) else NA
    out <- rbind(out, data.frame(st, arm = arm, term = c(names(f0), "cor_hid"), full = c(f0, if (sum(both) > 4) suppressWarnings(cor(sc(full), full$y[both])) else NA), mi = c(b, rr)))
    pr <- vapply(1:K, function(k) rowMeans(vapply(tabs, function(q) as.integer(q$x[hid]) == k, logical(length(hid)))), numeric(length(hid)))
    cal <- rbind(cal, data.frame(st, arm = arm, k = rep(1:K, each = length(hid)), p = c(pr), hit = c(outer(tv, 1:K, "=="))))
    if (type == "class") { li <- lat$latent_cols %in% tm$latent_cols; np <- vapply(D, function(z) rowSums(attr(z, "latent")[ix, li] > 0), numeric(length(ix))); out <- rbind(out, data.frame(st, arm = arm, term = c("one_pos", "none_pos"), full = 0, mi = c(mean(np == 1), mean(np == 0)))) } }
  if (!is.null(modelp)) cal <- rbind(cal, data.frame(st, arm = "model", k = rep(1:K, each = length(hid)), p = c(modelp), hit = c(outer(tv, 1:K, "=="))))
  o <- diag(lat$fit$Sigma_phy + lat$fit$Sigma_res); list(out, cal, data.frame(st, lamx = lat$fit$lambda[["y"]], lamc = mean(lat$fit$lambda[!names(lat$fit$lambda) %in% c("v", "y")]))) }
J <- expand.grid(i = seq_len(nrow(S)), it = seq_len(a[2])); r <- parallel::mclapply(seq_len(nrow(J)), function(q) tryCatch(one(J$i[q], J$it[q]), error = function(e) { message(conditionMessage(e)); NULL }), mc.cores = a[1], mc.preschedule = FALSE)
r <- Filter(length, r); cat(length(r), "of", nrow(J), "\n"); o <- do.call(rbind, lapply(r, `[[`, 1)); o$d <- o$mi - o$full
print(aggregate(cbind(full, mi, d) ~ arm + term + n + lam + type, o, function(v) round(mean(v), 3)))
k <- do.call(rbind, lapply(r, `[[`, 2)); k$bin <- cut(k$p, c(-.01, .02, .1, .25, .5, .75, .9, .98, 1))
k$ls <- -log(pmax(k$p, .005)) * k$hit; k$br <- (k$p - k$hit)^2
print(aggregate(cbind(p, hit) ~ bin + arm + type + lam, k, function(v) round(mean(v), 3))); print(aggregate(cbind(ls, br) ~ arm + n + lam + type, k, function(v) round(mean(v), 4)))
print(aggregate(cbind(lamx, lamc) ~ n + lam + type, do.call(rbind, lapply(r, `[[`, 3)), function(v) round(mean(v), 2)))
