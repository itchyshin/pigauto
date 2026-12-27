# Profile draws of tables with classes: is the check passed, how long does it take,
# and how do the covariances differ from the normal draws of before?
# Usage: Rscript ep_run.R <lib> <out> <cores> <smoke or full>
a <- commandArgs(TRUE); suppressMessages(library(pigauto, lib.loc = a[1])); library(parallel)
fit_of <- getFromNamespace(".joint_pmm_tree", "pigauto"); draw <- getFromNamespace(".joint_pmm_tree_draws", "pigauto")
kinds <- list(yes = "b", y_yes = c("y", "b"), yes_yes = c("b", "b"), y_ord = c("y", "o"), y_class3 = c("y", "c"), y2_yes_ord = c("y", "y", "b", "o"))
make <- function(n, kind, seed, lam = 0.6, rho = 0.5) {
  set.seed(1000 * seed + n); tree <- ape::rcoal(n); tree$tip.label <- paste0("s", 1:n); R <- cov2cor(ape::vcv(tree))
  k <- kinds[[kind]]; K <- length(k); C <- matrix(rho, K + 2, K + 2); diag(C) <- 1
  Z <- (sqrt(lam) * t(chol(R + diag(1e-9, n))) %*% matrix(rnorm(n * (K + 2)), n) + sqrt(1 - lam) * matrix(rnorm(n * (K + 2)), n)) %*% chol(C)
  L <- NULL; cuts <- list(); grp <- integer(0); tr <- integer(0)
  for (j in seq_len(K)) {
    g <- sample(n, round(.3 * n))
    x <- switch(k[j], y = Z[, j], b = 1 + (Z[, j] > .3), o = findInterval(Z[, j], c(-.6, .6)) + 1,
                c = 1 + diag(3)[max.col(cbind(Z[, j], rnorm(n), rnorm(n))), ])
    x <- as.matrix(x); x[g, ] <- NA; L <- cbind(L, x)
    cuts <- c(cuts, switch(k[j], y = list(NULL), b = list(0), o = list(c(-.6, .6)), c = list(0, 0, 0)))
    grp <- c(grp, rep(if (k[j] == "c") j else NA, ncol(x))); tr <- c(tr, rep(j, ncol(x)))
  }
  dimnames(L) <- list(tree$tip.label, make.unique(rep("v", ncol(L)))); list(L = L, cuts = cuts, tree = tree, grp = grp, trait = tr)
}
what <- function(d, f) {
  X <- t(apply(attr(d, "par"), 1, function(x) { m <- f$engine$mats(x); S <- m$Sp + m$Sr; c(diag(m$Sp) / diag(S), (m$Sp / sqrt(tcrossprod(diag(S))))[upper.tri(S)], cov2cor(S)[upper.tri(S)]) })); if (nrow(X) == 1) X <- t(X)
  X[, apply(X, 2, function(x) length(unique(x)) > 1), drop = FALSE]
}
job <- function(n, kind, seed, m = 100, ...) {
  s <- make(n, kind, seed); tm <- function(e) { t <- proc.time()[[3]]; v <- force(e); list(v = v, s = proc.time()[[3]] - t) }
  f <- tm(fit_of(s$L, s$tree, cuts = s$cuts, prior_group = s$grp, trait = s$trait)); if (is.null(f$v)) return(NULL)
  set.seed(1); old <- tm(draw(f$v, m)); p0 <- f$v$engine$ep$passes(); set.seed(1); new <- tm(draw(f$v, m, sampler = "profile", ...)); pr <- attr(new$v, "profile")
  if (is.null(pr)) return(data.frame(n = n, kind = kind, seed = seed, K = ncol(s$L), fit_s = f$s, old_s = old$s, new_s = new$s, ok = NA, khat = NA, ess = NA, k0 = NA, evals = NA, setup = NA, rounds = NA, passes = NA, warm = NA, warm_turns = NA, dmean = NA, sd_low = NA, sd_high = NA))
  A <- what(old$v, f$v); B <- what(new$v, f$v)
  data.frame(n = n, kind = kind, seed = seed, K = ncol(s$L), fit_s = f$s, old_s = old$s, new_s = new$s, ok = pr$ok, khat = pr$khat, ess = pr$ess, k0 = pr$first[[1]],
             evals = pr$evals, setup = pr$setup, rounds = pr$rounds, passes = f$v$engine$ep$passes() - p0, warm = !is.null(pr$warm.turns), warm_turns = pr$warm.turns %||% NA,
             dmean = max(abs(colMeans(A) - colMeans(B)) / apply(B, 2, sd)), sd_low = min(apply(A, 2, sd) / apply(B, 2, sd)), sd_high = max(apply(A, 2, sd) / apply(B, 2, sd)))
}
`%||%` <- function(a, b) if (is.null(a)) b else a
if (a[4] == "smoke") { options(pigauto.trace = TRUE, width = 200); for (k in c("yes", "y_class3", "y2_yes_ord")) print(job(60, k, 1)); quit() }
g <- expand.grid(seed = 1:5, kind = names(kinds), n = c(1000, 300, 100), stringsAsFactors = FALSE)
r <- mclapply(seq_len(nrow(g)), function(i) tryCatch(job(g$n[i], g$kind[i], g$seed[i]), error = function(e) paste(g$n[i], g$kind[i], g$seed[i], conditionMessage(e))), mc.cores = as.integer(a[3]), mc.preschedule = FALSE)
print(Filter(is.character, r)); saveRDS(do.call(rbind, Filter(is.data.frame, r)), a[2])
