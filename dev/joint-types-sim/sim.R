# Rscript rev/remlt_sim.R <first table> <last table> <cores> <out dir> [types]
a <- commandArgs(TRUE); .libPaths(c("lib/remldf", .libPaths())); suppressMessages(library(pigauto))
t1 <- as.integer(a[1]); t2 <- as.integer(a[2]); cores <- as.integer(a[3]); out <- a[4]; dir.create(out, FALSE, TRUE)
types <- if (length(a) > 4) strsplit(a[5], ",")[[1]] else c("yes", "count", "ord", "class", "zi", "prop", "cont", "mixed")
S <- expand.grid(n = c(100, 300), lam = c(0.5, 1), rho = c(0, 0.6), mech = c("mcar", "mar"), stringsAsFactors = FALSE)
if (nzchar(Sys.getenv("SET"))) S <- S[as.integer(strsplit(Sys.getenv("SET"), ",")[[1]]), ]
M <- 20L
nT <- function(z, sd = .7, m = 1.5) pmax(round(expm1(m + sd * z)), 0)
# regression with the tree and an estimated tree share (REML), from the eigenvectors of the tree correlation
pgls <- function(y, X, E) {
  y <- drop(crossprod(E$vectors, y)); X <- crossprod(E$vectors, X); n <- nrow(X); p <- ncol(X)
  f <- function(l, full = FALSE) { w <- 1 / (l * E$values + 1 - l); XW <- X * w; A <- crossprod(XW, X); ch <- chol(A)
    b <- backsolve(ch, forwardsolve(t(ch), crossprod(XW, y))); r <- y - X %*% b; s2 <- sum(w * r^2) / (n - p)
    if (full) return(list(b = setNames(drop(b), colnames(X)), V = s2 * chol2inv(ch), lam = l, df = n - p))
    ((n - p) * log(s2) - sum(log(w)) + 2 * sum(log(diag(ch)))) / 2 }
  o <- optimize(f, c(0, 1 - 1e-6), tol = 1e-4); e <- c(0, 1 - 1e-6); v <- c(f(e[1]), f(e[2]), o$objective)
  f(c(e, o$minimum)[which.min(v)], TRUE)
}
des <- function(x, type) {
  X <- if (is.factor(x) && !is.ordered(x)) stats::model.matrix(~ x)[, -1, drop = FALSE] else if (is.ordered(x)) cbind(x = as.numeric(x)) else
    if (type %in% c("count", "zi")) cbind(x = log1p(x)) else if (type == "prop") cbind(x = qlogis(pmin(pmax(x, 1e-6), 1 - 1e-6))) else cbind(x = x)
  cbind(`(Intercept)` = 1, X)
}
one <- function(s, type, it) {
  st <- S[s, ]; key <- 1e6 * match(type, c("yes", "count", "ord", "class", "zi", "prop", "cont", "mixed")) + 1e4 * as.integer(rownames(st)) + it
  set.seed(key); n <- st$n
  tr <- ape::rphylo(n, 1, 0); tr$tip.label <- paste0("s", seq_len(n)); R <- cov2cor(ape::vcv(tr)); C <- chol(st$lam * R + (1 - st$lam) * diag(n) + diag(1e-10, n))
  lt <- c("v", "y", "b", "k", "o", "c1", "p", "g", "z", "c2", "c3"); G <- matrix(st$rho, 11, 11); G[10:11, ] <- G[, 10:11] <- 0; diag(G) <- 1
  L <- crossprod(C, matrix(rnorm(n * 11), n)) %*% chol(G); colnames(L) <- lt
  full <- data.frame(v = L[, "v"], y = L[, "y"], yes = factor(ifelse(L[, "b"] > 0.3, "yes", "no")), count = as.integer(nT(L[, "k"])),
    ord = factor(findInterval(L[, "o"], c(-0.6, 0.6)) + 1, levels = 1:3, labels = c("low", "mid", "high"), ordered = TRUE),
    class = factor(c("a", "b", "c")[max.col(L[, c("c1", "c2", "c3")])], levels = c("a", "b", "c")), prop = plogis(L[, "p"]),
    zi = as.integer(ifelse(L[, "g"] > -0.4, pmax(nT(L[, "z"]), 1), 0)), cont = L[, "z"], row.names = tr$tip.label)
  full <- full[c("v", "y", if (type == "mixed") c("yes", "count", "ord", "class", "prop", "zi") else type)]
  pm <- if (st$mech == "mcar") rep(.3, n) else { f <- function(i) mean(plogis(i + 1.5 * full$v)) - .3; plogis(uniroot(f, c(-9, 9))$root + 1.5 * full$v) }
  d <- full; for (j in setdiff(names(d), "v")) d[runif(n) < pm, j] <- NA
  tt <- c(count = "count", prop = "proportion", zi = "zi_count"); tt <- tt[names(tt) %in% names(d)]
  w <- character(); t0 <- proc.time()[[3]]
  mi <- tryCatch(withCallingHandlers(multi_impute(d, tr, m = M, draws_method = "joint", trait_types = if (length(tt)) tt, log_transform = FALSE, verbose = FALSE, seed = key %% 1e9),
    warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") }, message = function(e) invokeRestart("muffleMessage")), error = function(e) conditionMessage(e))
  sec <- proc.time()[[3]] - t0; id <- data.frame(st, type = type, it = it, set = as.integer(rownames(st)))
  if (is.character(mi)) return(list(bad = data.frame(id, msg = mi)))
  # gaps against the truth
  cells <- NULL
  for (j in setdiff(names(d), "v")) { h <- which(is.na(d[[j]])); if (!length(h)) next
    D <- vapply(mi$datasets, function(q) as.numeric(q[[j]][h]), numeric(length(h))); D <- matrix(D, length(h)); tv <- as.numeric(full[[j]][h])
    if (is.factor(full[[j]])) { K <- nlevels(full[[j]]); P <- vapply(1:K, function(k) rowMeans(D == k), numeric(length(h))); P <- matrix(P, length(h))
      cells <- rbind(cells, data.frame(trait = j, class = rep(1:K, each = length(h)), p = c(P), hit = c(outer(tv, 1:K, "==")), lo = NA, hi = NA, t95 = NA))
    } else { g <- if (j %in% c("count", "zi")) log1p else if (j == "prop") qlogis else identity
      jit <- if (j %in% c("count", "zi")) function(x) x + runif(length(x), -.5, .5) else identity   # ties at random
      Dj <- matrix(jit(D), nrow(D)); tj <- jit(tv); mD <- rowMeans(g(D)); sD <- apply(g(D), 1, sd)
      cells <- rbind(cells, data.frame(trait = j, class = NA, p = NA, hit = NA, lo = rowMeans(Dj < tj) == 0, hi = rowMeans(Dj < tj) == 1, t95 = abs(g(tv) - mD) <= qt(.975, M - 1) * sqrt(1 + 1 / M) * sD)) } }
  # regressions
  E <- eigen(R, symmetric = TRUE); reg <- NULL
  add <- function(lab, ty, yv, xv) {
    fit <- function(q, E, ty) pgls(q[[yv]], des(q[[xv]], ty), E)
    f0 <- fit(full, E, ty); fs <- lapply(mi$datasets, fit, E = E, ty = ty)
    fs <- with_imputations(structure(mi, class = class(mi)), function(q) fit(q, E, ty), .progress = FALSE)
    po <- tryCatch(pool_mi(fs, coef_fun = function(f) f$b, vcov_fun = function(f) { V <- f$V; dimnames(V) <- list(names(f$b), names(f$b)); V }, df_fun = function(f) f$df), error = function(e) conditionMessage(e))
    if (is.character(po)) stop(po)
    cc <- which(!is.na(d[[yv]]) & !is.na(d[[xv]])); fc <- tryCatch({ dd <- d[cc, ]; fit(dd, eigen(R[cc, cc], symmetric = TRUE), ty) }, error = function(e) NULL)
    nm <- names(f0$b)[-1]; k <- match(nm, po$term); se0 <- sqrt(diag(f0$V))[-1]
    reg <<- rbind(reg, data.frame(id, reg = lab, term = nm, full = f0$b[-1], full_se = se0, full_df = f0$df, est = po$estimate[k], se = po$std.error[k], df = po$df[k], fmi = po$fmi[k],
      cc = if (is.null(fc)) NA else fc$b[match(nm, names(fc$b))], cc_se = if (is.null(fc)) NA else sqrt(diag(fc$V))[match(nm, names(fc$b))], lam_full = f0$lam, lam_mi = mean(vapply(unclass(fs), `[[`, 0, "lam"))))
  }
  suppressWarnings(if (type == "mixed") {
    add("y~yes", "yes", "y", "yes"); add("y~count", "count", "y", "count"); add("y~ord", "ord", "y", "ord"); add("y~class", "class", "y", "class"); add("y~zi", "zi", "y", "zi"); add("y~v", "cont", "y", "v")
  } else { add("v~x", type, "v", type); add("y~x", type, "y", type); add("y~v", "cont", "y", "v") })
  # association of two filled traits: Pearson correlation of scores, all species and those with both hidden
  asc <- NULL; tr2 <- setdiff(names(d), "v"); sc <- function(q, j) if (j == "class") as.numeric(q[[j]] == "a") else if (j %in% c("count", "zi")) log1p(q[[j]]) else if (j == "prop") qlogis(q[[j]]) else as.numeric(q[[j]])
  for (i in seq_along(tr2)[-1]) for (j in seq_len(i - 1)) { u <- tr2[i]; v <- tr2[j]; h <- is.na(d[[u]]) & is.na(d[[v]]); r <- function(q, k = TRUE) suppressWarnings(cor(sc(q, u)[k], sc(q, v)[k]))
    asc <- rbind(asc, data.frame(id, a = v, b = u, full = r(full), mi = mean(vapply(mi$datasets, r, 0), na.rm = TRUE), full_h = r(full, h), mi_h = mean(vapply(mi$datasets, r, 0, k = h), na.rm = TRUE), nh = sum(h))) }
  list(cells = cbind(id, cells), reg = reg, asc = asc, run = data.frame(id, sec = sec, conv = mi$posterior$converged, ok = mi$posterior$sampling$ok, nwarn = length(w), warn = paste(unique(substr(w, 1, 60)), collapse = "|")))
}
for (it in t1:t2) { f <- file.path(out, sprintf("t%04d.rds", it)); if (file.exists(f)) next
  J <- expand.grid(s = seq_len(nrow(S)), type = types, stringsAsFactors = FALSE)
  r <- parallel::mclapply(seq_len(nrow(J)), function(i) tryCatch(one(J$s[i], J$type[i], it), error = function(e) list(bad = data.frame(S[J$s[i], ], type = J$type[i], it = it, set = as.integer(rownames(S)[J$s[i]]), msg = paste("SIM", conditionMessage(e))))), mc.cores = cores, mc.preschedule = FALSE)
  b <- function(k) do.call(rbind, lapply(r, `[[`, k)); saveRDS(sapply(c("cells", "reg", "asc", "run", "bad"), b, simplify = FALSE), f); cat(it, format(Sys.time()), "\n") }
