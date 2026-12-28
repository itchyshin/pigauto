# Tables that do not flatter the prior of the correlations (RULES.md of reml-prior-20261227).
# From the server folder ~/hsq_work/pigauto-recovery-tests-20261224, one command:
#   bash rev/remlq/go.sh <lib> <arm> [batch] [more arguments of this script]
# <arm> is a label, or label:method (a draws_method of multi_impute(); default "joint").
# The arm "base" is the full table and the measured rows only (no imputation).
# batch = 1: the tables of the reference run; 2, 3, ...: new tables of the same kind.
# Other arguments: ids (rows of settings.csv), reps, cores, hours, out, free (GB of memory to leave).
# One file per arm, batch, setting and table (base: per setting); files that exist are skipped.
a <- strsplit(commandArgs(TRUE), "=", fixed = TRUE)
a <- setNames(lapply(a, `[`, 2L), vapply(a, `[`, "", 1L))
get1 <- function(k, d) if (is.null(a[[k]])) d else a[[k]]
.libPaths(c(file.path("lib", get1("lib", "remlq0")), .libPaths()))
suppressMessages({library(pigauto); library(parallel)})
options(pigauto.device = "cpu")
M <- 20L
out <- get1("out", "rev/remlq/out"); dir.create(out, FALSE, TRUE)
S <- read.csv(get1("settings", "rev/remlq/settings.csv"), stringsAsFactors = FALSE)
S <- S[match(eval(parse(text = get1("ids", "S$id[S$K %in% c(3, 5)]"))), S$id), ]
reps <- eval(parse(text = get1("reps", "1:200"))); batch <- as.integer(get1("batch", "1"))
arm <- strsplit(get1("arm", "base"), ":", fixed = TRUE)[[1L]]; label <- arm[1L]; method <- if (length(arm) > 1L) arm[2L] else "joint"
stop_at <- Sys.time() + 3600 * as.numeric(get1("hours", "2.8")); leave <- as.numeric(get1("free", "25"))

# ---- one table --------------------------------------------------------------
# Correlations of x1..xk and y in each part (tree and rest) before the shares are applied.
pattern_R <- function(p, K) {
  R <- diag(K)
  if (p == "E") R[] <- .6
  if (p == "U") { b <- if (K <= 3) c(1, K) else c(1, 2, K); R[b, b] <- .6 }     # one block with y in it, the rest unrelated
  if (p == "S") {                                                              # signs that no turn of the traits makes alike
    v <- list(`2` = -.5, `3` = c(.2, .6, -.5), `4` = c(.2, .6, .2, -.5, .2, .2),
              `5` = c(.6, -.5, -.5, .2, .2, .2, .6, .6, -.5, .2))[[as.character(K)]]
    R[upper.tri(R)] <- v; R <- pmax(R, t(R)) + pmin(R, t(R))
  }
  diag(R) <- 1; R
}
# x1..xk are tree part + rest with their tree shares; y = b x + residual with its own share, so the
# slopes are exact in every setting and the analysis model is right (as in reml-ref).
shares <- function(s) if (s$lam == "mixed") switch(as.character(s$K), `2` = c(.1, 1), `3` = c(.1, .5, 1), `4` = c(.1, .5, 1, .5), `5` = c(.1, .5, 1, .5, 1)) else rep(as.numeric(s$lam), s$K)
truth <- function(s) {
  K <- s$K; k <- K - 1L; R <- pattern_R(s$pattern, K); lam <- shares(s)
  X <- R[1:k, 1:k, drop = FALSE]; b <- drop(solve(X, R[1:k, K])); v <- 1 - sum(b * R[1:k, K])
  part <- function(l) { D <- diag(sqrt(l[1:k]), k); A <- rbind(cbind(D, 0), c(drop(b %*% D), sqrt(v * l[K]))); A %*% rbind(cbind(X, 0), c(numeric(k), 1)) %*% t(A) }
  P <- part(lam); E <- part(1 - lam)
  list(b = setNames(b, paste0("x", 1:k)), X = X, v = v, lam = lam, cor = cov2cor(P + E), share = diag(P) / diag(P + E))
}
seed_of <- function(s, rep) 20000000L + batch * 1000000L + s$id * 1000L + rep
make_table <- function(s, rep) {
  set.seed(seed_of(s, rep)); t <- truth(s); n <- s$n; K <- s$K; k <- K - 1L; lam <- t$lam
  tr <- ape::rphylo(n, 1, 0); C <- cov2cor(ape::vcv(tr)); L <- t(chol(C)); U <- chol(t$X)
  X <- L %*% matrix(rnorm(n * k), n) %*% U %*% diag(sqrt(lam[1:k]), k) + matrix(rnorm(n * k), n) %*% U %*% diag(sqrt(1 - lam[1:k]), k)
  y <- drop(X %*% t$b) + sqrt(t$v) * drop(sqrt(lam[K]) * L %*% rnorm(n) + sqrt(1 - lam[K]) * rnorm(n))
  d <- data.frame(X, y); names(d) <- c(names(t$b), "y"); rownames(d) <- tr$tip.label
  g <- d
  if (s$gaps == "random") for (j in seq_along(g)) g[runif(n) < .3, j] <- NA
  else {                                   # all but x1, more often at high x1
    z <- 1.5 * drop(scale(d$x1)); p <- plogis(z + uniroot(function(q) mean(plogis(q + z)) - .3, c(-20, 20))$root)
    for (j in setdiff(names(g), "x1")) g[runif(n) < p, j] <- NA
  }
  c(list(tree = tr, C = C, full = d, gaps = g), t)
}

# ---- the analysis: phylogenetic regression, REML, Pagel's lambda estimated (reml-ref) ---
prep <- function(C) { e <- eigen(C, symmetric = TRUE); list(U = e$vectors, v = pmax(e$values, 0)) }
plm <- function(d, ei) {
  y <- drop(crossprod(ei$U, d$y))
  X <- crossprod(ei$U, cbind(`(Intercept)` = 1, as.matrix(d[setdiff(names(d), "y")])))
  n <- length(y); p <- ncol(X)
  at <- function(l) {
    v <- l * ei$v + 1 - l + 1e-10
    A <- crossprod(X, X / v); h <- chol(A)
    b <- backsolve(h, backsolve(h, crossprod(X, y / v), transpose = TRUE))
    s2 <- sum((y - X %*% b)^2 / v) / (n - p)
    list(f = (n - p) * log(s2) + sum(log(v)) + 2 * sum(log(diag(h))), b = drop(b), h = h, s2 = s2)
  }
  g <- seq(0, 1, .05); f <- vapply(g, function(l) at(l)$f, 0); i <- which.min(f)
  o <- optimize(function(l) at(l)$f, c(max(0, g[i] - .05), min(1, g[i] + .05)), tol = 1e-5)
  l <- if (o$objective < f[i]) o$minimum else g[i]
  z <- at(l)
  list(coef = setNames(z$b, colnames(X)), vcov = structure(z$s2 * chol2inv(z$h), dimnames = list(colnames(X), colnames(X))),
       lambda = l, df = n - p)
}
direct <- function(d, C) {
  f <- plm(d, prep(C)); se <- sqrt(diag(f$vcov)); q <- qt(.975, f$df)
  data.frame(term = names(f$coef), est = f$coef, se = se, lo = f$coef - q * se, hi = f$coef + q * se, df = f$df, fmi = 0)
}
iscore <- function(lo, hi, x) hi - lo + 40 * (pmax(lo - x, 0) + pmax(x - hi, 0))
slope_rows <- function(z, t) { z <- z[z$term != "(Intercept)", ]; z$truth <- t$b[z$term]; rownames(z) <- NULL; z }

# ---- what the joint draws believed about the covariances ----------------------
# .joint_pmm_tree_draws() is made to hand over its own frame when it returns: the package is not
# changed on disk, no random number is used, and the draws are the same. Read from it: the weighted
# points (or the short chains) that the m draws were picked from, turned into total correlations.
seen <- NULL
look <- function(e) seen <<- tryCatch({
  cor_at <- function(x) { m <- e$en$mats(x); T <- cov2cor(m$Sp + m$Sr); c(T[upper.tri(T)], diag(m$Sp) / diag(m$Sp + m$Sr)) }
  pr <- e$prof; warm <- e$warm; V <- NULL; w <- NULL
  if (!is.null(warm)) { V <- warm$v; w <- rep(1, nrow(V)) }
  else if (!is.null(pr) && is.function(e$from_v)) { o <- pr$w > max(pr$w) * 1e-4; V <- pr$v[o, , drop = FALSE]; w <- pr$w[o] }
  if (is.null(V) && !is.null(e$direct)) { V <- e$direct$exact(400L); w <- rep(1, 400L) }      # (28 December 2026: the draws around the fit)
  P <- t(apply(e$pars, 1L, cor_at))
  Q <- if (is.null(V)) P else t(apply(V, 1L, function(v) cor_at(e$from_v(v)))); if (is.null(w)) w <- rep(1, nrow(P))
  hy <- e$en$hyper
  list(names = colnames(e$fit$mu), Q = Q, w = w / sum(w), P = P, fit = cor_at(e$en$par), hyper = hy[intersect(names(hy), c("m", "tau", "centre", "spread", "mix"))],
       check = c(khat = pr$khat, ess = pr$ess), ok = isTRUE(pr$ok), rounds = pr$rounds, evals = pr$evals, warm = !is.null(warm),
       turns = warm$turns, wevals = warm$evals)
}, error = function(err) conditionMessage(err))
if (label != "base") local({
  f <- get(".joint_pmm_tree_draws", asNamespace("pigauto")); stopifnot(!any(all.names(body(f)) == "on.exit"))
  body(f) <- bquote({ on.exit(.(look)(environment())); .(body(f)) })
  assignInNamespace(".joint_pmm_tree_draws", f, "pigauto")
})
wq <- function(x, w, p) { o <- order(x); approx(cumsum(w[o]) - w[o] / 2, x[o], p, rule = 2, ties = "ordered")$y }

base <- function(s) {
  file <- file.path(out, sprintf("base_b%d_%03d.rds", batch, s$id)); if (file.exists(file)) return("skip")
  r <- lapply(reps, function(rep) {
    t <- make_table(s, rep); o <- complete.cases(t$gaps); key <- data.frame(id = s$id, rep = rep)
    f <- cbind(arm = "full", key, slope_rows(direct(t$full, t$C), t))
    r <- tryCatch(cbind(arm = "rows", key, slope_rows(direct(t$gaps[o, ], t$C[o, o]), t)), error = function(e) NULL)
    list(slopes = rbind(f, r), run = data.frame(arm = c("full", "rows"), key, rows = c(nrow(t$full), sum(o)), error = c(NA, if (is.null(r)) "too few rows" else NA)))
  })
  saveRDS(list(slopes = do.call(rbind, lapply(r, `[[`, "slopes")), run = do.call(rbind, lapply(r, `[[`, "run"))), file)
  "done"
}
free_gb <- function() as.numeric(sub("[^0-9]*([0-9]+).*", "\\1", grep("MemAvailable", readLines("/proc/meminfo"), value = TRUE))) / 2^20
one <- function(s, rep) {
  file <- file.path(out, sprintf("%s_b%d_%03d_%04d.rds", label, batch, s$id, rep)); if (file.exists(file)) return("skip")
  while (free_gb() < leave && Sys.time() < stop_at) Sys.sleep(runif(1, 5, 20))
  if (Sys.time() > stop_at) return("late")
  t <- make_table(s, rep); key <- data.frame(arm = label, id = s$id, rep = rep); K <- s$K; up <- upper.tri(diag(K))
  warn <- msg <- character(0); err <- NA_character_; slopes <- cells <- cors <- keep_seen <- NULL; conv <- ok <- NA; rhat <- ess <- sec <- cpu <- NA_real_
  tryCatch(withCallingHandlers({
    t0 <- proc.time()
    mi <- multi_impute(t$gaps, t$tree, m = M, draws_method = method, seed = seed_of(s, rep), log_transform = FALSE, verbose = FALSE)
    dt <- proc.time() - t0; sec <- dt[[3L]]; cpu <- sum(dt[c(1, 2, 4, 5)])
    if (!identical(mi$draws_method, method)) stop("another method was used: ", mi$draws_method)
    conv <- isTRUE(mi$posterior$converged); ok <- mi$posterior$sampling$ok %||% NA
    # correlations
    if (method == "posterior") {
      Ps <- mi$posterior$params; nm <- dimnames(Ps$Sigma_P)[[1L]] %||% names(t$gaps)
      Q <- t(vapply(seq_len(dim(Ps$Sigma_P)[3L]), function(i) { T <- cov2cor(Ps$Sigma_P[, , i] + Ps$Sigma_E[, , i]); c(T[up], diag(Ps$Sigma_P[, , i]) / diag(Ps$Sigma_P[, , i] + Ps$Sigma_E[, , i])) }, numeric(sum(up) + K)))
      sn <- list(names = nm, Q = Q, w = rep(1 / nrow(Q), nrow(Q)), P = Q[mi$posterior$draw_index, , drop = FALSE], fit = rep(NA_real_, ncol(Q)))
      dg <- mi$posterior$diagnostics; rhat <- max(dg$rhat, na.rm = TRUE); ess <- min(dg$ess_bulk, na.rm = TRUE)
    } else { if (is.character(seen)) stop("look: ", seen); sn <- seen; rhat <- mi$posterior$sampling$rhat %||% NA; ess <- mi$posterior$sampling$ess %||% NA
      keep_seen <- sn[c("check", "ok", "rounds", "evals", "warm", "turns", "wevals", "hyper")] }
    stopifnot(setequal(sn$names, names(t$gaps)))
    o <- match(sn$names, names(t$gaps)); Tt <- t$cor[o, o]; ij <- which(up, arr.ind = TRUE); np <- nrow(ij)
    q <- apply(sn$Q, 2L, wq, w = sn$w, p = c(.025, .975)); mn <- colSums(sn$Q * sn$w); z <- atanh(sn$P[, seq_len(np), drop = FALSE])
    half <- qt(.975, M - 1) * apply(z, 2L, sd) * sqrt(1 + 1 / M)
    cors <- data.frame(key, what = c(rep("cor", np), rep("share", K)), a = c(sn$names[ij[, 1L]], sn$names), b = c(sn$names[ij[, 2L]], sn$names),
                       truth = c(Tt[up], t$share[o]), mean = mn, sd = sqrt(colSums(sweep(sn$Q, 2L, mn)^2 * sn$w)), lo = q[1L, ], hi = q[2L, ], fit = sn$fit,
                       lo20 = c(tanh(colMeans(z) - half), rep(NA, K)), hi20 = c(tanh(colMeans(z) + half), rep(NA, K)))
    ei <- prep(t$C); stopifnot(identical(rownames(mi$datasets[[1L]]), rownames(t$full)))
    fits <- with_imputations(mi, plm, ei = ei, .progress = FALSE)
    p <- pool_mi(fits, coef_fun = function(f) f$coef, vcov_fun = function(f) f$vcov, df_fun = function(f) f$df)
    slopes <- cbind(key, slope_rows(data.frame(term = p$term, est = p$estimate, se = p$std.error, lo = p$conf.low, hi = p$conf.high, df = p$df, fmi = p$fmi), t))
    cells <- do.call(rbind, lapply(names(t$full), function(v) {
      g <- which(is.na(t$gaps[[v]])); if (!length(g)) return(NULL)
      D <- matrix(vapply(mi$datasets, function(x) x[[v]][g], numeric(length(g))), nrow = length(g))
      x <- t$full[[v]][g]; m1 <- rowMeans(D); h <- qt(.975, M - 1) * apply(D, 1, sd) * sqrt(1 + 1 / M)
      data.frame(key, trait = v, gaps = length(g), cover = mean(abs(x - m1) <= h), score = mean(iscore(m1 - h, m1 + h, x)), width = mean(2 * h), mse = mean((x - m1)^2))
    }))
  }, warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") },
     message = function(m) { msg <<- c(msg, conditionMessage(m)); invokeRestart("muffleMessage") }), error = function(e) err <<- conditionMessage(e))
  run <- data.frame(key, method = method, sec = sec, cpu = cpu, converged = conv, ok = ok, rhat = rhat, ess = ess, first_ok = keep_seen$ok %||% NA, short_chains = keep_seen$warm %||% NA,
                    khat = unname(keep_seen$check["khat"]) %||% NA, worth = unname(keep_seen$check["ess"]) %||% NA, rounds = keep_seen$rounds %||% NA,
                    evals = keep_seen$evals %||% NA, warnings = paste(unique(warn), collapse = " | "), messages = paste(unique(trimws(msg)), collapse = " | "), error = err)
  tmp <- paste0(file, ".part"); saveRDS(list(run = run, slopes = slopes, cells = cells, cors = cors, hyper = keep_seen$hyper), tmp); file.rename(tmp, file)
  if (is.na(err)) "done" else paste("stopped:", substr(err, 1, 60))
}
`%||%` <- function(x, y) if (is.null(x) || !length(x)) y else x
cores <- as.integer(get1("cores", "40"))
if (!interactive() && is.null(a$source_only)) {
  if (label == "base") r <- mclapply(seq_len(nrow(S)), function(i) base(S[i, ]), mc.cores = cores, mc.preschedule = FALSE)
  else {                                     # by table, so that a run that is cut short has every setting
    J <- expand.grid(s = seq_len(nrow(S)), rep = reps); J <- J[!file.exists(file.path(out, sprintf("%s_b%d_%03d_%04d.rds", label, batch, S$id[J$s], J$rep))), ]
    r <- mclapply(seq_len(nrow(J)), function(i) one(S[J$s[i], ], J$rep[i]), mc.cores = cores, mc.preschedule = FALSE)
  }
  cat(format(Sys.time()), "\n"); print(table(vapply(r, function(x) if (is.character(x) && length(x) == 1L) x else "crashed", "")))
}
