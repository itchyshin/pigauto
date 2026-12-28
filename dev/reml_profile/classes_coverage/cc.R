# Coverage of pooled slopes with a yes/no or count x2, one row per species.
# args: mode (truth | run | sum) ids reps cores
a <- commandArgs(TRUE); mode <- a[1]
.libPaths(c("lib/fast16", .libPaths()))
suppressMessages({library(pigauto); library(parallel)})
dir <- "rowsreml/covclass"; M <- 20L
S <- read.csv(file.path(dir, "settings.csv"), stringsAsFactors = FALSE)
ids <- eval(parse(text = a[2])); reps <- eval(parse(text = a[3])); cores <- as.integer(a[4])
prep <- function(C) { e <- eigen(C, symmetric = TRUE); list(U = e$vectors, v = pmax(e$values, 0)) }
# phylogenetic regression by REML, Pagel's lambda estimated (as in remlq_new.R)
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
# regression codings: yes/no as 0/1; count as log1p (cod 1) and as the raw count (cod 2)
code <- function(d, type, cod) {
  d$x2 <- if (type == "yesno") as.integer(d$x2) - 1L else if (cod == 1L) log1p(d$x2) else as.numeric(d$x2); d }
cods <- function(type) if (type == "yesno") c("01") else c("log1p", "raw")
make <- function(s, seed, gaps = TRUE) {
  set.seed(seed); n <- s$n; lam <- if (s$lam == "mixed") c(.1, .5, 1) else rep(.5, 3)
  R <- matrix(s$r, 3, 3); diag(R) <- 1; X0 <- R[1:2, 1:2]; b <- solve(X0, R[1:2, 3]); v <- 1 - sum(b * R[1:2, 3])
  tr <- ape::rphylo(n, 1, 0); C <- cov2cor(ape::vcv(tr)); L <- t(chol(C)); U <- chol(X0)
  X <- L %*% matrix(rnorm(n * 2), n) %*% U %*% diag(sqrt(lam[1:2])) + matrix(rnorm(n * 2), n) %*% U %*% diag(sqrt(1 - lam[1:2]))
  y <- drop(X %*% b) + sqrt(v) * drop(sqrt(lam[3]) * L %*% rnorm(n) + sqrt(1 - lam[3]) * rnorm(n))
  d <- data.frame(x1 = X[, 1], x2 = X[, 2], y = y, row.names = tr$tip.label)
  d$x2 <- if (s$type == "yesno") factor(ifelse(X[, 2] > 0, "yes", "no"), c("no", "yes")) else as.integer(round(exp(1 + X[, 2])))
  g <- d
  if (gaps) {
    if (s$gaps == "random") for (j in 1:3) g[runif(n) < .3, j] <- NA
    else { z <- 1.5 * drop(scale(d$x1)); p <- plogis(z + uniroot(function(q) mean(plogis(q + z)) - .3, c(-20, 20))$root)
      for (j in c("x2", "y")) g[runif(n) < p, j] <- NA }
  }
  list(tree = tr, C = C, full = d, gaps = g)
}
rows_of <- function(d, ei, type, arm) do.call(rbind, lapply(seq_along(cods(type)), function(k) {
  f <- plm(code(d, type, k), ei); se <- sqrt(diag(f$vcov)); q <- qt(.975, f$df)
  data.frame(arm = arm, coding = cods(type)[k], term = names(f$coef), est = f$coef, se = se, lo = f$coef - q * se, hi = f$coef + q * se, fmi = 0, df = f$df)
}))
if (mode == "truth") {          # one truth per n, lam, r, type (gaps do not matter)
  for (i in ids) {
    s <- S[i, ]; f <- file.path(dir, sprintf("truth_%02d.rds", i)); if (file.exists(f)) next
    r <- mclapply(reps, function(k) { t <- make(s, 5e8 + i * 1e5 + k, FALSE); rows_of(t$full, prep(t$C), s$type, "truth") }, mc.cores = cores)
    r <- do.call(rbind, r); g <- aggregate(est ~ coding + term, r, function(x) c(mean(x), sd(x) / sqrt(length(x)), length(x)))
    saveRDS(data.frame(id = i, g[1:2], truth = g$est[, 1], truth_mcse = g$est[, 2], ntruth = g$est[, 3]), f)
  }
} else {
  one <- function(i, rep) {
    file <- file.path(dir, "full", sprintf("s%02d_%04d.rds", i, rep)); if (file.exists(file)) return("skip")
    if (Sys.time() > stop_at) return("late")
    s <- S[i, ]; seed <- 3e7 + i * 1e4 + rep; t <- make(s, seed); ei <- prep(t$C)
    warn <- msg <- character(0); err <- NA_character_; res <- NULL; sec <- cpu <- NA; samp <- list(); conv <- NA; cls <- NA_character_
    add <- function(x) res <<- rbind(res, x)
    guard <- function(e, what) withCallingHandlers(tryCatch(e, error = function(z) err <<- paste(c(if (!is.na(err)) err, paste0(what, ": ", conditionMessage(z))), collapse = " | ")),
      warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") },
      message = function(m) { msg <<- c(msg, trimws(conditionMessage(m))); invokeRestart("muffleMessage") })
    guard(add(rows_of(t$full, ei, s$type, "complete_table")), "full")
    guard({ o <- complete.cases(t$gaps); add(rows_of(t$gaps[o, ], prep(t$C[o, o]), s$type, "complete_rows")) }, "rows")
    guard({
      t0 <- proc.time(); mi <- multi_impute(t$gaps, t$tree, m = M, seed = seed, verbose = FALSE); dt <- proc.time() - t0
      sec <- dt[[3]]; cpu <- sum(dt[c(1, 2, 4, 5)]); samp <- mi$posterior$sampling; conv <- mi$posterior$converged; cls <- mi$draws_method
      stopifnot(identical(rownames(mi$datasets[[1]]), rownames(t$full)))
      for (k in seq_along(cods(s$type))) {
        fits <- with_imputations(mi, function(d, ei) plm(code(d, s$type, k), ei), ei = ei, .progress = FALSE)
        p <- pool_mi(fits, coef_fun = function(f) f$coef, vcov_fun = function(f) f$vcov, df_fun = function(f) f$df)
        add(data.frame(arm = "imputed", coding = cods(s$type)[k], term = p$term, est = p$estimate, se = p$std.error, lo = p$conf.low, hi = p$conf.high, fmi = p$fmi, df = p$df))
      }
    }, "mi")
    g1 <- function(k) { v <- samp[[k]]; if (is.null(v)) NA else v[1] }
    run <- data.frame(id = i, rep = rep, sec = sec, cpu = cpu, method = cls, converged = conv, way = as.character(g1("way")), ok = g1("ok"), chains = g1("chains"),
      khat = g1("khat"), ess = g1("ess"), sampling_names = paste(names(samp), collapse = ","), ncomplete = sum(complete.cases(t$gaps)),
      warnings = paste(unique(warn), collapse = " | "), messages = paste(unique(msg), collapse = " | "), error = err)
    saveRDS(list(run = run, slopes = if (!is.null(res)) cbind(id = i, rep = rep, res)), paste0(file, ".part")); file.rename(paste0(file, ".part"), file)
    if (is.na(err)) "done" else "error"
  }
  stop_at <- Sys.time() + 60 * as.numeric(a[5])
  dir.create(file.path(dir, "full"), FALSE)
  J <- expand.grid(i = ids, rep = reps)          # settings interleaved: a cut run has every setting
  r <- mclapply(seq_len(nrow(J)), function(k) one(J$i[k], J$rep[k]), mc.cores = cores, mc.preschedule = FALSE)
  print(table(vapply(r, function(x) paste(x)[1], "")))
}
