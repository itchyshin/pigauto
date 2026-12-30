# Compare possible defaults: fills (auto, auto with a margin, exact, joint model) and
# intervals (conformal, se). Usage: Rscript sim.R <out.rds> <reps> <cores> <scale of reps for n=1000> [offset]
a <- commandArgs(TRUE); out <- a[1]; R0 <- as.integer(a[2]); nc <- as.integer(a[3]); f1000 <- as.numeric(a[4]); off <- if (length(a) > 4) as.integer(a[5]) else 0L
.libPaths(c("lib/comb46", .libPaths())); options(pigauto.device = "cpu"); suppressMessages({library(pigauto); library(ape); library(parallel)})
halfC <- function(C, l) { R <- l * C; diag(R) <- 1; t(chol(R)) }
clades <- function(tree, n, frac, size = c(5, max(8, round(n * .15)))) { p <- prop.part(tree); p <- p[lengths(p) >= size[1] & lengths(p) <= size[2]]; h <- integer(); for (g in p[sample(length(p))]) { if (length(h) >= frac * n) break; h <- union(h, g) }; h }
gen <- function(s, seed) { set.seed(seed); n <- s$n
  tree <- rphylo(n, 1, 0); hc <- if (s$mech %in% c("clade_y", "clade_all")) clades(tree, n, .25) else integer()
  if (s$kind == "fast") { h1 <- hc; e <- tree$edge; inn <- vapply(seq_len(nrow(e)), function(i) { d <- if (e[i, 2] <= n) e[i, 2] else extract.clade(tree, e[i, 2])$tip.label; if (is.character(d)) d <- match(d, tree$tip.label); all(d %in% h1) }, TRUE); t2 <- tree; t2$edge.length[inn] <- 4 * t2$edge.length[inn]; V <- vcv(t2) / max(node.depth.edgelength(tree)) } else V <- cov2cor(vcv(tree))
  z <- matrix(rnorm(n * s$p), n); S <- matrix(s$rho, s$p, s$p); diag(S) <- 1; z <- z %*% chol(S)
  if (s$kind == "fast") { L <- t(chol(V)); Y <- L %*% z } else Y <- vapply(seq_len(s$p), function(j) drop(halfC(V, rep_len(s$lam[[1]], s$p)[j]) %*% z[, j]), numeric(n))
  if (s$kind == "curved") Y[, 2] <- (0.8 * (Y[, 1]^2 - 1) + Y[, 2]) / 1.5
  if (s$kind == "heavy") Y <- Y + matrix(rt(n * s$p, 3), n) * .4
  d <- as.data.frame(Y); names(d) <- paste0("y", seq_len(s$p)); types <- setNames(rep("continuous", s$p), names(d))
  if (s$kind == "mixed") { d$y3 <- factor(ifelse(Y[, 3] > .4, "b", "a")); d$y4 <- as.integer(round(exp(1 + .7 * Y[, 4]))); d$y5 <- ordered(cut(Y[, 5], c(-Inf, -.6, .6, Inf), labels = 1:3)); d$y6 <- factor(c("u", "v", "w")[max.col(cbind(Y[, 6], Y[, 6] * -.5 + rnorm(n, sd = .4), .2))]); types[3:6] <- c("binary", "count", "ordinal", "categorical") }
  rownames(d) <- tree$tip.label; M <- matrix(FALSE, n, s$p); targ <- if (s$p == 2) 2L else 2:s$p
  if (s$mech == "mcar") for (j in targ) M[, j] <- runif(n) < .3
  if (s$mech == "mar") for (j in targ) M[, j] <- runif(n) < plogis(-.9 + 2 * Y[, 1])
  if (s$mech == "mnar") M[, 2] <- runif(n) < plogis(-.9 + 1.5 * Y[, 2])
  if (s$mech == "clade_y") M[hc, targ] <- TRUE
  if (s$mech == "clade_all") M[hc, ] <- TRUE
  list(d = d, M = M, tree = tree, types = types) }
bird <- function(mech, seed) { e <- new.env(); data("avonet300", "tree300", package = "pigauto", envir = e); set.seed(seed); d <- e$avonet300; tree <- e$tree300; rownames(d) <- d$Species_Key; d <- d[tree$tip.label, setdiff(names(d), "Species_Key")]; n <- nrow(d); M <- matrix(FALSE, n, ncol(d)); w <- as.numeric(scale(log(d$Wing.Length))); w[is.na(w)] <- 0; k <- which(names(d) != "Wing.Length")
  if (mech == "mcar") M[] <- runif(length(M)) < .3
  if (mech == "mar") for (j in k) M[, j] <- runif(n) < plogis(-.9 + 2 * w)
  if (mech == "clade_all") M[clades(tree, n, .25), ] <- TRUE
  if (mech == "clade_y") M[clades(tree, n, .25), k] <- TRUE
  M[is.na(as.matrix(d))] <- FALSE; list(d = d, M = M, tree = tree, types = NULL) }
arms <- list(default = list(o = list()), margin = list(o = list(pigauto.route_margin_se = 2, pigauto.route_curve_guard = TRUE)), exact = list(o = list(), pm = "exact"), joint = list(o = list(pigauto.mar_shift = TRUE)))
isc <- function(y, l, u, a = .05) (u - l) + 2 / a * (pmax(l - y, 0) + pmax(y - u, 0))
run <- function(s, seed) { g <- if (s$kind == "bird") bird(s$mech, seed) else gen(s, seed); x <- g$d; for (j in seq_along(x)) x[g$M[, j], j] <- NA
  if (any(colSums(!is.na(x)) < 15) || !any(g$M)) return(NULL); lg <- s$kind == "bird"
  do.call(rbind, lapply(names(arms), function(a) { A <- arms[[a]]; op <- options(c(list(pigauto.mar_shift = NULL, pigauto.route_margin_se = NULL, pigauto.route_curve_guard = NULL), A$o)); on.exit(options(op)); w <- character(); t0 <- proc.time()[[3]]
    ar <- list(x, g$tree, trait_types = g$types, log_transform = lg, seed = 1L, verbose = FALSE, interval_method = "se"); if (!is.null(A$pm)) ar$predict_method <- A$pm
    r <- tryCatch(withCallingHandlers(suppressMessages(do.call(impute, ar)), warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") }), error = function(e) conditionMessage(e)); sec <- proc.time()[[3]] - t0
    if (is.character(r)) return(data.frame(arm = a, trait = "ERROR", type = substr(r, 1, 120), n_hid = NA, shift = NA, rmse = NA, mae = NA, cov_c = NA, wid_c = NA, is_c = NA, cov_s = NA, wid_s = NA, is_s = NA, rule = NA, route = NA, acc = NA, ls = NA, sec = sec, warn = length(w)))
    f2 <- r$fit; f2$interval_method <- "conformal"; pc <- suppressWarnings(suppressMessages(predict(f2))); p <- r$prediction; id <- rownames(g$d); tm <- r$data$trait_map; rt <- r$fit$model_config$predict_method_by_trait
    do.call(rbind, lapply(tm, function(t) { j <- match(t$name, names(g$d)); h <- g$M[, j]; if (sum(h) < 2) return(NULL); sp <- id[h]; tr <- g$d[h, j]; fi <- r$completed[sp, t$name]; o <- data.frame(arm = a, trait = t$name, type = t$type, n_hid = sum(h), shift = NA_real_, rmse = NA, mae = NA, cov_c = NA, wid_c = NA, is_c = NA, cov_s = NA, wid_s = NA, is_s = NA, rule = NA, route = if (is.null(rt)) NA else unname(rt[t$name]), acc = NA, ls = NA, sec = sec, warn = length(w))
      if (t$type %in% c("continuous", "count", "proportion")) { L <- if (t$type == "count") log1p else if (isTRUE(t$log_transform)) log else identity; sdv <- sd(L(g$d[, j]), na.rm = TRUE); e <- (L(fi) - L(tr)) / sdv; o$shift <- mean(e); o$rmse <- sqrt(mean(e^2)); o$mae <- mean(abs(e)); iv <- function(q) { l <- q$conformal_lower[sp, t$name]; u <- q$conformal_upper[sp, t$name]; if (t$type == "count") l <- pmax(l, 0); if (isTRUE(t$log_transform)) l <- pmax(l, 1e-12); l <- L(l) / sdv; u <- L(u) / sdv; y <- L(tr) / sdv; c(mean(y >= l - 1e-9 & y <= u + 1e-9), mean(u - l), mean(isc(y, l, u))) }; o[c("cov_c", "wid_c", "is_c")] <- iv(pc); o[c("cov_s", "wid_s", "is_s")] <- iv(p); o$rule <- if (is.null(p$interval_method)) NA else unname(p$interval_method[t$name])
      } else { o$acc <- mean(as.character(fi) == as.character(tr)); if (t$type %in% c("binary", "categorical")) { P <- p$probabilities[[t$name]]; pr <- if (is.matrix(P) || is.data.frame(P)) as.matrix(P)[cbind(match(sp, rownames(P)), match(as.character(tr), colnames(P)))] else { q <- if (is.null(names(P))) P[match(sp, rownames(p$imputed))] else P[sp]; ifelse(as.character(tr) == levels(factor(g$d[, j]))[2], q, 1 - q) }; o$ls <- -mean(log(pmax(pr, 1e-6))) } }
      o })) })) }
S <- list(); add <- function(...) S[[length(S) + 1L]] <<- list(...)
for (n in c(100L, 300L, 1000L)) { for (l in c(.1, .5, 1)) for (rho in c(0, .7)) for (m in c("mcar", "mar", "clade_y", "clade_all")) add(kind = "plain", n = n, p = 2L, lam = list(c(l, l)), rho = rho, mech = m)
  for (m in c("mcar", "mar")) { add(kind = "diff", n = n, p = 2L, lam = list(c(.1, 1)), rho = .7, mech = m); add(kind = "diff2", n = n, p = 2L, lam = list(c(1, .1)), rho = .7, mech = m); add(kind = "curved", n = n, p = 2L, lam = list(c(.5, .5)), rho = 0, mech = m) }
  for (m in c("mcar", "mar", "clade_all")) { add(kind = "heavy", n = n, p = 2L, lam = list(c(.7, .7)), rho = .6, mech = m); add(kind = "mixed", n = n, p = 6L, lam = list(.7), rho = .5, mech = m) }
  add(kind = "plain", n = n, p = 2L, lam = list(c(.5, .5)), rho = .7, mech = "mnar"); for (m in c("clade_y", "clade_all")) add(kind = "fast", n = n, p = 2L, lam = list(c(1, 1)), rho = .6, mech = m) }
for (m in c("mcar", "mar", "clade_y", "clade_all")) add(kind = "bird", n = 300L, p = 7L, lam = list(NA), rho = NA, mech = m)
J <- do.call(rbind, lapply(seq_along(S), function(i) data.frame(i, rep = off + seq_len(if (S[[i]]$n == 1000L) max(1, round(R0 * f1000)) else R0)))); J <- J[order(-vapply(S[J$i], function(s) s$n * s$p, 1)), ]
t0 <- Sys.time(); res <- mclapply(seq_len(nrow(J)), function(k) { s <- S[[J$i[k]]]; r <- tryCatch(run(s, 100000L * J$i[k] + J$rep[k]), error = function(e) data.frame(arm = "SCRIPT", trait = "ERROR", type = substr(conditionMessage(e), 1, 150))); if (is.null(r)) return(NULL); cbind(sc = J$i[k], kind = s$kind, n = s$n, lam = paste(s$lam[[1]], collapse = "/"), rho = s$rho, mech = s$mech, rep = J$rep[k], r) }, mc.cores = nc, mc.preschedule = FALSE)
bad <- !vapply(res, function(r) is.null(r) || is.data.frame(r), TRUE); cat("lost jobs", sum(bad), "\n"); al <- unique(unlist(lapply(res[!bad], names))); res <- do.call(rbind, lapply(res[!bad], function(r) if (is.null(r)) NULL else { r[setdiff(al, names(r))] <- NA; r[al] })); saveRDS(res, out)
cat("jobs", nrow(J), "minutes", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n"); print(table(res$arm, res$trait == "ERROR"))
