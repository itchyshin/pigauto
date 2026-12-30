# Second round: no network; network with one width for each trait (B0); network with q times the SE of the gap (B).
# B0 and B are two predictions of the same fit; both have change A.
# Usage: Rscript net-sim2.R <lib> <out.rds> <reps> <cores> [offset] [only n]
a <- commandArgs(TRUE); lib <- a[1]; out <- a[2]; R0 <- as.integer(a[3]); nc <- as.integer(a[4]); off <- if (length(a) > 4) as.integer(a[5]) else 0L; only <- if (length(a) > 5) as.integer(strsplit(a[6], ",")[[1]]) else c(100L, 300L, 1000L)
src <- readLines("defaults-sim.R"); .libPaths(c(file.path(getwd(), "lib", lib), .libPaths())); options(pigauto.device = "cpu")
suppressMessages({library(pigauto); library(ape); library(parallel)}); torch::torch_set_num_threads(1)
i1 <- grep("^halfC", src); i2 <- grep("^arms <-", src); eval(parse(text = src[i1:(i2 - 1)]))
isc <- function(y, l, u, a = .05) (u - l) + 2 / a * (pmax(l - y, 0) + pmax(y - u, 0))
run <- function(s, seed) { g <- if (s$kind == "bird") bird(s$mech, seed) else gen(s, seed); x <- g$d; for (j in seq_along(x)) x[g$M[, j], j] <- NA
  if (any(colSums(!is.na(x)) < 15) || !any(g$M)) return(NULL)
  do.call(rbind, lapply(c(FALSE, TRUE), function(net) { w <- character(); t0 <- proc.time()[[3]]
    r <- tryCatch(withCallingHandlers(suppressMessages(impute(x, g$tree, trait_types = g$types, log_transform = s$kind == "bird", seed = 1L, verbose = FALSE, gnn = net)), warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") }), error = function(e) conditionMessage(e)); sec <- proc.time()[[3]] - t0
    base <- data.frame(net = net, arm = if (net) "B" else "none", out = NA_real_, trait = "ERROR", type = "", n_hid = NA_real_, shift = NA_real_, rmse = NA_real_, cov = NA_real_, wid = NA_real_, is = NA_real_, acc = NA_real_, gate = NA_real_, rule = NA_character_, sec = sec, warn = paste(unique(substr(w, 1, 90)), collapse = " | "))
    if (is.character(r)) { base$type <- substr(r, 1, 150); return(base) }
    one <- function(p) { id <- rownames(g$d); lo <- if (is.null(p$interval_lower)) p$conformal_lower else p$interval_lower; hi <- if (is.null(p$interval_upper)) p$conformal_upper else p$interval_upper; gt <- r$fit$calibrated_gates; bey <- p$beyond_range
    do.call(rbind, lapply(r$data$trait_map, function(t) { j <- match(t$name, names(g$d)); h <- g$M[, j]; if (sum(h) < 2) return(NULL); sp <- id[h]; tr <- g$d[h, j]; fi <- r$completed[sp, t$name]; o <- base; o$trait <- t$name; o$type <- t$type; o$n_hid <- sum(h); if (!is.null(gt)) o$gate <- mean(gt[t$latent_cols]); o$rule <- if (is.null(p$interval_method)) NA else unname(p$interval_method[t$name])
      if (t$type %in% c("continuous", "count", "proportion")) { L <- if (t$type == "count") log1p else if (isTRUE(t$log_transform)) log else identity; sdv <- sd(L(g$d[, j]), na.rm = TRUE); e <- (L(fi) - L(tr)) / sdv; o$shift <- mean(e); o$rmse <- sqrt(mean(e^2)); l <- lo[sp, t$name]; u <- hi[sp, t$name]; if (t$type == "count") l <- pmax(l, 0); if (isTRUE(t$log_transform)) l <- pmax(l, 1e-12); l <- L(l) / sdv; u <- L(u) / sdv; y <- L(tr) / sdv; o$cov <- mean(y >= l - 1e-9 & y <= u + 1e-9); o$wid <- mean(u - l); o$is <- mean(isc(y, l, u)); if (!is.null(bey)) o$out <- mean(is.finite(bey[sp, t$name]) & bey[sp, t$name] > 0) } else o$acc <- mean(as.character(fi) == as.character(tr))
      o })) }
    if (!net) return(one(r$prediction))
    b <- one(r$prediction); options(pigauto.network_width = "single"); on.exit(options(pigauto.network_width = NULL)); b0 <- one(suppressWarnings(predict(r$fit))); if (is.null(b0)) return(NULL); b0$arm <- "B0"; rbind(b, b0) })) }
S <- list(); add <- function(...) S[[length(S) + 1L]] <<- list(...)
for (n in only) { for (m in c("mcar", "mar", "clade_y")) { add(kind = "curved", n = n, p = 2L, lam = list(c(.5, .5)), rho = 0, mech = m); add(kind = "plain", n = n, p = 2L, lam = list(c(.5, .5)), rho = .7, mech = m) }
  add(kind = "plain", n = n, p = 2L, lam = list(c(.5, .5)), rho = 0, mech = "mar"); if (n < 1000L) for (m in c("mcar", "mar")) add(kind = "mixed", n = n, p = 6L, lam = list(.7), rho = .5, mech = m) }
if (300L %in% only) for (m in c("mcar", "mar", "clade_all")) add(kind = "bird", n = 300L, p = 7L, lam = list(NA), rho = NA, mech = m)
J <- expand.grid(i = seq_along(S), rep = off + seq_len(R0)); J <- J[order(J$rep, -vapply(S[J$i], function(s) s$n * s$p, 1)), ]
t0 <- Sys.time(); res <- mclapply(seq_len(nrow(J)), function(k) { s <- S[[J$i[k]]]; r <- tryCatch(run(s, 200000L * (s$n + match(s$kind, c("curved", "plain", "mixed", "bird"))) %% 1000003L + 7919L * J$i[k] + J$rep[k]), error = function(e) data.frame(net = NA, trait = "ERROR", type = substr(conditionMessage(e), 1, 150))); if (is.null(r)) return(NULL); cbind(kind = s$kind, n = s$n, rho = s$rho, mech = s$mech, rep = J$rep[k], r) }, mc.cores = nc, mc.preschedule = FALSE)
ok <- vapply(res, is.data.frame, TRUE); cat("lost jobs", sum(!ok & !vapply(res, is.null, TRUE)), "\n"); al <- unique(unlist(lapply(res[ok], names))); res <- do.call(rbind, lapply(res[ok], function(r) { r[setdiff(al, names(r))] <- NA; r[al] })); saveRDS(res, out)
cat("jobs", nrow(J), "minutes", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n"); print(table(res$arm, res$trait == "ERROR"))
