# How many hidden classes can be got right? pigauto against simple rules and random forests, on the same gaps
suppressMessages({library(pigauto); library(ape); library(parallel); library(ranger)}); options(warn = -1); arg <- commandArgs(TRUE)[1]
get1 <- function(nm) { e <- new.env(); data(list = nm, package = "pigauto", envir = e); get(ls(e)[1], e) }
big <- arg == "full"; d <- get1(if (big) "avonet_full" else "avonet300"); tr <- get1(if (big) "tree_full" else "tree300")
if ("Species_Key" %in% names(d)) { rownames(d) <- d$Species_Key; d$Species_Key <- NULL }; for (v in names(d)) if (is.character(d[[v]])) d[[v]] <- factor(d[[v]])
sp <- intersect(tr$tip.label, rownames(d)); tr <- keep.tip(tr, sp); d <- d[tr$tip.label, ]; n <- nrow(d); cat("species", n, "\n"); print(sapply(d, function(x) sum(is.na(x)))); num <- names(d)[sapply(d, is.numeric)]
D <- cophenetic(tr); D <- D[rownames(d), rownames(d)]; top <- max(D); pcs <- if (!big) { e <- eigen(1 - D / top, symmetric = TRUE); e$vectors[, 1:30] %*% diag(sqrt(pmax(e$values[1:30], 0))) }
grp <- { p <- prop.part(tr); l <- lengths(p); lapply(p[l >= 8 & l <= 40], function(i) tr$tip.label[i]) }
share <- function(y, use, h) { Y <- model.matrix(~ y0 - 1, data.frame(y0 = y[use])); W <- exp(-D[, use] / (top * h)); W[cbind(match(use, rownames(D)), seq_along(use))] <- 0; P <- W %*% Y; P / pmax(rowSums(P), 1e-300) }
one <- function(i, trait, pattern, frac) { set.seed(i); y <- setNames(d[[trait]], rownames(d)); m <- round(n * frac)
  hid <- if (pattern == "scattered") sample(rownames(d), m) else { h <- character(0); while (length(h) < m) h <- union(h, grp[[sample(length(grp), 1)]]); h }; hid <- hid[!is.na(y[hid])]
  use <- setdiff(names(y)[!is.na(y)], hid); g <- d; g[hid, trait] <- NA; acc <- function(p) mean(as.character(p) == as.character(y[hid])); o <- c(majority = acc(rep(names(which.max(table(y[use]))), length(hid))))
  o["nearest relative"] <- acc(y[use][apply(D[hid, use], 1, which.min)])
  X <- d[setdiff(names(d), trait)]; X[num] <- log(X[num]); for (v in names(X)) if (anyNA(X[[v]])) X[[v]] <- if (is.numeric(X[[v]])) ifelse(is.na(X[[v]]), median(X[[v]], na.rm = TRUE), X[[v]]) else factor(ifelse(is.na(X[[v]]), "none", as.character(X[[v]])))
  F <- cbind(X, a = share(y, use, .02), b = share(y, use, .1)); if (!big) F <- cbind(F, pc = pcs); names(F) <- make.names(names(F), unique = TRUE); X2 <- X
  rf <- function(F) { r <- ranger(y = droplevels(y[use]), x = F[use, ], num.trees = 1000, num.threads = 1, seed = i); acc(predict(r, F[hid, ], num.threads = 1)$predictions) }
  o["forest, other traits"] <- rf(X2); o["forest, traits + tree"] <- rf(F)
  r <- suppressMessages(impute(g, tr, seed = i, verbose = FALSE)); o["pigauto"] <- acc(completed_data(r)[hid, trait]); P <- r$prediction$probabilities[[trait]]; P <- P[match(hid, if (is.null(rownames(P))) rownames(d) else rownames(P)), ]; c1 <- apply(P, 1, max); ok <- as.character(completed_data(r)[hid, trait]) == as.character(y[hid])
  o["pigauto says"] <- mean(c1); o["share sure (>.9)"] <- mean(c1 > .9); o["right when sure"] <- mean(ok[c1 > .9]); o["right when <.9"] <- mean(ok[c1 <= .9])
  if (!big) { r2 <- suppressMessages(impute(g, tr, seed = i, trait_model = "older", verbose = FALSE)); o["older model"] <- acc(completed_data(r2)[hid, trait]) }; o }
R <- if (big) 5 else 30
for (t in c("Trophic.Level", "Primary.Lifestyle")) for (p in c("scattered", "groups")) for (f in if (big) c(.1, .4) else c(.1, .4)) { t0 <- Sys.time(); r <- mclapply(1:R, function(i) tryCatch(one(i, t, p, f), error = function(e) conditionMessage(e)), mc.cores = min(R, 30)); ok <- sapply(r, is.numeric); if (any(!ok)) print(r[[which(!ok)[1]]]); if (any(ok)) { cat("\n##", n, "species,", t, p, "hidden", f, "sets", sum(ok), "min", round(as.numeric(Sys.time() - t0, units = "mins"), 1), "\n"); print(round(rowMeans(do.call(cbind, r[ok]), na.rm = TRUE), 3)) }; flush.console() }
