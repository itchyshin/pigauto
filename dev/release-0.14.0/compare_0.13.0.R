# The same tables with pigauto 0.13.0 and the present version: Rscript ver.R <lib> <tag>
a <- commandArgs(TRUE); suppressMessages({library(pigauto, lib.loc = a[1]); library(parallel)}); tag <- a[2]
one <- function(sc, s, n = 100) { set.seed(1000 * match(sc, c("random","related","clade","signal","mixed","rows","big")) + s)
  if (sc == "big") n <- 3000; tree <- ape::rcoal(n); C <- t(chol(cov2cor(ape::vcv(tree)))); q <- 5; S <- matrix(.6, q, q) + diag(.4, q); L <- chol(S)
  lam <- if (sc == "signal") c(.95, .1, .95, .1, .5) else rep(.7, q)
  Z <- sweep(C %*% matrix(rnorm(n * q), n) %*% L, 2, sqrt(lam), `*`) + sweep(matrix(rnorm(n * q), n) %*% L, 2, sqrt(1 - lam), `*`)
  colnames(Z) <- paste0("x", 1:q); k <- 3; d <- data.frame(Z[, 1:3], row.names = tree$tip.label)
  if (sc == "mixed") { d$b <- factor(ifelse(Z[, 4] > 0, "yes", "no")); d$c <- factor(letters[max.col(cbind(Z[, 5] - .3, matrix(rnorm(2 * n), n) * .7))]) }
  args <- list(tree = tree, log_transform = FALSE, verbose = FALSE, seed = 1L)
  if (sc == "rows") { r <- rep(seq_len(n), each = 3); w <- rnorm(3 * n); d <- data.frame(species = tree$tip.label[r], Z[r, 1:3] + .5 * matrix(rnorm(9 * n), 3 * n) + .4 * w); args$species_col <- "species"; args$covariates <- data.frame(w = w); tr <- paste0("x", 1:3) } else tr <- names(d)
  full <- d; N <- nrow(d); H <- matrix(FALSE, N, length(tr), dimnames = list(NULL, tr))
  if (sc == "related") H[sample(N, .4 * N, prob = plogis(3 * Z[, 1])), 2] <- TRUE else if (sc == "clade") {
    m <- sapply(ape::subtrees(tree), function(x) length(x$tip.label)); ok <- which(m >= 8 & m <= 25); if (!length(ok)) return(NULL); H[rownames(d) %in% ape::subtrees(tree)[[ok[sample.int(length(ok), 1)]]]$tip.label, 1:3] <- TRUE
  } else for (j in tr) H[sample(N, .25 * N), j] <- TRUE
  for (j in tr) d[H[, j], j] <- NA
  t0 <- proc.time()[[3]]; f <- tryCatch(suppressWarnings(suppressMessages(do.call(impute, c(list(d), args)))), error = function(e) conditionMessage(e)); t1 <- proc.time()[[3]] - t0
  if (is.character(f)) return(data.frame(tag, sc, s, trait = NA, n = 0, bias = NA, mse = NA, cover = NA, acc = NA, sec = t1, err = f))
  p <- f$prediction; do.call(rbind, lapply(tr[colSums(H) > 0], function(j) { h <- H[, j]; if (is.factor(full[[j]])) return(data.frame(tag, sc, s, trait = j, n = sum(h), bias = NA, mse = NA, cover = NA, acc = mean(f$completed[[j]][h] == full[[j]][h]), sec = t1, err = ""))
    e <- f$completed[[j]][h] - full[[j]][h]; lo <- p$conformal_lower[h, j]; hi <- p$conformal_upper[h, j]; data.frame(tag, sc, s, trait = j, n = sum(h), bias = mean(e), mse = mean(e^2), cover = mean(full[[j]][h] >= lo & full[[j]][h] <= hi), acc = NA, sec = t1, err = "") })) }
g <- rbind(expand.grid(sc = c("random","related","clade","signal","mixed","rows"), s = 1:200, stringsAsFactors = FALSE), data.frame(sc = "big", s = 1:8)); g <- g[order(g$sc != "big"), ]
r <- mclapply(seq_len(nrow(g)), function(i) try(one(g$sc[i], g$s[i])), mc.cores = 25, mc.preschedule = FALSE); r <- do.call(rbind, r[sapply(r, is.data.frame)])
saveRDS(r, paste0("ver_", tag, ".rds")); r$rel <- r$mse; o <- aggregate(cbind(bias, mse, cover, acc, sec) ~ sc, r, mean, na.rm = TRUE, na.action = na.pass); o$mse <- sqrt(o$mse); names(o)[3] <- "rmse"; o$tables <- tapply(r$s, r$sc, function(x) length(unique(x)))[o$sc]; o$failed <- tapply(r$n == 0, r$sc, sum)[o$sc]; print(cbind(tag, format(o, digits = 3))); print(unique(r$err))
