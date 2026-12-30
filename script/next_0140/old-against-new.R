# Old against new scores of suggest_next_observation(): error left in the gaps after ten measurements
suppressMessages({library(pigauto); library(ape); library(parallel)})
new_joint <- pigauto:::.active_joint; use <- function(new) assignInNamespace(".active_joint", if (new) new_joint else function(result) NULL, "pigauto")
q <- function(x) suppressMessages(suppressWarnings(x)); fit <- function(d, tr) q(impute(d, tr, seed = 1, verbose = FALSE))
clade <- function(tr, m) { n <- Ntip(tr); g <- Filter(function(x) length(x) >= 4 && length(x) <= n / 8, lapply(n + seq_len(tr$Nnode), function(k) extract.clade(tr, k)$tip.label)); h <- character(0); while (length(h) < m) h <- union(h, g[[sample(length(g), 1)]]); h }
num <- function(i, lam, rho, gaps, n = 200) { set.seed(i); tr <- rcoal(n); tr$tip.label <- paste0("s", 1:n); C <- t(chol(cov2cor(vcv(tr)))); K <- length(lam)
  M <- chol(matrix(rho, K, K) + diag(1 - rho, K)); Z <- sweep(C %*% matrix(rnorm(n * K), n) %*% M, 2, sqrt(lam), "*") + sweep(matrix(rnorm(n * K), n) %*% M, 2, sqrt(1 - lam), "*")
  T <- as.data.frame(Z); names(T) <- letters[1:K]; rownames(T) <- tr$tip.label; D <- T; for (j in names(T)) D[if (gaps == "clade") clade(tr, n * .3) else sample(tr$tip.label, n * .3), j] <- NA
  r <- fit(D, tr); sd <- sapply(T, sd); loss <- function(x) { x[] <- completed_data(x0 <- fit(x, tr))[rownames(T), names(T)]; sum(sweep(as.matrix(x) - as.matrix(T), 2, sd, "/")^2) }
  after <- function(s) { x <- D; x[cbind(match(s$species, rownames(T)), match(s$trait, names(T)))] <- T[cbind(match(s$species, rownames(T)), match(s$trait, names(T)))]; loss(x) }
  w <- which(is.na(as.matrix(D)), arr.ind = TRUE); rnd <- mean(replicate(5, { k <- w[sample(nrow(w), 10), ]; after(data.frame(species = rownames(T)[k[, 1]], trait = names(T)[k[, 2]])) }))
  o <- c(before = loss(D), random = rnd); for (v in c("old", "new")) { use(v == "new"); o[paste0(v, "_top")] <- after(q(suggest_next_observation(r, 10))); o[paste0(v, "_one")] <- after(q(suggest_next_observation(r, 10, method = "one_at_a_time"))) }; o }
cls <- function(i, lam, gaps, n = 300) { set.seed(i); tr <- rcoal(n); tr$tip.label <- paste0("s", 1:n); C <- t(chol(cov2cor(vcv(tr)))); mk <- function() sqrt(lam) * drop(C %*% rnorm(n)) + sqrt(1 - lam) * rnorm(n); a <- mk(); l <- .6 * a + .8 * mk()
  T <- data.frame(a = a, y = factor(ifelse(l > 0, "y", "n")), g = factor(max.col(cbind(mk(), mk(), mk())), labels = c("p", "q", "r")), row.names = tr$tip.label); if (any(table(T$y) < 20) || any(table(T$g) < 15)) return(NULL)
  D <- T; for (j in c("y", "g")) D[if (gaps == "clade") clade(tr, n * .3) else sample(tr$tip.label, n * .3), j] <- NA; r <- fit(D, tr)
  loss <- function(x) { f <- fit(x, tr); s <- 0; for (j in c("y", "g")) { P <- f$prediction$probabilities[[j]]; h <- is.na(x[[j]]); if (is.null(dim(P))) { P <- cbind(1 - P, P) }; P <- P[match(rownames(T)[h], if (is.null(rownames(P))) rownames(T) else rownames(P)), , drop = FALSE]; Y <- outer(as.integer(T[[j]][h]), seq_len(ncol(P)), "=="); s <- s + sum((P - Y)^2) }; s }
  after <- function(s) { x <- D; for (k in seq_len(nrow(s))) x[s$species[k], s$trait[k]] <- T[s$species[k], s$trait[k]]; loss(x) }
  o <- c(before = loss(D), random = mean(replicate(5, after(do.call(rbind, lapply(c("y", "g"), function(j) data.frame(species = sample(rownames(T)[is.na(D[[j]])], 5), trait = j)))))))
  for (v in c("old", "new")) { use(v == "new"); s <- q(suggest_next_observation(r, 1e4)); s <- do.call(rbind, lapply(c("y", "g"), function(j) head(s[s$trait == j, ], 5))); o[paste0(v, "_top")] <- after(s) }; o }
show <- function(nm, r) { bad <- vapply(r, function(x) inherits(x, "try-error"), NA); if (any(bad)) cat("FAILED", sum(bad), as.character(r[[which(bad)[1]]])); m <- do.call(rbind, r[!bad]); cat("\n##", nm, "tables", nrow(m), "\n"); print(round(colMeans(m), 2))
  for (a in intersect(c("top", "one"), sub(".*_", "", colnames(m)))) { d <- m[, paste0("new_", a)] - m[, paste0("old_", a)]; cat(a, "new - old:", round(mean(d), 2), "+-", round(1.96 * sd(d) / sqrt(length(d)), 2), " new better in", mean(d < 0), "\n") }; flush.console() }
R <- 200; mc <- 40
for (g in c("scattered", "clade")) { show(paste("signal .9, unrelated,", g), mclapply(1:R, function(i) try(num(i, rep(.9, 3), 0, g)), mc.cores = mc))
  show(paste("signal .3, unrelated,", g), mclapply(1:R, function(i) try(num(i, rep(.3, 3), 0, g)), mc.cores = mc)); show(paste("signal .9 .5 .2, related .7,", g), mclapply(1:R, function(i) try(num(i, c(.9, .5, .2), .7, g)), mc.cores = mc))
  show(paste("classes, signal .9,", g), mclapply(1:R, function(i) try(cls(i, .9, g)), mc.cores = mc)); show(paste("classes, signal .5,", g), mclapply(1:R, function(i) try(cls(i, .5, g)), mc.cores = mc)) }
