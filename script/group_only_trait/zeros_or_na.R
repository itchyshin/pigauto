# Zeros that mean "does not apply": keep them, or write NA? Simulated plants (wood density exists only in woody plants) and real birds.
suppressMessages({library(pigauto); library(ape); library(parallel)})
quiet <- function(x) suppressWarnings(suppressMessages(x)); ty <- c(herbaceous = "binary", wood_density = "continuous", height = "continuous")
make <- function(i, n, share, rho) { set.seed(1e4 * match(share, c(.2, .5, .8)) + 1e3 * round(10 * rho) + n + i); tr <- rcoal(n); R <- .8 * vcv(tr, corr = TRUE); diag(R) <- 1
  Z <- t(chol(R)) %*% matrix(rnorm(3 * n), n) %*% chol(rho + (1 - rho) * diag(3)); herb <- Z[, 1] < quantile(Z[, 1], share)
  list(tr = tr, R = R, full = data.frame(herbaceous = herb, wood_density = ifelse(herb, 0, exp(-.6 + .25 * Z[, 2])), height = exp(1 + .8 * Z[, 3]), row.names = tr$tip.label)) }
fill <- function(d, tr, i, t = ty) completed_data(quiet(impute(d, tr, trait_types = t, seed = i, verbose = FALSE)))
err <- function(f, truth, x) if (!length(x)) NA else sqrt(mean((log(pmax(f[x], .01)) - log(truth[x]))^2))
one <- function(i, n, share, rho) tryCatch({ s <- make(i, n, share, rho); F <- s$full; g <- F; g$wood_density[sample(n, .4 * n)] <- NA; g$height[sample(n, .2 * n)] <- NA; k <- sample(n, .2 * n); g$herbaceous[k] <- NA
  known0 <- is.na(g$herbaceous) & g$wood_density %in% 0; sure <- g; sure$herbaceous[known0] <- TRUE; sure$herbaceous[is.na(g$herbaceous) & g$wood_density > 0] <- FALSE   # unknown growth form: a zero is a herb, a density is a woody plant
  drop <- function(d) { d$wood_density[d$wood_density %in% 0] <- NA; d }
  w <- which(!F$herbaceous & is.na(g$wood_density)); a <- w[!is.na(g$herbaceous[w])]; b <- w[is.na(g$herbaceous[w])]; h <- which(is.na(g$height)); hw <- h[!F$herbaceous[h]]; u <- which(is.na(g$herbaceous))
  D <- list(zeros = g, `NA` = drop(sure), `NA, growth form not set first` = drop(g)); o <- lapply(names(D), function(m) { f <- fill(D[[m]], s$tr, i)
    data.frame(way = m, known = err(f$wood_density, F$wood_density, a), unknown = err(f$wood_density, F$wood_density, b), height = err(f$height, F$height, h), herb_right = mean(f$herbaceous[u] == F$herbaceous[u])) })
  W <- drop(sure)[which(!g$herbaceous), c("wood_density", "height")]; f <- fill(W, s$tr, i, ty[-1]); f <- f[rownames(F), ]
  o[[4]] <- data.frame(way = "woody species only", known = err(f$wood_density, F$wood_density, a), unknown = NA, height = NA, herb_right = NA); cbind(n, share, rho, do.call(rbind, o)) }, error = function(e) { message(n, " ", share, " ", rho, " ", i, ": ", conditionMessage(e)); NULL })
G <- expand.grid(i = 1:50, n = c(100, 400, 1600), share = c(.2, .5, .8), rho = c(0, .5, .8)); G <- G[order(-G$n), ]
t0 <- proc.time()[[3]]; r <- do.call(rbind, mclapply(seq_len(nrow(G)), function(j) one(G$i[j], G$n[j], G$share[j], G$rho[j]), mc.cores = 24, mc.preschedule = FALSE)); saveRDS(r, "zeros_sim.rds"); cat("minutes", round((proc.time()[[3]] - t0) / 60, 1), "fits", nrow(r), "of", 4 * nrow(G), "\n")
m <- function(f) print(aggregate(f, r, function(x) mean(x, na.rm = TRUE), na.action = na.pass), digits = 2)
m(cbind(known, unknown, height, herb_right) ~ way); m(cbind(known, unknown, height, herb_right) ~ way + share); m(cbind(known, unknown, height, herb_right) ~ way + n); m(cbind(known, unknown, height, herb_right) ~ way + rho)
x <- merge(r[r$way == "zeros", ], r[r$way == "NA", ], by = c("n", "share", "rho", "known")[1:3]); a <- aggregate(cbind(known, height) ~ way + n + share + rho, r, mean); z <- a[a$way == "zeros", ]; q <- a[a$way == "NA", ]; cat("smallest and largest ratio of errors (zeros / NA) over 27 settings: density", range(z$known / q$known), "height", range(z$height / q$height), "\n")
# A later regression among woody plants: log density on log height, 400 species, 20 completed data sets
reg <- function(i, share) tryCatch({ s <- make(i, 400, share, .5); F <- s$full; g <- F; g$wood_density[sample(400, 160)] <- NA; g$height[sample(400, 80)] <- NA
  b <- function(d) { d <- d[!d$herbaceous & d$wood_density > 0, ]; W <- solve(s$R[rownames(d), rownames(d)]); X <- cbind(1, log(d$height)); solve(t(X) %*% W %*% X, t(X) %*% W %*% log(d$wood_density))[2] }
  mi <- function(d) mean(sapply(quiet(multi_impute(d, s$tr, trait_types = ty, m = 20L, seed = i, verbose = FALSE))$datasets, b)); q <- g; q$wood_density[q$herbaceous] <- NA; data.frame(share, full = b(F), zeros = mi(g), na = mi(q)) }, error = function(e) { message("reg ", conditionMessage(e)); NULL })
H <- expand.grid(i = 1:40, share = c(.2, .5, .8)); s <- do.call(rbind, mclapply(seq_len(nrow(H)), function(j) reg(H$i[j], H$share[j]), mc.cores = 24, mc.preschedule = FALSE)); saveRDS(s, "zeros_reg.rds"); cat("slope of log density on log height\n"); print(aggregate(cbind(full, zeros, na) ~ share, s, mean), digits = 3); print(aggregate(cbind(zeros - full, na - full) ~ share, s, function(v) sd(v) / sqrt(length(v))), digits = 2)
# Real birds: pretend that beak length exists only in one group of species
data(avonet_full, tree_full); d <- as.data.frame(avonet_full); if (!all(rownames(d) %in% tree_full$tip.label)) rownames(d) <- d[[intersect(names(d), c("Species_Key", "species"))[1]]]
v <- c("Mass", "Wing.Length", "Beak.Length_Culmen"); d <- d[intersect(tree_full$tip.label, rownames(d)), c(v, "Trophic.Level", "Migration")]; d <- d[complete.cases(d), ]; print(table(d$Trophic.Level)); print(table(d$Migration))
bird <- function(i, who) { set.seed(i); q <- sample(rownames(d), 2000); e <- d[q, ]; no <- if (who == "herbivores lack it") e$Trophic.Level == "Herbivore" else e$Trophic.Level != "Herbivore"; T <- data.frame(e[v], lacks = no); T$Beak.Length_Culmen[no] <- 0; g <- T; g$Beak.Length_Culmen[sample(2000, 800)] <- NA; g$Mass[sample(2000, 400)] <- NA
  tr <- keep.tip(tree_full, q); g <- g[tr$tip.label, ]; T <- T[tr$tip.label, ]; h <- which(is.na(g$Beak.Length_Culmen) & !T$lacks); k <- which(is.na(g$Mass)); N <- g; N$Beak.Length_Culmen[N$lacks] <- NA; t <- c(setNames(rep("continuous", 3), v), lacks = "binary")
  do.call(rbind, lapply(list(zeros = g, `NA` = N), function(D) { f <- fill(D, tr, i, t); data.frame(who, share = mean(no), beak = err(f$Beak.Length_Culmen, T$Beak.Length_Culmen, h), mass = err(f$Mass, T$Mass, k)) })) -> o; cbind(way = c("zeros", "NA"), o) }
b <- do.call(rbind, mclapply(1:40, function(j) bird((j - 1) %/% 2 + 1, c("herbivores lack it", "others lack it")[(j - 1) %% 2 + 1]), mc.cores = 20, mc.preschedule = FALSE)); saveRDS(b, "zeros_birds.rds"); print(aggregate(cbind(share, beak, mass) ~ way + who, b, mean), digits = 3)
