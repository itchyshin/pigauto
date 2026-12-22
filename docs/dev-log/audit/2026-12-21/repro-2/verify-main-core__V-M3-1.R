# M3-1: calibrate_gates() drops observed-zero validation rows for zi_count.
pkgload::load_all(".", quiet = TRUE)
set.seed(8675); n <- 90
tr <- ape::rtree(n); tr$tip.label <- paste0("z", 1:n)
lat <- ape::rTraitCont(tr, "BM")[tr$tip.label]
cnt <- as.integer(ifelse(lat > quantile(lat, 0.4), rpois(n, 9) + 1L, 0L))   # 40% zeros
pd <- preprocess_traits(data.frame(k = cnt, row.names = tr$tip.label), tr,
                        trait_types = c(k = "zi_count"))
tm <- pd$trait_map[[1]]; lc <- tm$latent_cols; X <- pd$X_scaled
cat("magnitude NA exactly at zeros:", identical(is.na(X[, lc[2]]), X[, lc[1]] == 0), "\n")
val <- matrix(FALSE, n, 2); vrows <- sample(n, 40); val[vrows, ] <- TRUE
cat(sprintf("val rows %d, observed zeros among them %d\n", length(vrows), sum(X[vrows, lc[1]] == 0)))
# Baseline: correct gate (logit +-4), magnitude off by +0.6 SD. "GNN": gate always non-zero (+4), magnitude exact.
mu <- X; mu[, lc[1]] <- ifelse(X[, lc[1]] == 1, 4, -4); mu[is.na(mu)] <- 0; mu[, lc[2]] <- mu[, lc[2]] + 0.6
dl <- mu; dl[, lc[1]] <- 4; dl[, lc[2]] <- ifelse(is.na(X[, lc[2]]), 0, X[, lc[2]])
w <- calibrate_gates(pd$trait_map, mu, dl, X, val, gate_grid = seq(0, 1, by = 0.125), gate_cap = 1, seed = 3)
cat("calibrate_gates r_cal_gnn:", w$r_cal_gnn[lc], "\n")
nz <- vrows[X[vrows, lc[1]] == 1]
f <- function(g, r) compute_corner_loss(g, r, tm, mu, dl, X, safety_floor = FALSE)
cat(sprintf("EV loss, all val rows:   BM %.2f  GNN %.2f\n", f(0, vrows), f(1, vrows)))
cat(sprintf("EV loss, non-zero only:  BM %.2f  GNN %.2f\n", f(0, nz), f(1, nz)))
