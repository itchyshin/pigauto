# Run from repo root. calibrate_gates() drops observed-zero validation rows for zi_count
# (truth_ok requires the magnitude column finite, but magnitude is NA at zeros), so the
# expected-value loss never sees zeros and a GNN that always predicts "non-zero" wins.
pkgload::load_all(".", quiet = TRUE)
set.seed(1)
n <- 400
tree <- ape::rcoal(n); tree$tip.label <- paste0("s", seq_len(n))
x <- ape::rTraitCont(tree, sigma = 1)[tree$tip.label]
cnt <- as.integer(ifelse(x > median(x), rpois(n, 20), 0L))   # ~50% zeros
df <- data.frame(zc = cnt, row.names = tree$tip.label)
pd <- preprocess_traits(df, tree, trait_types = c(zc = "zi_count"))
sp <- make_missing_splits(pd$X_scaled, missing_frac = 0.5, val_frac = 0.6, seed = 2, trait_map = pd$trait_map)
tm <- pd$trait_map[[1]]; lc <- tm$latent_cols; X <- pd$X_scaled
val_mask <- matrix(FALSE, n, 2); val_mask[sp$val_idx] <- TRUE
rows_gate <- which(val_mask[, lc[1]])
cat("gate val rows:", length(rows_gate), " observed zeros among them:", sum(X[rows_gate, lc[1]] == 0), "\n")
# baseline: oracle gate logit and oracle magnitude; "GNN": always non-zero (logit +8)
mu <- X; mu[, lc[1]] <- ifelse(X[, lc[1]] == 1, 8, -8); mu[is.na(mu)] <- 0
dl <- mu; dl[, lc[1]] <- 8
mu[, lc[2]] <- mu[, lc[2]] + rnorm(n, sd = 0.5)  # BM magnitude noisy, GNN magnitude exact
w <- calibrate_gates(pd$trait_map, mu, dl, X, val_mask, seq(0, 1, length.out = 9), 1,
                     safety_floor = FALSE, seed = 1)
cat("calibrated r_cal_gnn:", w$r_cal_gnn[lc], "\n")
all_rows <- rows_gate
l_bm  <- compute_corner_loss(0, all_rows, tm, mu, dl, X, FALSE)
l_gnn <- compute_corner_loss(1, all_rows, tm, mu, dl, X, FALSE)
cat("loss on ALL gate val rows (zeros included): BM =", l_bm, " GNN =", l_gnn, "\n")
nz <- all_rows[X[all_rows, lc[1]] == 1]
cat("loss on non-zero rows only (what calibrate_gates sees): BM =",
    compute_corner_loss(0, nz, tm, mu, dl, X, FALSE), " GNN =",
    compute_corner_loss(1, nz, tm, mu, dl, X, FALSE), "\n")
