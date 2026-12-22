# Verify M4-1 with different data/seed: plain path and trait_map path
suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(2024)
X <- matrix(rnorm(6), 3, 2); X[c(2, 5)] <- NA   # 4 observed cells
s1 <- make_missing_splits(X, missing_frac = 0.1, seed = 42)  # floor(0.4) = 0
cat("plain path:\n"); str(s1[c("val_idx", "test_idx")]); print(all(s1$mask))
# n_miss = 1 (control, should be fine)
s1b <- make_missing_splits(X, missing_frac = 0.3, seed = 42) # floor(1.2)=1
cat("plain path n_miss=1:\n"); str(s1b[c("val_idx", "test_idx")])
# trait_map path via preprocess_traits on a tiny 8-tip tree
tr <- ape::rcoal(8); tr$tip.label <- paste0("s", 1:8)
df <- data.frame(y = rnorm(8), row.names = tr$tip.label); df$y[c(1,2,3,4,5)] <- NA
pd <- preprocess_traits(df, tr)
s2 <- make_missing_splits(pd$X_scaled, missing_frac = 0.25, seed = 7, trait_map = pd$trait_map)  # 3 observed -> floor(0.75)=0
cat("trait_map path:\n"); str(s2[c("val_idx","test_idx","val_idx_trait","test_idx_trait")]); print(all(s2$mask))
# Downstream: evaluate_imputation-style consumers see length(test_idx)
cat("length(test_idx) plain =", length(s1$test_idx), " trait_map =", length(s2$test_idx), "\n")
X2 <- X; X2[s1$test_idx] <- NA; cat("X[test_idx] <- NA changes X? ", !identical(is.na(X2), is.na(X)), "\n")
