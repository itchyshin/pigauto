suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(606); tr <- ape::rtree(30)
z <- ifelse(runif(30) < 0.6, 0L, rpois(30, 5) + 1L)
df <- data.frame(x = rnorm(30), z = z, row.names = tr$tip.label)
pd <- preprocess_traits(df, tr, trait_types = c(z = "zi_count"))
lc <- pd$trait_map$z$latent_cols
X <- pd$X_scaled
zero_rows <- which(X[, lc[1]] == 0)
cat("observed zeros:", length(zero_rows), "; magnitude NA at those rows:", all(is.na(X[zero_rows, lc[2]])), "\n")
MU <- matrix(0.123, nrow(X), ncol(X))           # stand-in baseline
X_fill <- X; X_fill[is.na(X_fill)] <- MU[is.na(X_fill)]   # same as fit_pigauto.R:884-885
corrupt <- matrix(FALSE, nrow(X), ncol(X)); corrupt[, lc] <- TRUE   # every observed row corrupted at trait level (lc[1] & lc[2])
t_truth <- torch::torch_tensor(X_fill); m <- torch::torch_tensor(corrupt, dtype = torch::torch_bool())
fin <- m[, lc[2]] & torch::torch_isfinite(t_truth[, lc[2]])
cat("magnitude-loss cells counted:", as.numeric(fin$sum()$item()), "of", nrow(X), "rows; non-zero rows:", nrow(X) - length(zero_rows), "\n")
# loss with pred == baseline-filled target at zero rows vs truth-only
pred <- t_truth$clone(); pred[, lc[2]] <- 0
l_all <- compute_mixed_loss(pred, t_truth, m, pd$trait_map)
X_nan <- X; X_nan[is.na(X_nan)] <- NaN; X_nan[, -lc[2]] <- X_fill[, -lc[2]]
l_nz <- compute_mixed_loss(pred, torch::torch_tensor(X_nan), m, pd$trait_map)
cat("loss with MU-filled zero rows:", round(as.numeric(l_all$item()),4), " loss if zero-row magnitudes excluded:", round(as.numeric(l_nz$item()),4), "\n")
