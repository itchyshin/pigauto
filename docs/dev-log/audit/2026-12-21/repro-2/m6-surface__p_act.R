suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(5); tree <- ape::rtree(40)
df <- cbind(simulate_binary_traits(tree, 1), simulate_zi_count_traits(tree, 1), simulate_categorical_traits(tree,1), simulate_bm_traits(tree,1))
df$bin1[c(2,5,9)] <- NA; df$zi1[c(3,4,6,7)] <- NA; df$cat1[c(1,8)] <- NA; df$trait1[c(10,11,12)] <- NA
res <- suppressWarnings(impute(df, tree, trait_types = c(zi1 = "zi_count"), verbose = FALSE, gnn = FALSE, seed = 1))
a <- suggest_next_observation(res, top_n = 50); print(a)
b <- suggest_next_observation(res, top_n = 5, by = "species"); print(b)
# zero-gate species with observed zero: magnitude is NA but not user-missing -> included?
X <- res$data$X_scaled; tm <- res$data$trait_map[[2]]; print(tm$latent_cols)
print(sum(is.na(X[, tm$latent_cols[1]])));  print(sum(is.na(X[, tm$latent_cols[2]])))
cat("NA rows by trait (rownames):\n")
for (n in c("bin1","zi1","cat1","trait1")) cat(n, ":", paste(sort(rownames(df)[is.na(df[[n]])]), collapse=","), "\n")
cat("suggested:", paste(sort(a$species[a$trait=="bin1"]), collapse=","), "\n")
cat("row order same as tree?", identical(rownames(df), tree$tip.label), "\n")
