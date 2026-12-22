suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(6); tree <- ape::rtree(36)
mp <- simulate_multi_proportion_traits(tree, K = 3); names(mp) <- paste0("mp", 1:3)
b <- simulate_binary_traits(tree, 1); c1 <- simulate_categorical_traits(tree, 1); x <- simulate_bm_traits(tree, 2)
df <- data.frame(x["trait1"], mp, c1, b, x["trait2"])   # group in the middle
pd <- preprocess_traits(df, tree, multi_proportion_groups = list(comp = names(mp)))
print(vapply(pd$trait_map, function(t) t$name, ""))
cv <- tryCatch(suppressWarnings(cross_validate(pd, tree, k = 3L, seeds = 1L, holdout = "species", gnn = FALSE, verbose = FALSE)), error=function(e) {cat("ERR", conditionMessage(e), "\n"); NULL})
if (!is.null(cv)) print(cv$summary[, c("trait","type","metric","mean")])
