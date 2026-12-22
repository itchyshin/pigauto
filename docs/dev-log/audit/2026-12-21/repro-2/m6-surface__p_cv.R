suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(1); tree <- ape::rtree(36); df <- simulate_mixed_traits(tree)
df$cnt <- as.integer(rpois(36, 5))
pd <- preprocess_traits(df, tree)
for (h in c("species","clade")) {
 cv <- tryCatch(suppressWarnings(cross_validate(pd, tree, k = 3L, seeds = 1L, holdout = h, gnn = FALSE, verbose = FALSE)), error=function(e) {cat("ERR", h, conditionMessage(e), "\n"); NULL})
 if (!is.null(cv)) { print(cv$summary[cv$summary$metric %in% c("rmse","accuracy"),]); print(table(cv$fold_assignments$fold)); print(cv$conformal_coverage) }
}
