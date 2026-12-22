# compare_methods(seeds=) overwrites the caller's RNG state (cross_validate / simulate_benchmark preserve it).
suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(1); tree <- ape::rtree(30); df <- simulate_mixed_traits(tree)[, c("cont1","cont2")]
pd <- preprocess_traits(df, tree)
set.seed(99); ref <- runif(3)
set.seed(99)
invisible(suppressWarnings(compare_methods(pd, tree, seeds = 1L, gnn = FALSE, verbose = FALSE)))
after <- runif(3)
cat("caller stream preserved:", isTRUE(all.equal(ref, after)), "\n")
