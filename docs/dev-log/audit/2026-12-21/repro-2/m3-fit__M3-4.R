# Run from repo root. Exported fit_baseline(seed=) (predict_method = "auto", >= 38 val units per
# trait) calls set.seed() inside .pigauto_split_route_score() and leaves the caller's RNG
# stream REPLACED by the seeded one: two callers with different streams end in the same state.
pkgload::load_all(".", quiet = TRUE)
set.seed(3); n <- 300
tree <- ape::rcoal(n); tree$tip.label <- paste0("s", 1:n)
df <- data.frame(a = ape::rTraitCont(tree)[tree$tip.label], b = ape::rTraitCont(tree)[tree$tip.label],
                 row.names = tree$tip.label)
pd <- preprocess_traits(df, tree)
sp <- make_missing_splits(pd$X_scaled, missing_frac = 0.6, val_frac = 0.7, seed = 1, trait_map = pd$trait_map)
end_state <- function(caller_seed) {
  set.seed(caller_seed)
  bl <- fit_baseline(pd, tree, sp, seed = 1)
  list(state = .Random.seed, n_route = bl$route_val_n, n_score = bl$score_val_n)
}
a <- end_state(100); b <- end_state(200)
cat("route/score units:", a$n_route, "/", a$n_score, "\n")
cat("end RNG state identical for two different caller streams:", identical(a$state, b$state), "\n")
