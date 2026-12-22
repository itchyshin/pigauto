# M3-4: exported fit_baseline(seed =) overwrites the caller's RNG stream (needs >= 38 val units).
pkgload::load_all(".", quiet = TRUE)
set.seed(3141); n <- 200
tr <- ape::rcoal(n); tr$tip.label <- paste0("r", 1:n)
z <- ape::rTraitCont(tr, "BM")
df <- data.frame(p = z + rnorm(n, 0, 0.3), q = 0.7 * z + ape::rTraitCont(tr, "BM"), row.names = tr$tip.label)
pd <- preprocess_traits(df, tr)
sp <- make_missing_splits(pd$X_scaled, missing_frac = 0.5, val_frac = 0.5, seed = 8, trait_map = pd$trait_map)
cat("val cells per trait:", tabulate(((sp$val_idx - 1) %/% n) + 1, 2), "\n")
after <- function(caller_seed, fb_seed) {
  set.seed(caller_seed); invisible(runif(1))
  b <- suppressMessages(fit_baseline(pd, tr, splits = sp, seed = fb_seed))
  list(state = .Random.seed, routes = b$predict_method_by_trait, nxt = runif(1))
}
a1 <- after(100, 1L); a2 <- after(200, 1L)
cat("routes:", paste(names(a1$routes), a1$routes, collapse = ", "), "\n")
cat("callers 100 and 200 end with identical .Random.seed:", identical(a1$state, a2$state),
    "  next runif equal:", a1$nxt == a2$nxt, "\n")
b0 <- after(100, NULL); b0b <- after(200, NULL)
cat("seed = NULL: identical end state:", identical(b0$state, b0b$state), "\n")
# contrast with impute(), which scopes the seed (documented)
