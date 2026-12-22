pkgload::load_all(".", quiet = TRUE)
set.seed(3); n <- 40
tree <- ape::rcoal(n); tree$tip.label <- paste0("s", 1:n)
x <- ape::rTraitCont(tree)[tree$tip.label]
df <- data.frame(a = x + rnorm(n,sd=.2), b = factor(ifelse(x > 0, "u", "v")),
                 c = factor(sample(c("p","q","r"), n, TRUE)),
                 o = ordered(cut(x, 3, labels = c("l","m","h"))),
                 row.names = tree$tip.label)
df$a[sample(n, 8)] <- NA; df$b[sample(n, 8)] <- NA; df$c[sample(n,8)] <- NA; df$o[sample(n,8)] <- NA
pd <- preprocess_traits(df, tree)
sp <- make_missing_splits(pd$X_scaled, missing_frac = .3, seed = 1, trait_map = pd$trait_map)
for (pm in c("exact","per_column","auto")) {
  bl <- suppressWarnings(fit_baseline(pd, tree, sp, predict_method = pm, seed = 1))
  cat(pm, ":", paste(names(bl$path), bl$path, collapse=" | "), " NA mu:", sum(is.na(bl$mu)), "NA se:", sum(is.na(bl$se)), "\n")
}
