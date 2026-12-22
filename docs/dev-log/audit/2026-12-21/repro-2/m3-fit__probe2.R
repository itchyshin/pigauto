pkgload::load_all(".", quiet = TRUE)
set.seed(5); n <- 40
tree <- ape::rcoal(n); tree$tip.label <- paste0("s", 1:n)
x <- ape::rTraitCont(tree)[tree$tip.label]
cnt <- as.integer(ifelse(x > median(x), rpois(n, 10), 0L))
cnt2 <- c(rep(0L, n-3), 5L, 7L, 9L)
comp <- matrix(rexp(n*3), n, 3); comp <- comp/rowSums(comp); colnames(comp) <- c("c1","c2","c3")
df <- data.frame(a = x, z = cnt, z2 = cnt2, comp, row.names = tree$tip.label)
df$a[sample(n,6)] <- NA; df$z[sample(n,6)] <- NA
pd <- suppressWarnings(preprocess_traits(df, tree, trait_types = c(z="zi_count", z2="zi_count"),
        multi_proportion_groups = list(comp = c("c1","c2","c3"))))
sp <- make_missing_splits(pd$X_scaled, missing_frac = .3, seed = 1, trait_map = pd$trait_map)
for (pm in c("exact","per_column","auto")) {
  bl <- tryCatch(suppressWarnings(fit_baseline(pd, tree, sp, predict_method = pm, seed = 1)), error=function(e) conditionMessage(e))
  if (is.character(bl)) { cat(pm, "ERR", bl, "\n"); next }
  cat(pm, ":", paste(names(bl$path), bl$path, collapse=" | "), " NA mu:", sum(is.na(bl$mu)), "NA se:", sum(is.na(bl$se)), "\n")
}
