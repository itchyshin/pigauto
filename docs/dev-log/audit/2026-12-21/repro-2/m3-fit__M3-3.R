# Run from repo root. fit_baseline(model = "OU") is documented as an option but is ignored;
# the message tells the user to install Rphylopars, which does not change anything.
pkgload::load_all(".", quiet = TRUE)
print(requireNamespace("Rphylopars", quietly = TRUE))
set.seed(3); n <- 40
tree <- ape::rcoal(n); tree$tip.label <- paste0("s", 1:n)
df <- data.frame(a = ape::rTraitCont(tree)[tree$tip.label], row.names = tree$tip.label)
df$a[sample(n, 8)] <- NA
pd <- preprocess_traits(df, tree)
b1 <- fit_baseline(pd, tree, model = "BM", predict_method = "per_column")
b2 <- withCallingHandlers(fit_baseline(pd, tree, model = "OU", predict_method = "per_column"),
        message = function(m) { cat("MESSAGE:", conditionMessage(m)); invokeRestart("muffleMessage") })
b3 <- fit_baseline(pd, tree, model = "nonsense", predict_method = "per_column")
cat("OU identical to BM:", identical(b1$mu, b2$mu), "\n")
cat("model='nonsense' accepted silently, identical to BM:", identical(b1$mu, b3$mu), "\n")
