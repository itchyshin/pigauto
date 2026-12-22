# M2-2: phylo-signal diagnostic reads only latent_cols[1] for categorical.
pkgload::load_all(".", quiet = TRUE)
stopifnot(requireNamespace("phytools", quietly = TRUE))
set.seed(9090); n <- 72
tr <- ape::rcoal(n); tr$tip.label <- paste0("c", 1:n)
# Split tips by the root: one clade -> "wet", other -> "dry"; scatter a noise class "aaa"
kids <- ape::extract.clade(tr, n + 2)$tip.label   # first child clade of the root
cls <- ifelse(tr$tip.label %in% kids, "wet", "dry")
noise <- sample(n, 14); cls[noise] <- "aaa"        # level 1 alphabetically, phylogenetically random
df <- data.frame(habitat = factor(cls), row.names = tr$tip.label)
pd <- preprocess_traits(df, tr)
tm <- pd$trait_map[[1]]
cat("levels:", tm$levels, " latent cols:", tm$latent_cols, "\n")
cat("diagnostic lambda for trait:", signif(compute_phylo_signal_per_trait(pd, tr), 3), "\n")
for (j in tm$latent_cols) {
  x <- pd$X_scaled[, j]; names(x) <- rownames(pd$X_scaled)
  cat(sprintf("  lambda on column %-14s = %.3f\n", colnames(pd$X_scaled)[j],
              phytools::phylosig(tr, x[tr$tip.label], method = "lambda")$lambda))
}
