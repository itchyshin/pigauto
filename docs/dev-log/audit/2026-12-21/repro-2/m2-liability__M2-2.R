# phylo signal for categorical uses only latent column 1 (class 1 vs rest)
suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(2)
n <- 80
tr <- ape::rcoal(n); tr$tip.label <- paste0("s", 1:n)
# Class A is pure noise; classes B/C split along a deep clade => strong phylo signal in the trait overall
hc <- ape::as.hclust.phylo(tr); grp <- stats::cutree(hc, 2)
cl <- ifelse(runif(n) < 0.3, "A", ifelse(grp[tr$tip.label] == 1, "B", "C"))
df <- data.frame(cat = factor(cl)); rownames(df) <- tr$tip.label
pd <- preprocess_traits(df, tr)
cat("latent cols:", colnames(pd$X_scaled), "\n")
lam_trait <- compute_phylo_signal_per_trait(pd, tr)
cat("lambda reported for trait (class-1 column only):", lam_trait, "\n")
# lambda on class B column
pd2 <- pd; pd2$trait_map[[1]]$latent_cols <- 2L
cat("lambda on class B column:", compute_phylo_signal_per_trait(pd2, tr), "\n")
pd3 <- pd; pd3$trait_map[[1]]$latent_cols <- 3L
cat("lambda on class C column:", compute_phylo_signal_per_trait(pd3, tr), "\n")
