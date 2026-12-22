# M1-2: fit_mvn_bm_inhouse aligns R by name but Henderson by position.
pkgload::load_all(".", quiet = TRUE)
set.seed(777); n <- 34
tr <- ape::rcoal(n); tr$tip.label <- paste0("g", 1:n)
Y <- cbind(u = ape::rTraitCont(tr, "BM"), v = ape::rTraitCont(tr, "BM"))
rownames(Y) <- tr$tip.label
Y[sample(length(Y), 14)] <- NA
ref <- function(pm, LL) { f <- suppressMessages(fit_mvn_bm_inhouse(LL, tree = tr, predict_method = pm))
  list(mu = f$anc_recon[tr$tip.label, ], v = f$anc_var[tr$tip.label, ]) }
perm <- rev(seq_len(n))
for (pm in c("exact", "per_column")) {
  a <- ref(pm, Y); b <- ref(pm, Y[perm, ])
  cat(sprintf("%-10s max|dmu| = %.3f  max|dvar| = %.4f\n", pm, max(abs(a$mu - b$mu)), max(abs(a$v - b$v))))
}
# Realistic exposure: same tree, tip.label order changed by a write/read round trip
# after rotating a node, data preprocessed against the ORIGINAL tree.
tr2 <- ape::read.tree(text = ape::write.tree(ape::rotate(tr, n + 1)))
cat("same tip set:", setequal(tr$tip.label, tr2$tip.label), " same order:", identical(tr$tip.label, tr2$tip.label), "\n")
df <- as.data.frame(Y)
pd <- preprocess_traits(df, tr)
b1 <- suppressMessages(fit_baseline(pd, tr,  predict_method = "exact"))
b2 <- tryCatch(suppressMessages(fit_baseline(pd, tr2, predict_method = "exact")), error = function(e) e)
if (inherits(b2, "error")) cat("fit_baseline(pd, tr2) error:", conditionMessage(b2), "\n") else
  cat(sprintf("fit_baseline exact, data from tr vs tree tr2: max|dmu| = %.3f\n", max(abs(b1$mu - b2$mu))))
cat("rownames mu identical to pd order: b1", identical(rownames(b1$mu), rownames(pd$X_scaled)),
    " b2", identical(rownames(b2$mu), rownames(pd$X_scaled)), "\n")
print(head(rownames(b2$mu))); print(head(rownames(pd$X_scaled)))
# Truth for comparison: preprocess against tr2 itself (data reordered to tr2) and align by name
pd2 <- preprocess_traits(df, tr2)
b3 <- suppressMessages(fit_baseline(pd2, tr2, predict_method = "exact"))
nm <- rownames(pd$X_scaled)
cat(sprintf("matched (pd2,tr2) vs (pd,tr), aligned by name: max|dmu| = %.4f\n",
            max(abs(b3$mu[match(nm, rownames(pd2$X_scaled)), ] - b1$mu))))
cat(sprintf("mismatched (pd,tr2) vs (pd,tr), same row order: max|dmu| = %.3f\n", max(abs(b2$mu - b1$mu))))
