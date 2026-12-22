# Run from repository root. Stored-fit reuse vs direct call, off-scale traits.
pkgload::load_all(".", quiet = TRUE)
set.seed(3)
tr <- ape::rtree(40); tr$edge.length <- tr$edge.length / max(ape::node.depth.edgelength(tr))
x <- as.numeric(ape::rTraitCont(tr, "BM")); y <- 3*x + as.numeric(ape::rTraitCont(tr, "BM"))
d <- data.frame(a = 50 + 20*x, b = 1000 + 400*y, row.names = tr$tip.label)
d$b[c(2, 7, 11, 19, 25)] <- NA
for (eng in c("sparse_joint", "classic")) {
  f <- impute(d, tr, engine = eng, draws_method = "fit_once", log_transform = FALSE, seed = 1, verbose = FALSE)
  for (meth in c("fit_once", "reml_bootstrap")) {
    r_fit <- multi_impute(fit = f, draws_method = meth, m = 200, seed = 4, verbose = FALSE)
    r_dir <- multi_impute(d, tr, draws_method = meth, engine = eng, m = 200, seed = 4,
                          log_transform = FALSE, verbose = FALSE)
    miss <- r_dir$imputed_mask[, "b"]
    cat(eng, meth, "\n  stored-fit mean:", round(r_fit$pooled_point$b[miss], 1),
        "\n  direct mean    :", round(r_dir$pooled_point$b[miss], 1),
        "\n  stored-fit se  :", round(r_fit$se[miss, "b"], 1),
        "\n  direct se      :", round(r_dir$se[miss, "b"], 1), "\n")
  }
}
