pkgload::load_all(".", quiet = TRUE)
set.seed(3)
tr <- ape::rtree(40); tr$edge.length <- tr$edge.length / max(ape::node.depth.edgelength(tr))
x <- as.numeric(ape::rTraitCont(tr, "BM")); y <- 3*x + as.numeric(ape::rTraitCont(tr, "BM"))
d <- data.frame(a = 50 + 20*x, b = 1000 + 400*y, row.names = tr$tip.label)
d$b[c(2, 7, 11, 19, 25)] <- NA
for (eng in c("sparse_joint","classic")) {
 f <- impute(d, tr, engine = eng, draws_method = "fit_once", log_transform = FALSE, verbose = FALSE)
 p <- f$predictions; print(p[p$status=="imputed" & p$trait=="b", c("species","estimate","predictive_sd")])
 print(unlist(f$reml_fit$base[c("lambda")]))
}
