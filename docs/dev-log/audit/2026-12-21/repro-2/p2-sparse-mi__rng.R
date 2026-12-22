pkgload::load_all(".", quiet = TRUE)
set.seed(3)
tr <- ape::rtree(40); tr$edge.length <- tr$edge.length / max(ape::node.depth.edgelength(tr))
x <- as.numeric(ape::rTraitCont(tr, "BM")); y <- 3*x + as.numeric(ape::rTraitCont(tr, "BM"))
d <- data.frame(a = x, b = y, row.names = tr$tip.label); d$b[c(2,7,11,19,25)] <- NA
chk <- function(label, expr) { set.seed(9); s <- .Random.seed; force(expr); cat(label, identical(s, .Random.seed), "\n") }
for (eng in c("sparse_joint","classic")) {
  chk(paste(eng,"impute profile"), impute(d, tr, engine=eng, draws_method="reml_profile", m=50, seed=1, log_transform=FALSE, verbose=FALSE))
  chk(paste(eng,"mi profile"), multi_impute(d, tr, m=50, engine=eng, draws_method="reml_profile", seed=1, log_transform=FALSE, verbose=FALSE))
}
f <- impute(d, tr, engine="classic", draws_method="fit_once", log_transform=FALSE, verbose=FALSE)
chk("fit reuse", multi_impute(fit=f, draws_method="reml_bootstrap", m=20, seed=1, verbose=FALSE))
# pooling guard
r <- multi_impute(d, tr, m=50, engine="sparse_joint", draws_method="reml_profile", seed=1, log_transform=FALSE, verbose=FALSE)
print(try(with_imputations(r, function(z) lm(b ~ a, z)), silent=TRUE))
r$mi_workflow <- NULL
