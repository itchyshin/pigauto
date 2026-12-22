# Run from repository root. Incomplete response in column 2, predictor in column 1.
pkgload::load_all(".", quiet = TRUE)
set.seed(1)
tr <- ape::rtree(40); tr$edge.length <- tr$edge.length / max(ape::node.depth.edgelength(tr))
x <- as.numeric(ape::rTraitCont(tr, "BM")); names(x) <- tr$tip.label
y <- 3 * x + 0.1 * rnorm(40) + 100          # response on a very different scale/location
d <- data.frame(pred = x, resp = y[tr$tip.label], row.names = tr$tip.label)
truth <- d$resp; miss <- c(3, 9, 15, 22, 30); d$resp[miss] <- NA
for (eng in c("sparse_joint", "classic")) {
  r <- multi_impute(d, tr, m = 200, draws_method = "reml_profile", engine = eng,
                    log_transform = FALSE, seed = 1, verbose = FALSE)
  cat(eng, "\n truth    :", round(truth[miss], 2),
      "\n pooled   :", round(r$pooled_point$resp[miss], 2), "\n")
  # same data, response in column 1
  d2 <- d[, c("resp", "pred")]
  r2 <- multi_impute(d2, tr, m = 200, draws_method = "reml_profile", engine = eng,
                     log_transform = FALSE, seed = 1, verbose = FALSE)
  cat(" resp-first pooled:", round(r2$pooled_point$resp[miss], 2), "\n")
}
