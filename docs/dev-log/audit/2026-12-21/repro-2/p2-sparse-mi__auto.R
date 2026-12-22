pkgload::load_all(".", quiet = TRUE)
set.seed(2)
mk <- function(n, miss) {
  tr <- ape::rtree(n); tr$edge.length <- tr$edge.length / max(ape::node.depth.edgelength(tr))
  x <- as.numeric(ape::rTraitCont(tr, "BM")); y <- 0.5*x + as.numeric(ape::rTraitCont(tr,"BM"))
  d <- data.frame(a = x, b = y, row.names = tr$tip.label)
  d$b[sample(n, miss)] <- NA
  list(d = d, tr = tr)
}
s <- mk(1000, 300)
set.seed(5); s0 <- .Random.seed
t0 <- system.time(r <- impute(s$d, s$tree %||% s$tr, engine = "auto", log_transform = FALSE, seed = 11, verbose = FALSE))
cat("engine:", r$engine, "requested:", r$requested_engine, "time", t0[3], "\n")
cat("RNG preserved:", identical(s0, .Random.seed), "\n")
cat("class:", class(r), "\n")
s2 <- mk(40, 5)
r2 <- impute(s2$d, s2$tr, engine = "auto", log_transform = FALSE, verbose = FALSE)
cat("small:", r2$engine, r2$requested_engine, "\n")
