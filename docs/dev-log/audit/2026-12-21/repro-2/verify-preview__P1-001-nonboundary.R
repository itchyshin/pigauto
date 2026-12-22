# Run from repository root. Find the noise = 0.02, k = 2 draw whose restart fails
# with boundary = FALSE, then show shipped .sparse_joint_fit() vs tolerant copy.
pkgload::load_all(".", quiet = TRUE)
ns <- asNamespace("pigauto")
src <- deparse(ns$.tree_reml)
i <- grep("candidate <- solve_joint(initial, refine = TRUE)", src, fixed = TRUE)
src[i] <- sub("solve_joint(initial, refine = TRUE)",
  "tryCatch(solve_joint(initial, refine = TRUE), error = function(e) {.GlobalEnv$failed <- TRUE; fit})",
  src[i], fixed = TRUE)
tolerant <- eval(parse(text = src), envir = ns)
make <- function(seed, n = 32, k = 2, noise = 0.02) {
  set.seed(seed); tr <- ape::rtree(n)
  x <- matrix(rnorm(n * k), n, k); x[, 2] <- 0.8 * x[, 1] + rnorm(n, sd = noise)
  x[sample(n, 5), 2] <- NA
  list(tr = tr, x = x)
}
for (s in 9100 + 1:40) {
  d <- make(s); top <- ns$.sparse_tree_topology(d$tr)
  .GlobalEnv$failed <- FALSE
  m <- tolerant(scale(d$x), top)
  if (.GlobalEnv$failed && !m$boundary) break
}
cat("seed", s, ": tolerant first fit lambda =", m$lambda, " boundary =", m$boundary,
    " nll =", m$nll, "\n")
df <- data.frame(a = d$x[, 1], b = d$x[, 2], row.names = d$tr$tip.label)
rows <- match(top$tree$tip.label, rownames(df))
cat("shipped .sparse_joint_fit(): ")
r <- tryCatch(ns$.sparse_joint_fit(df, top, rows, c(a = "continuous", b = "continuous")),
              warning = function(w) paste("WARNING:", conditionMessage(w)),
              error = function(e) paste("ERROR:", conditionMessage(e)))
print(if (is.character(r)) r else "returned a fit")
cat("shipped impute(engine = 'sparse_joint'): ")
r2 <- tryCatch({impute(df, d$tr, engine = "sparse_joint", log_transform = FALSE); "returned"},
               error = function(e) paste("ERROR:", conditionMessage(e)))
print(r2)
