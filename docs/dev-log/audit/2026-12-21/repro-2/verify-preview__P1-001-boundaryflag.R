# Run from repository root. For each draw: does an inward restart fail, and was the
# retained first fit flagged boundary? Uses a scratch tolerant copy of .tree_reml.
pkgload::load_all(".", quiet = TRUE)
ns <- asNamespace("pigauto")
src <- deparse(ns$.tree_reml)
i <- grep("candidate <- solve_joint(initial, refine = TRUE)", src, fixed = TRUE)
src[i] <- sub("solve_joint(initial, refine = TRUE)",
  "tryCatch(solve_joint(initial, refine = TRUE), error = function(e) {.GlobalEnv$failed <- TRUE; fit})",
  src[i], fixed = TRUE)
tolerant <- eval(parse(text = src), envir = ns)
one <- function(seed, noise, k) {
  set.seed(seed); n <- 32
  tr <- ape::rtree(n)
  x <- matrix(rnorm(n * k), n, k)
  x[, 2] <- 0.8 * x[, 1] + rnorm(n, sd = noise)
  x[sample(n, 5), 2] <- NA; if (k > 2) x[sample(n, 5), 3] <- NA
  top <- ns$.sparse_tree_topology(tr)
  .GlobalEnv$failed <- FALSE
  m <- tryCatch(tolerant(scale(x), top), error = function(e) NULL)
  c(first_failed = is.null(m), restart_failed = .GlobalEnv$failed,
    boundary = if (is.null(m)) NA else m$boundary)
}
for (noise in as.numeric(commandArgs(TRUE))) for (k in 2:3) {
  r <- t(sapply(9100 + 1:40, one, noise = noise, k = k))
  cat(sprintf("noise=%-6g k=%d  first-fit errors=%d  restart failures=%d  of which boundary=FALSE: %d\n",
      noise, k, sum(r[, 1]), sum(r[, 2]), sum(r[, 2] & !r[, 3], na.rm = TRUE)))
}
