# Run from repository root. Single case: seed 7701, 34-tip rtree, p ~ Exp(1) iid,
# q = 0.5 p + 3 + N(0, 0.0005^2), 4 cells of q missing.
pkgload::load_all(".", quiet = TRUE)
ns <- asNamespace("pigauto")
set.seed(7701); n <- 34
tr <- ape::rtree(n); tl <- tr$tip.label
x1 <- rexp(n); x2 <- 0.5 * x1 + 3 + rnorm(n, sd = 0.0005)
df <- data.frame(q = x2, p = x1, row.names = tl); df$q[sample(n, 4)] <- NA
top <- ns$.sparse_tree_topology(tr)
rows <- match(top$tree$tip.label, rownames(df))
types <- c(q = "continuous", p = "continuous")
cat("1) shipped .sparse_joint_fit():\n")
print(tryCatch(ns$.sparse_joint_fit(df, top, rows, types), error = function(e) conditionMessage(e)))
# Scratch copy of .tree_reml that keeps the first fit if an inward restart fails.
src <- deparse(ns$.tree_reml)
i <- grep("candidate <- solve_joint(initial, refine = TRUE)", src, fixed = TRUE)
src[i] <- sub("solve_joint(initial, refine = TRUE)",
              "tryCatch(solve_joint(initial, refine = TRUE), error = function(e) {cat('   restart failed:', conditionMessage(e), '\\n'); fit})",
              src[i], fixed = TRUE)
tolerant <- eval(parse(text = src), envir = ns)
L <- as.matrix(df[rows, names(types)]); rownames(L) <- top$tree$tip.label
L <- scale(L)
m <- tolerant(L, top)
cat("2) tolerant scratch copy: lambda =", m$lambda, " nll =", m$nll, " boundary =", m$boundary, "\n")
cat("   Sigma (scaled):\n"); print(m$Sigma)
miss <- which(is.na(L[, "q"]))
pred <- m$mu[miss, 1] * attr(L, "scaled:scale")["q"] + attr(L, "scaled:center")["q"]
truth <- 0.5 * x1[match(rownames(L)[miss], tl)] + 3
print(cbind(pred = pred, approx_truth = truth, var = m$var[miss, 1]))
