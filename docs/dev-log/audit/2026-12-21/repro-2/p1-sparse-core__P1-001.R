# Run from repository root. Two near-redundant traits, n = 30 tips, gnn not involved.
pkgload::load_all(".", quiet=TRUE)
set.seed(1009); n <- 30
tr <- ape::rtree(n); tl <- tr$tip.label
x1 <- rnorm(n)
x2 <- x1 + rnorm(n, sd = .001)
df <- data.frame(a = x1, b = x2, row.names = tl); df$a[sample(n, 5)] <- NA
top <- .sparse_tree_topology(tr)
L <- scale(as.matrix(df[match(top$tree$tip.label, rownames(df)), ]))
# Instrument solve_joint to see which call fails
trace(stats::optim, quote(cat("optim call: lambda start =", tail(par, 1), "\n")), print = FALSE)
print(tryCatch({ .sparse_joint_fit(df, top, match(top$tree$tip.label, rownames(df)), c(a="continuous", b="continuous")); "ok" }, error = function(e) conditionMessage(e)))
untrace(stats::optim)
