# Run from repository root: Rscript <this> (working dir = preview checkout)
pkgload::load_all(".", quiet = TRUE)
ns <- asNamespace("pigauto")
trlog <- new.env(); .GlobalEnv$trlog$calls <- list()
trace(stats::optim, exit = quote({
  r <- returnValue()
  .GlobalEnv$trlog$calls[[length(.GlobalEnv$trlog$calls) + 1L]] <- c(start_lambda = tail(par, 1),
    end_lambda = tail(r$par, 1), conv = r$convergence, value = r$value)
}), print = FALSE, where = asNamespace("stats"))
run <- function(seed, n = 36, sd_noise = 0.002, nmiss = 6, k = 3) {
  set.seed(seed)
  tr <- ape::rcoal(n); tl <- tr$tip.label
  x1 <- as.numeric(ape::rTraitCont(tr))           # BM trait, lambda ~ 1
  x2 <- -2 * x1 + rnorm(n, sd = sd_noise)          # near-redundant, negative
  df <- data.frame(p = x1, q = x2, row.names = tl)
  if (k == 3) df$r <- rnorm(n)
  df$q[sample(n, nmiss)] <- NA
  df <- df[sample(n), ]                             # shuffled rows
  top <- ns$.sparse_tree_topology(tr)
  types <- setNames(rep("continuous", ncol(df)), names(df))
  .GlobalEnv$trlog$calls <- list()
  res <- tryCatch(withCallingHandlers(
    { ns$.sparse_joint_fit(df, top, match(top$tree$tip.label, rownames(df)), types); "ok" },
    warning = function(w) { message("  warning: ", conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) paste("ERROR:", conditionMessage(e)))
  list(res = res, calls = do.call(rbind, .GlobalEnv$trlog$calls))
}
out <- lapply(1:60, function(s) run(5000 + s))
st <- vapply(out, `[[`, "", "res")
print(table(st))
bad <- which(startsWith(st, "ERROR"))
cat("failing seeds:", 5000 + bad, "\n")
for (b in head(bad, 3)) { cat("\nseed", 5000 + b, "\n"); print(out[[b]]$calls) }
