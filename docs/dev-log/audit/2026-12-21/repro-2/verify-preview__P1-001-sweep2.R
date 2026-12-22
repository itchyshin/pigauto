# Run from repository root. Independent sweep: 2 traits, varying DGP, logs every optim call.
pkgload::load_all(".", quiet = TRUE)
ns <- asNamespace("pigauto")
trlog <- new.env(); trlog$calls <- list()
trace(stats::optim, exit = quote({
  r <- returnValue()
  .GlobalEnv$trlog$calls[[length(.GlobalEnv$trlog$calls) + 1L]] <- c(start_lambda = tail(par, 1),
    end_lambda = tail(r$par, 1), conv = r$convergence, value = r$value)
}), print = FALSE, where = asNamespace("stats"))
args <- commandArgs(TRUE); dgp <- args[1]; nseed <- as.integer(args[2])
run <- function(seed) {
  set.seed(seed); n <- 34
  tr <- ape::rtree(n); tl <- tr$tip.label
  x1 <- switch(dgp, iid = rexp(n), bm = as.numeric(ape::rTraitCont(tr)))
  x2 <- 0.5 * x1 + 3 + rnorm(n, sd = as.numeric(args[3]))
  df <- data.frame(q = x2, p = x1, row.names = tl)
  df$q[sample(n, 4)] <- NA
  top <- ns$.sparse_tree_topology(tr)
  trlog$calls <- list(); w <- character()
  res <- tryCatch(withCallingHandlers(
    { f <- ns$.sparse_joint_fit(df, top, match(top$tree$tip.label, rownames(df)),
                                 c(q = "continuous", p = "continuous")); "ok" },
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }),
    error = function(e) paste("ERROR:", conditionMessage(e)))
  list(res = res, warn = length(w), calls = do.call(rbind, trlog$calls))
}
out <- lapply(seq_len(nseed) + 7700, run)
st <- vapply(out, `[[`, "", "res")
print(table(st))
cat("n restarts run:", sum(vapply(out, function(o) nrow(o$calls) > 1, NA)), "\n")
bad <- which(startsWith(st, "ERROR"))
cat("failing seeds:", 7700 + bad, "\n")
for (b in head(bad, 3)) { cat("\nseed", 7700 + b, "\n"); print(out[[b]]$calls) }
