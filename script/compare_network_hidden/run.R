# Does the advice of compare_network() hold when only one trait has gaps?
# holdout = "clade" and "species" hide every trait of the chosen species. Here the gaps of the table itself are
# in y only, or in both traits, and the advice is compared with the errors on those gaps (never shown to any fit).
# Rscript run.R <library> <first table> <last table> <output folder>
a <- commandArgs(TRUE)
.libPaths(c(a[1], .libPaths()))
suppressMessages(library(pigauto))
torch::torch_set_num_threads(1L)
ids <- as.integer(a[2]):as.integer(a[3]); dir.create(a[4], showWarnings = FALSE, recursive = TRUE)
design <- expand.grid(shape = c("line", "mild", "strong"), lambda = c(0.1, 0.9), stringsAsFactors = FALSE)
n <- 300L
hide_all <- getFromNamespace(".hide_known", "pigauto")
hide_y <- function(traits, ...) { h <- hide_all(traits, ...); for (v in setdiff(names(h), "y")) h[[v]] <- integer(0); h }
environment(hide_y) <- globalenv()
set_hide <- function(f) assignInNamespace(".hide_known", f, "pigauto")
off_on <- function(gaps, tree, truth, rows, seed, ...) {
  e <- vapply(c(FALSE, TRUE), function(g) {
    r <- suppressWarnings(suppressMessages(impute(gaps, tree, gnn = g, seed = seed, verbose = FALSE, threads = 1L, ...)))
    sqrt(mean((completed_data(r)$y[rows] - truth[rows])^2))
  }, 0)
  100 * (e[2] / e[1] - 1)
}
advice <- function(gaps, tree, holdout, seed, ...) {
  # (hiding y only, a round can pick a clade in which y is already missing; that test is then left out)
  x <- tryCatch(as.data.frame(compare_network(gaps, tree, holdout = holdout, seed = seed, verbose = FALSE, threads = 1L, ...)), error = function(e) {
    if (!grepl("Nothing was hidden", conditionMessage(e))) stop(e)
    message("left out: ", holdout)
    data.frame(trait = "y", change = NA_real_, lower_in = NA_real_, weight = NA_real_, advice = NA_character_)
  })
  x[x$trait == "y", c("change", "lower_in", "weight", "advice")]
}
for (id in ids) {
  file <- file.path(a[4], sprintf("%04d.rds", id)); if (file.exists(file)) next
  d <- design[(id - 1L) %% nrow(design) + 1L, ]
  set.seed(770000L + id)
  tree <- ape::rcoal(n); tree$edge.length <- tree$edge.length / max(ape::node.depth.edgelength(tree))
  draw <- function(lambda) { L <- chol(lambda * ape::vcv(tree) + (1 - lambda) * diag(n)); drop(crossprod(L, rnorm(n))) }
  x <- draw(d$lambda); e <- draw(d$lambda) * 0.5
  y <- switch(d$shape, line = 0.8 * x, mild = 0.6 * x + 0.16 * (x^2 - 1), strong = 0.64 * (x^2 - 1)) + e
  full <- data.frame(x = x, y = y, row.names = tree$tip.label)
  sizes <- vapply(n + seq_len(tree$Nnode), function(v) length(ape::extract.clade(tree, v)$tip.label), 0L)
  ok <- which(sizes >= 0.10 * n & sizes <= 0.30 * n)
  if (!length(ok)) { saveRDS(NULL, file); next }
  clade <- match(ape::extract.clade(tree, n + ok[sample.int(length(ok), 1L)])$tip.label, tree$tip.label)
  some <- sort(sample.int(n, 60L))
  t0 <- proc.time()[[3]]; out <- list()
  add <- function(gaps_in, rows, tests) {
    g <- full; g$y[rows] <- NA; if (gaps_in == "both") g$x[rows] <- NA
    true <- off_on(g, tree, y, rows, id)
    for (k in tests) {
      set_hide(if (k[2] == "y") hide_y else hide_all)
      out[[length(out) + 1L]] <<- data.frame(id = id, d, gaps = if (identical(rows, clade)) "clade" else "scattered", gaps_in = gaps_in,
        test = k[1], hides = k[2], true = true, advice(g, tree, k[1], 1000L + id), row.names = NULL)
    }
    set_hide(hide_all)
  }
  add("y", clade, list(c("clade", "all"), c("clade", "y"), c("cell", "all")))
  add("both", clade, list(c("clade", "all")))
  add("y", some, list(c("species", "all"), c("species", "y"), c("cell", "all")))
  # the measured trait as a covariate: covariates are never hidden
  g <- full["y"]; g$y[clade] <- NA
  true <- off_on(g, tree, y, clade, id, covariates = full["x"])
  out[[length(out) + 1L]] <- data.frame(id = id, d, gaps = "clade", gaps_in = "y", test = "clade", hides = "covariate", true = true,
    advice(g, tree, "clade", 1000L + id, covariates = full["x"]), row.names = NULL)
  out <- do.call(rbind, out); attr(out, "seconds") <- proc.time()[[3]] - t0
  saveRDS(out, file); cat(id, round(attr(out, "seconds")), "s\n")
}
