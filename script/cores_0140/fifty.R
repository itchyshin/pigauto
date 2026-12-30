# The two 50,000-species tables of the page on large trees, with the new code. Rscript fifty.R <easy|hard> <threads> <out.rds>
a <- commandArgs(TRUE); B <- path.expand("~/hsq_work/pigauto-recovery-tests-20261224"); .libPaths(c(file.path(B, "lib/cpc5"), .libPaths()))
suppressMessages(library(pigauto)); n <- if (length(a) > 3) as.integer(a[4]) else 50000L
if (a[1] == "easy") {                      # as rowsreml/er29.R
  set.seed(1); tree <- ape::rtree(n); bm <- function() as.numeric(scale(ape::rTraitCont(tree)[tree$tip.label]))
  x <- bm(); z <- function(r = .6) r * x + sqrt(1 - r^2) * bm(); tf <- function() z() > 0
  d <- data.frame(n1 = exp(x), n2 = exp(z()), n3 = exp(z()), n4 = exp(z()), row.names = tree$tip.label); for (k in 1:7) d[[paste0("yn", k)]] <- tf()
  share <- seq(.2, .9, length.out = 11); for (j in seq_along(d)) d[[j]][runif(n) < share[j]] <- NA; seed <- 42L
} else { z <- readRDS(sprintf("%s/rev/tm/%d.rds", B, n)); d <- z$d; tree <- z$tr; seed <- 1L; set.seed(1) }
t <- system.time(r <- suppressWarnings(suppressMessages(multi_impute(d, tree, m = 50, seed = seed, threads = as.integer(a[2]), verbose = FALSE))))
v <- names(d)[vapply(d, is.numeric, NA)][1:2]; f <- stats::as.formula(sprintf("log(%s) ~ log(%s)", v[1], v[2]))
q <- pool_mi(with_imputations(r, function(x) lm(f, x)))
saveRDS(lapply(r$datasets, function(x) as.data.frame(lapply(x, function(y) if (is.numeric(y)) y else as.character(y)))), a[3])
cat("FIFTY", a[1:2], n, "| elapsed", round(t[[3]]), "cpu", round(t[[1]] + t[[4]]), r$posterior$sampling$from, "moved", round(r$posterior$sampling$moved, 3), "| slope", signif(q$estimate[2], 7), "se", signif(q$std.error[2], 5), "\n")
