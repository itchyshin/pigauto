suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(1); tr <- ape::rtree(30)
Y <- data.frame(a = ape::rTraitCont(tr), b = ape::rTraitCont(tr)); rownames(Y) <- tr$tip.label
Y$a[1:4] <- NA
pc <- list(n_chains = 2L, n_iter = 60L, burnin = 40L, keep_draws = 10L, auto_extend = FALSE, seed = 7L)
set.seed(123); ref <- runif(2)           # what the caller's stream would give
set.seed(123)
suppressWarnings(suppressMessages(multi_impute(Y, tr, m = 2L, draws_method = "posterior", log_transform = FALSE, verbose = FALSE, posterior_control = pc)))
after <- runif(2)
cat("caller next runif (expected, got):\n"); print(ref); print(after)
set.seed(123); s1 <- runif(1)
set.seed(99)
suppressWarnings(suppressMessages(multi_impute(Y, tr, m = 2L, draws_method = "posterior", log_transform = FALSE, verbose = FALSE, posterior_control = pc)))
a1 <- runif(1)
set.seed(5)
suppressWarnings(suppressMessages(multi_impute(Y, tr, m = 2L, draws_method = "posterior", log_transform = FALSE, verbose = FALSE, posterior_control = pc)))
a2 <- runif(1)
cat("two callers with different seeds get identical next draw after the call:", identical(a1, a2), a1, a2, "\n")
