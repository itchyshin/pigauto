# Verify M5-1: posterior_control$seed (top-level seed NULL) overwrites the caller's RNG stream.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(31); tr <- ape::rcoal(32)
Y <- data.frame(u = ape::rTraitCont(tr, sigma = 0.5), v = ape::rTraitCont(tr, sigma = 1)); rownames(Y) <- tr$tip.label
Y$v[c(2, 9, 17)] <- NA
pc <- list(n_chains = 2L, n_iter = 50L, burnin = 30L, keep_draws = 10L, auto_extend = FALSE, seed = 2025L)
run <- function(...) invisible(suppressWarnings(suppressMessages(
  multi_impute(Y, tr, m = 2L, draws_method = "posterior", log_transform = FALSE, verbose = FALSE, ...))))
set.seed(808); expected <- runif(2)
set.seed(808); run(posterior_control = pc); got <- runif(2)
cat("A: control seed only   expected", round(expected, 6), " got", round(got, 6), " identical:", identical(expected, got), "\n")
set.seed(1); run(posterior_control = pc); x1 <- runif(1)
set.seed(2); run(posterior_control = pc); x2 <- runif(1)
cat("B: different caller seeds -> same next draw?", identical(x1, x2), round(c(x1, x2), 6), "\n")
pc2 <- pc; pc2$seed <- NULL
set.seed(808); run(posterior_control = pc2, seed = 2025L); got2 <- runif(2)
cat("C: top-level seed      identical to expected:", identical(expected, got2), "\n")
