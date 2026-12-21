suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(31); trs <- lapply(1:2, function(i) ape::rtree(32)); tl <- trs[[1]]$tip.label
trs[[2]] <- ape::rtree(32, tip.label = tl); class(trs) <- "multiPhylo"
df <- data.frame(x = rnorm(32), y = rnorm(32), row.names = tl); df$x[3:8] <- NA
chk <- function(lbl, expr) { set.seed(2024); a <- runif(1); set.seed(2024)
  r <- tryCatch({ force(expr); identical(a, runif(1)) }, error = function(e) paste("ERROR", conditionMessage(e)))
  cat(lbl, ": caller RNG preserved =", r, "\n") }
chk("C3 mit conformal seed=9", suppressWarnings(multi_impute_trees(df, trs, m_per_tree = 2L, seed = 9, verbose = FALSE, draws_method = "conformal")))
chk("C3 mit mc_dropout seed=9", suppressWarnings(multi_impute_trees(df, trs, m_per_tree = 2L, seed = 9, verbose = FALSE, draws_method = "mc_dropout")))
chk("ctrl multi_impute conformal seed=9", suppressWarnings(multi_impute(df, trs[[1]], m = 2L, seed = 9, verbose = FALSE, draws_method = "conformal")))
cat("mit default draws_method:", deparse(formals(multi_impute_trees)$draws_method), "\n")
set.seed(5); dat <- data.frame(y = rnorm(40), x = rnorm(40), z = rnorm(40)); dat$x[c(2,9,17,30)] <- NA
chk("C4 mia lm seed=3", multi_impute_analysis(dat, y ~ x + z, missing = "x", model = "lm", m = 3, seed = 3))
dat$yb <- rbinom(40,1,0.5)
chk("C4 mia glm seed=3", suppressWarnings(multi_impute_analysis(dat, yb ~ x + z, missing = "x", model = "glm", m = 2, seed = 3)))
# C5
r <- suppressWarnings(impute(df, trs[[1]], verbose = FALSE))
cat("C5 gnn in cfg:", r$fit$model_config$gnn %||% NA, " seed:", deparse(r$fit$model_config$seed), "\n")
set.seed(100); p1 <- predict(r$fit, n_imputations = 3L); u1 <- runif(1)
p2 <- predict(r$fit, n_imputations = 3L); u2 <- runif(1)
xs <- function(p) sapply(p$imputed_datasets, function(d) d$x[3])
cat("C5 draws call1:", round(xs(p1),4), "\nC5 draws call2:", round(xs(p2),4), "\n")
cat("C5 identical across unseeded calls:", identical(p1$imputed_datasets, p2$imputed_datasets), "\n")
set.seed(100); p3 <- predict(r$fit, n_imputations = 3L); set.seed(101); p4 <- predict(r$fit, n_imputations = 3L)
cat("C5 different caller seeds give different draws:", !identical(p3$imputed_datasets, p4$imputed_datasets), "\n")
