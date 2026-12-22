suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(31); tr <- ape::rtree(32)
df <- data.frame(x = rnorm(32), y = rnorm(32), row.names = tr$tip.label); df$x[3:8] <- NA
r <- suppressWarnings(impute(df, tr, verbose = FALSE))
set.seed(100); a <- runif(1); set.seed(100)
p1 <- predict(r$fit, n_imputations = 3L); p2 <- predict(r$fit, n_imputations = 3L)
cat("caller stream untouched by unseeded predict:", identical(a, runif(1)), "\n")
xs <- function(p) round(sapply(p$imputed_datasets, function(d) d$x[3]), 4)
cat("call1:", xs(p1), " call2:", xs(p2), "\n")
cat("back-to-back unseeded calls identical:", identical(p1$imputed_datasets, p2$imputed_datasets), "\n")
for (i in 1:3) cat("loop call", i, ":", xs(predict(r$fit, n_imputations = 3L)), "\n")
# multi_impute (seed NULL) different datasets?
mi <- suppressWarnings(multi_impute(df, tr, m = 3L, verbose = FALSE))
cat("multi_impute seed=NULL draws:", round(sapply(mi$datasets, function(d) d$x[3]),4), "\n")
