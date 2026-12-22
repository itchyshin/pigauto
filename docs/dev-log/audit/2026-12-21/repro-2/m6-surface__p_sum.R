suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(2); tree <- ape::rtree(30); df <- simulate_mixed_traits(tree)
df$cont1[1:4] <- NA; df$binary_trait[5:7] <- NA; df$cat_trait[8:10] <- NA
extra <- df[1:2, ]; rownames(extra) <- c("zzz1","zzz2"); extra[] <- lapply(extra, function(c) c[NA_integer_][1:2]) ; 
res <- suppressWarnings(impute(df, tree, verbose = FALSE, gnn = FALSE, seed = 1))
s <- summary(res); print(s$counts); print(s$per_trait)
cat("NA in df:", sum(is.na(df)), " NA in completed:", sum(is.na(res$completed)), " mask TRUE:", sum(res$imputed_mask), "\n")
print(sapply(res$completed[c(1,5,8)], class)); print(res$completed[c(1:10), c(1,3,4)])
