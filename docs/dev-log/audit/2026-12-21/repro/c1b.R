suppressMessages(pkgload::load_all(".", quiet = TRUE))
# direct check of class "1" mapping
orig <- data.frame(b = c(0, NA, 1, NA)); rownames(orig) <- paste0("s",1:4)
imp <- data.frame(b = factor(c("0","1","1","0"), levels = c("0","1"))); rownames(imp) <- rownames(orig)
print(build_completed(orig, imp)$completed)
set.seed(78); tr <- ape::rtree(36)
d <- data.frame(x = rnorm(36), b = as.numeric(rbinom(36,1,0.5)), row.names = tr$tip.label)
d$b[c(5, 11:16)] <- NA
for (dm in c("conformal","mc_dropout")) {
 mi <- tryCatch(multi_impute(d, tr, m = 3L, trait_types = c(b = "binary"), verbose = FALSE, seed = 4, draws_method = dm),
   error = function(e) e)
 if (inherits(mi, "error")) { cat(dm, "ERROR:", conditionMessage(mi), "\n"); next }
 cat(dm, ": values in imputed b cells across datasets:", paste(sort(unique(unlist(lapply(mi$datasets, function(z) z$b[is.na(d$b)])))), collapse=","), "\n")
}
