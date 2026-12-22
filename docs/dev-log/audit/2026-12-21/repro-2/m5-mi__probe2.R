suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(2); tr <- ape::rtree(30)
sp <- rep(tr$tip.label, each = 2)
df <- data.frame(species = sp, x = rnorm(60), b = factor(sample(c("n","y"), 60, TRUE)),
                 cat = factor(sample(c("A","B","C"), 60, TRUE)),
                 o = factor(sample(c("l","m","h"), 60, TRUE), levels=c("l","m","h"), ordered=TRUE),
                 stringsAsFactors = FALSE)
df$b[c(3,10,21,40)] <- NA; df$x[c(5,6,33)] <- NA; df$cat[c(7,30)] <- NA; df$o[c(9,50)] <- NA
mi <- tryCatch(multi_impute(df, tr, m = 3L, draws_method = "conformal", species_col = "species",
        epochs = 20L, verbose = FALSE, seed = 1L), error = function(e) e)
if (inherits(mi, "error")) { print(conditionMessage(mi)) } else {
 for (k in 1:3) { d <- mi$datasets[[k]]; cat("draw", k, "NA left:", sum(is.na(d)), " observed changed:",
   sum(!is.na(df$x) & d$x != df$x, na.rm=TRUE) + sum(!is.na(df$b) & as.character(d$b) != as.character(df$b), na.rm=TRUE), "\n") }
 print(mi$datasets[[1]][c(3,10,21,40),"b"]); print(mi$datasets[[2]][c(3,10,21,40),"b"]); print(mi$datasets[[3]][c(3,10,21,40),"b"])
}
