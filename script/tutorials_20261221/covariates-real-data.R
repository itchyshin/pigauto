# Run from the package root: Rscript script/tutorials_20261221/covariates-real-data.R
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
options(pigauto.device = "cpu", width = 110, digits = 4)
L <- "."
suppressMessages(suppressWarnings(pkgload::load_all(L, quiet = TRUE)))
data(avonet300, tree300, ctmax_sim, package = "pigauto", envir = environment())
birds <- avonet300; rownames(birds) <- birds$Species_Key; birds <- birds[tree300$tip.label,-1]; tic <- function() NULL; toc <- function(x) NULL
a <- read.csv(file.path(L, "avonet/AVONET3_BirdTree.csv"), fileEncoding = "UTF-8-BOM", na.strings = c("", "NA")); rownames(a) <- gsub(" ", "_", a$Species3)
b <- a[rownames(birds), ]; b$abslat <- abs(b$Centroid.Latitude); sh <- function(e) suppressWarnings(suppressMessages(e))
one <- function(y, X, tree, reps, g = log, frac = .3) { ok <- complete.cases(X) & !is.na(y); sp <- names(y)[ok]; tr <- ape::keep.tip(tree, sp); y <- y[tr$tip.label]; X <- X[tr$tip.label, , drop = FALSE]; out <- NULL
  for (r in seq_len(reps)) { set.seed(r); h <- sample(length(y), round(frac * length(y))); d <- data.frame(y = y, row.names = names(y)); d$y[h] <- NA
    e <- function(f) sqrt(mean((g(completed_data(f)$y[h]) - g(y[h]))^2)); m <- lm(yy ~ ., data = cbind(yy = g(d$y), X))
    out <- rbind(out, c(mean_only = sqrt(mean((mean(g(d$y), na.rm = TRUE) - g(y[h]))^2)), none = e(sh(impute(d, tr, verbose = FALSE, seed = 1))), covariates = e(sh(impute(d, tr, covariates = X, verbose = FALSE, seed = 1))), as_columns = e(sh(impute(cbind(d, X), tr, verbose = FALSE, seed = 1))), lm = sqrt(mean((predict(m, X[h, , drop = FALSE]) - g(y[h]))^2)))) }
  print(c(n = length(y), round(colMeans(out), 3), cov_wins = sum(out[, 3] < out[, 2]), col_wins = sum(out[, 4] < out[, 2]), reps = reps)) }
gv <- function(v) setNames(b[[v]], rownames(b)); tic()
cat("Hand-wing index ~ |latitude| + migration (1-3)\n"); one(gv("Hand.Wing.Index"), transform(b["abslat"], mig = as.numeric(birds$Migration)), tree300, 12)
cat("Range size ~ |latitude|\n"); one(gv("Range.Size"), b["abslat"], tree300, 12)
cat("Mass ~ log wing length (a strong one)\n"); one(gv("Mass"), data.frame(lw = log(b$Wing.Length), row.names = rownames(b)), tree300, 12)
z <- read.csv(file.path(L, "useful/Delhey2019_plumage_lightness.csv")); rownames(z) <- z$TipLabel; data(tree_full, package = "pigauto", envir = environment())
X <- z[c("annual_mean_temperature","annual_precipitation","percent_tree_cover")]; ok <- complete.cases(X, z$lightness_male) & rownames(z) %in% tree_full$tip.label
set.seed(7); s <- sample(rownames(z)[ok], 500); cat("Male plumage lightness ~ temperature + rain + tree cover, 500 species\n"); one(setNames(z[s, "lightness_male"], s), as.data.frame(scale(X[s, ])), ape::keep.tip(tree_full, s), 8, g = identity)
toc("all")
cat("---bundled: lifestyle, migration\n")
for (v in c("Mass","Wing.Length","Tarsus.Length","Beak.Length_Culmen")) { y <- setNames(birds[[v]],rownames(birds)); cat(v,"~ lifestyle\n"); one(y, birds["Primary.Lifestyle"], tree300, 12); cat(v,"~ migration\n"); one(y, data.frame(mig=as.numeric(birds$Migration),row.names=rownames(birds)), tree300, 12) }
