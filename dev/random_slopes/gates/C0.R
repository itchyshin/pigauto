# Slopes off: the same results as the branch this work starts from, to 1e-10.
# Rscript C0.R <library with the base version> <library with this version>
a <- commandArgs(TRUE)
if (length(a) == 3L) {
  library(pigauto, lib.loc = a[1]); data(avonet300, tree300, ctmax_sim); num <- c("Mass", "Wing.Length", "Beak.Length_Culmen")
  d <- avonet300; rownames(d) <- d$Species_Key; d <- d[c(num, "Trophic.Level", "Primary.Lifestyle", "Migration")]; set.seed(1); for (j in seq_along(d)) d[sample(300, 60), j] <- NA
  cl <- data.frame(x = rnorm(300), row.names = rownames(d)); ct <- ctmax_sim[c("species", "CTmax")]; ta <- ctmax_sim[c("species", "acclim_temp")]
  q <- function(e) suppressWarnings(suppressMessages(e)); im <- function(...) { r <- q(impute(..., seed = 1, verbose = FALSE)); list(names(r), r$completed, r$prediction$se, r$prediction$conformal_lower, r$prediction$conformal_upper, r$evaluation) }
  out <- list(mixed = im(d, tree300), older = im(d, tree300, trait_model = "older"), cov = im(d[num], tree300, covariates = cl), rows = im(ct, tree300, species_col = "species", covariates = ta),
    rows_older = im(ct, tree300, species_col = "species", trait_model = "older"), joint = q(multi_impute(d[num], tree300, m = 3, draws_method = "joint", seed = 1))$datasets,
    post = q(multi_impute(d[num[1:2]], tree300, m = 2, seed = 1))$datasets, conf = q(multi_impute(d[num], tree300, m = 2, draws_method = "conformal", seed = 1))$datasets)
  saveRDS(out, a[2]); quit()
}
me <- "pkg/dev/random_slopes/gates/C0.R"; for (i in 1:2) stopifnot(system2("Rscript", c(me, a[i], sprintf("build/c0_%d.rds", i), "one")) == 0)
x <- readRDS("build/c0_1.rds"); y <- readRDS("build/c0_2.rds"); r <- vapply(names(x), function(n) isTRUE(all.equal(x[[n]], y[[n]], tolerance = 1e-10)), NA); print(r)
if (all(r)) cat("C0 PASS\n") else { for (n in names(x)[!r]) print(all.equal(x[[n]], y[[n]], tolerance = 1e-10)); cat("C0 FAIL\n"); quit(status = 1) }
