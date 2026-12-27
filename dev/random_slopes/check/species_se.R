# Rscript species_se.R <lib> <from> <to>: do slope +/- 1.96 SE of each species hold its true slope? 20, 50 and 200 species
A <- commandArgs(TRUE); .libPaths(c(path.expand("~/hsq_work/pigauto-slopes/lib"), .libPaths())); library(pigauto, lib.loc = A[1])
source("pkg/dev/random_slopes/check/sim_table.R")
for (rep in A[2]:A[3]) for (S in c(20, 50, 200)) {
  s <- sim_table(S = S, vP = .1, vS = .1, seed = 7e6 + 1000 * rep + S); none <- sample(s$tree$tip.label, S / 5); s$traits$y1[s$traits$species %in% none] <- NA
  r <- tryCatch({ q <- suppressWarnings(suppressMessages(impute(s$traits, s$tree, species_col = "species", covariates = s$cov[c("species", "year", "size")], log_transform = FALSE, seed = rep, verbose = FALSE, missing_frac = 0, species_slopes = "year")))
    b <- q$row_model$by_species; stopifnot(!is.null(b)); hit <- abs(b$slope - s$beta - s$b[match(b$species, s$tree$tip.label), 1]) < 1.96 * b$se; new <- b$species %in% none
    data.frame(S, rep, measured = mean(hit[!new]), none = mean(hit[new])) }, error = function(e) data.frame(S, rep, measured = NA, none = NA))
  cat(basename(A[1]), unlist(r), "\n")
}
