# Rscript fill.R <from> <to>: coverage of the fills, SE matched to the row of the user; every setting of final.R, no filled tables
.libPaths(c(path.expand("~/hsq_work/pigauto-slopes/lib"), .libPaths())); library(pigauto, lib.loc = path.expand("~/hsq_work/pigauto-slopes/finallib"))
here <- path.expand("~/hsq_work/pigauto-slopes"); source(file.path(here, "pkg/dev/random_slopes/check/sim_table.R"))
A <- as.integer(commandArgs(TRUE)); out <- file.path(here, "fill"); dir.create(out, FALSE)
P <- list(list(), list(vP = .2), list(vS = .2), list(vP = .1, vS = .1), list(vP = .1, vS = .1, raw = TRUE), list(vP = .1, vS = .1, K = 2, dep = TRUE),
          list(vP = .1, vS = .1, G = 12), list(vP = .1, vS = .1, G = 12), list(vP = 0, vS = 0))
for (rep in A[1]:A[2]) for (set in 1:9) {
  s <- do.call(sim_table, c(P[[set]], seed = 100000 * set + rep)); group <- set %in% 7:8
  if (set == 8) { far <- s$cov$src == "g1"; s$traits$y1[far] <- s$traits$y1[far] + 3; s$full$y1[far] <- s$full$y1[far] + 3 }
  arg <- list(s$traits, s$tree, species_col = "species", covariates = s$cov[c("species", "year", "size", if (group) "src")], log_transform = FALSE, seed = rep, verbose = FALSE, missing_frac = 0)
  if (set != 1) arg <- c(arg, species_slopes = "year", slope_x = if (set == 5) "raw" else "within"); if (group) arg <- c(arg, row_group = "src")
  gap <- is.na(s$traits$y1); new <- !s$full$species[gap] %in% s$full$species[!gap]
  r <- tryCatch({ q <- suppressMessages(do.call(impute, arg)); at <- match(seq_along(gap), q$data$input_row_order)
    stopifnot(isTRUE(all.equal(unname(q$prediction$imputed$y1[at][gap]), unname(q$completed$y1[gap]))))  # the row order is right
    hit <- abs(q$completed$y1 - s$full$y1)[gap] < 1.96 * q$prediction$se[at, "y1"][gap]; old <- abs(q$completed$y1 - s$full$y1)[gap] < 1.96 * q$prediction$se[gap, "y1"]
    data.frame(set, rep, right = mean(hit), new = mean(hit[new]), n_new = sum(new), hit_new = sum(hit[new]), wrong = mean(old), err = "") },
    error = function(e) data.frame(set, rep, right = NA, new = NA, n_new = NA, hit_new = NA, wrong = NA, err = conditionMessage(e)))
  saveRDS(r, file.path(out, sprintf("f%d_%04d.rds", set, rep)))
}
