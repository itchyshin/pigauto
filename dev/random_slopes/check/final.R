# Rscript final.R <setting> <from> <to>: tables of one setting (gates C1, C3, C4, C5)
.libPaths(c(path.expand("~/hsq_work/pigauto-slopes/lib"), .libPaths())); library(pigauto, lib.loc = path.expand("~/hsq_work/pigauto-slopes/newlib"))
here <- path.expand("~/hsq_work/pigauto-slopes"); source(file.path(here, "pkg/dev/random_slopes/check/sim_table.R"))
A <- as.integer(commandArgs(TRUE)); set <- A[1]; out <- file.path(here, "final"); dir.create(out, FALSE)
S <- list(list(), list(vP = .2), list(vS = .2), list(vP = .1, vS = .1), list(vP = .1, vS = .1, raw = TRUE),
          list(vP = .1, vS = .1, K = 2, dep = TRUE), list(vP = .1, vS = .1, G = 12), list(vP = .1, vS = .1, G = 12), list(vP = 0, vS = 0))[[set]]
`%||%` <- function(a, b) if (is.null(a)) b else a
ns <- asNamespace("pigauto"); slopes <- set != 1; group <- set %in% 7:8; tables <- set <= 6
an <- function(y, s, z) { # the analysis: mixed model with the terms of the truth, estimate and SE of the common slope
  tip <- match(s$full$species, s$tree$tip.label); d <- ns$.rm_data(y, cbind(1, s$w, s$xb, s$cov$size), tip, s$tree, if (slopes) z)
  f <- ns$.rm_fit(d); c(b = f$b[2], v = f$Vb[2, 2], sv = if (slopes) f$mats$SP[2, 2] + f$mats$SS[2, 2] else NA) }
for (rep in A[2]:A[3]) {
  file <- file.path(out, sprintf("s%d_%05d.rds", set, rep)); if (file.exists(file)) next
  s <- do.call(sim_table, c(S, seed = 100000 * set + rep)); t0 <- proc.time()[[3]]
  if (set == 8) { far <- s$cov$src == "g1"; s$traits$y1[far] <- s$traits$y1[far] + 3; s$full$y1[far] <- s$full$y1[far] + 3 }
  z <- if (isTRUE(S$raw)) s$cov$year - mean(s$cov$year) else s$w; cov <- s$cov[c("species", "year", "size", if (group) "src")]
  arg <- list(s$traits, s$tree, species_col = "species", covariates = cov, log_transform = FALSE, seed = rep, verbose = FALSE)
  if (slopes) arg <- c(arg, species_slopes = "year", slope_x = if (isTRUE(S$raw)) "raw" else "within"); if (group) arg <- c(arg, row_group = "src")
  gap <- is.na(s$traits$y1); r <- tryCatch({
    o <- list(set = set, rep = rep)
    if (tables) { mi <- suppressMessages(do.call(multi_impute, c(arg, m = 20))); o$sec <- proc.time()[[3]] - t0
      a <- sapply(mi$datasets, function(d) an(d$y1, s, z)); o$pool <- c(b = mean(a["b", ]), se = sqrt(mean(a["v", ]) + 1.05 * var(a["b", ])), sv = mean(a["sv", ]))
      o$full <- an(s$full$y1, s, z); o$meas <- an(s$traits$y1, s, z); rm <- mi$posterior$row_model
      ci <- subset(mi$posterior$cell_interval, trait == "y1"); fill <- mi$pooled_point$y1[gap]
    } else rm <- NULL
    if (rep %% 4 == 0 || !tables) { q <- suppressMessages(do.call(impute, c(arg, missing_frac = 0))); rm <- rm %||% q$row_model; e <- (q$completed$y1 - s$full$y1)[gap]
      se <- q$prediction$se[match(seq_along(gap), q$data$input_row_order), "y1"][gap] # the prediction has its own row order
      new <- !s$full$species[gap] %in% s$full$species[!gap]; hit <- abs(e) < 1.96 * se
      o$cover_fill <- mean(hit); o$cover_new <- mean(hit[new]); o$rmse <- sqrt(mean(e^2)) }
    o$slopes <- rm$slopes; o$groups <- rm$groups; o$sampling <- rm$sampling; o$sec2 <- proc.time()[[3]] - t0; o }, error = function(e) list(set = set, rep = rep, error = conditionMessage(e)))
  saveRDS(r, paste0(file, ".tmp")); file.rename(paste0(file, ".tmp"), file)
}
