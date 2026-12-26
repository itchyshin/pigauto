# Why do the chains not move on the Ed-shaped table? Rscript ed_chains.R <lib> ; prints acceptance and movement of each chain
library(pigauto, lib.loc = commandArgs(TRUE)[1]); l <- readLines("pkg/dev/random_slopes/gates/E1.R"); i <- grep("^mi <- multi_impute", l)
eval(parse(text = sub("^library.*?; set.seed", "set.seed", l[seq_len(i - 1L)], perl = TRUE)))
ns <- asNamespace("pigauto"); f <- function(n) get(n, ns)
ask <- f(".rt_ask")("decade", "raw", "src", cov, seed = 1); pd <- f("preprocess_traits")(d, tree, species_col = "species", covariates = f(".rt_covariates")(cov, ask)); pd <- f(".rt_mark")(pd, ask)
rd <- f(".rt_data")(pd, tree); t0 <- proc.time()[[3]]; ft <- f(".rm_fit")(rd); cat("n", nrow(rd$Y), "fit s", proc.time()[[3]] - t0, "\n"); print(round(ft$par, 3)); print(ft$pr$scale)
t0 <- proc.time()[[3]]; x <- f(".rm_pass")(rd, ft$pr$mats(ft$par), 1L); cat("one pass s", proc.time()[[3]] - t0, "\n")
set.seed(1); t0 <- proc.time()[[3]]; ch <- f(".rm_chains")(rd, ft, max_rounds = 2L); cat("chains s", proc.time()[[3]] - t0, "accept", ch$accept, "rhat", ch$rhat, ch$rest$rhat, "\n")
for (p in ch$par) { cat("moved", mean(rowSums(abs(diff(p[, seq_along(ft$par)]))) > 0), "\n"); print(round(apply(p, 2, sd), 4)); print(round(colMeans(p), 3)) }
