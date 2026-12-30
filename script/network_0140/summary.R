# Averages over the simulated tables, for the website. Run in this folder: Rscript summary.R > summary.txt
# rmse0, rmse1: error without and with the network. lower: average drop of the error in % (with its Monte Carlo SE),
# worse: % of tables where the error rose by more than 1%, weight: % of tables where the network got a weight above 0.
R <- do.call(rbind, lapply(c("curves", "covariate", "rows", "average", "large", "huge"), function(p) readRDS(paste0(p, ".rds"))))
key <- c("part", "kind", "n", "shape", "gaps", "i")
off <- R[R$net == 0, ]; names(off)[names(off) %in% c("rmse", "shift", "cover", "width", "gate", "sec")] <-
  c("rmse0", "shift0", "cover0", "width0", "gate0", "sec0")
d <- merge(R[R$net > 0, ], off[c(key, "rmse0", "shift0", "cover0", "width0", "sec0")], by = key)
pc <- 100 * (1 - d$rmse / d$rmse0)
s <- do.call(rbind, by(cbind(d, pc), d[c("net", "gaps", "shape", "n", "part")], function(g) data.frame(
  part = g$part[1], n = g$n[1], shape = g$shape[1], gaps = g$gaps[1], nets = g$net[1], tables = nrow(g),
  rmse0 = mean(g$rmse0), rmse1 = mean(g$rmse), lower = 100 * (1 - mean(g$rmse) / mean(g$rmse0)),
  se = 100 * sd(g$rmse - g$rmse0 * mean(g$rmse) / mean(g$rmse0)) / sqrt(nrow(g)) / mean(g$rmse0),
  worse = 100 * mean(g$pc < -1), worst = min(g$pc), weight = 100 * mean(g$gate > 0),
  shift0 = mean(g$shift0), shift1 = mean(g$shift), cover0 = 100 * mean(g$cover0, na.rm = TRUE),
  cover1 = 100 * mean(g$cover, na.rm = TRUE), noint = sum(is.na(g$cover)), sec0 = median(g$sec0), sec1 = median(g$sec))))
options(width = 220); num <- vapply(s, is.double, NA); s[num] <- lapply(s[num], round, 2); print(s, row.names = FALSE)
