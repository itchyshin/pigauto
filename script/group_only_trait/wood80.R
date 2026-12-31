# A trait that exists only in one group (wood density in woody plants). 60 tables, 400 species, three ways to code it.
suppressMessages({library(pigauto); library(ape); library(parallel)})
one <- function(i) tryCatch({ set.seed(i); n <- 400; tr <- rcoal(n); R <- .8 * vcv(tr, corr = TRUE); diag(R) <- 1; L <- t(chol(R))
  Z <- L %*% matrix(rnorm(3 * n), n) %*% chol(matrix(c(1, .5, .5, .5, 1, .5, .5, .5, 1), 3)); herb <- Z[, 1] < quantile(Z[, 1], .8)
  dens <- exp(-.6 + .25 * Z[, 2]); height <- exp(1 + .8 * Z[, 3]); full <- data.frame(herbaceous = herb, wood_density = ifelse(herb, 0, dens), height, row.names = tr$tip.label)
  g <- full; h <- sample(n, .4 * n); k <- sample(n, .2 * n); g$wood_density[h] <- NA; g$herbaceous[k] <- NA; g$wood_density[k] <- NA   # habit unknown: density unknown too
  woody <- !herb; gap <- is.na(g$wood_density) & woody; ty <- c(herbaceous = "binary", wood_density = "continuous", height = "continuous")
  im <- function(d, t = ty) suppressWarnings(suppressMessages(impute(d, tr, trait_types = t, seed = i, verbose = FALSE)))
  z <- im(g); nd <- g; nd$wood_density[which(g$herbaceous)] <- NA; m <- im(nd); s <- im(nd[which(!g$herbaceous), c("wood_density", "height")], ty[-1])
  score <- function(r, w, way) { x <- rownames(full)[w & rownames(full) %in% rownames(completed_data(r))]; f <- completed_data(r)[x, "wood_density"]; tv <- full[x, "wood_density"]; lo <- r$prediction$interval_lower[x, "wood_density"]; up <- r$prediction$interval_upper[x, "wood_density"]
    data.frame(way, n = length(x), rmse_log = sqrt(mean((log(pmax(f, .01)) - log(tv))^2)), cor = cor(f, tv), cover = mean(tv >= lo & tv <= up), below0 = mean(lo < 0)) }
  known <- gap & !is.na(g$herbaceous); a <- is.na(g$herbaceous)
  slope <- function(D) coef(lm(log(wood_density) ~ log(height), D[!D$herbaceous & D$wood_density > 0, ]))[[2]]
  mi <- suppressWarnings(suppressMessages(multi_impute(nd, tr, trait_types = ty, m = 10L, seed = i, verbose = FALSE)))
  mz <- suppressWarnings(suppressMessages(multi_impute(g, tr, trait_types = ty, m = 10L, seed = i, verbose = FALSE)))
  rbind(cbind(rbind(score(z, known, "zeros kept"), score(m, known, "NA in herbs, all species"), score(s, known, "woody species only")), group = "habit known"),
        cbind(rbind(score(z, gap & a, "zeros kept"), score(m, gap & a, "NA in herbs, all species")), group = "habit unknown")) -> o
  o$habit_right <- c(mean(completed_data(z)$herbaceous[a] == herb[a]), mean(completed_data(m)$herbaceous[a] == herb[a]), NA, NA, NA); o$slope <- c(mean(sapply(mz$datasets, slope)), mean(sapply(mi$datasets, slope)), NA, slope(full), NA); o }, error = function(e) { message(i, " ", conditionMessage(e)); NULL })
r <- do.call(rbind, Filter(is.data.frame, mclapply(1:60, one, mc.cores = 12, mc.preschedule = FALSE))); cat("rows", nrow(r), "\n")
print(aggregate(cbind(n, rmse_log, cor, cover, below0) ~ way + group, r, mean), digits = 3)
u <- r[r$group == "habit known", ]; print(aggregate(cbind(habit_right, slope) ~ way, u, mean), digits = 3); cat("slope with full data:", mean(r$slope[r$group == "habit unknown" & r$way == "zeros kept"]), "\n")
