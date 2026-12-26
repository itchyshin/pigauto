# The 12 tables behind the numbers in the article repeated-measurements.Rmd (section on species slopes).
# Mean error: one common slope 0.636, species slopes 0.559; lme4 0.635 and 0.554.
.libPaths(c(normalizePath("newlib"), normalizePath("lib"), .libPaths())); suppressMessages({library(pigauto); library(lme4)}); data(tree300)
r <- t(sapply(1:12, function(s) { set.seed(s)
tree80 <- ape::keep.tip(tree300, tree300$tip.label[1:80]); bird <- rep(tree80$tip.label, each = 6); year <- round(runif(length(bird), 1990, 2020)); within <- (year - ave(year, bird)) / 10
b <- setNames(rnorm(80, 0.5, 0.45), tree80$tip.label); tw <- 50 + rnorm(80)[match(bird, tree80$tip.label)] + b[bird] * within + rnorm(length(bird), 0, 0.4)
w <- data.frame(species = bird, wing = tw); gone <- sample(length(bird), length(bird) / 4); w$wing[gone] <- NA; years <- data.frame(species = bird, decade = year / 10)
q <- function(...) suppressWarnings(suppressMessages(impute(w, tree80, species_col = "species", covariates = years, log_transform = FALSE, seed = 1, verbose = FALSE, ...)))
A <- q(); B <- q(species_slopes = "decade"); e <- function(p) sqrt(mean((p[gone] - tw[gone])^2)); dd <- data.frame(wing = w$wing, within, bird)
m1 <- suppressMessages(lmer(wing ~ within + (1 | bird), dd)); m2 <- suppressMessages(lmer(wing ~ within + (within | bird), dd))
c(one = e(completed_data(A)$wing), own = e(completed_data(B)$wing), lme_one = e(predict(m1, dd, allow.new.levels = TRUE)), lme_own = e(predict(m2, dd, allow.new.levels = TRUE)), none_left = sum(tapply(!is.na(w$wing), bird, sum) == 0)) })); print(round(r, 3)); print(round(colMeans(r), 3))
