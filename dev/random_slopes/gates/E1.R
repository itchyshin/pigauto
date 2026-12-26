# A table shaped like Ed's (#315): about 12,500 records of 700 species, unequal rows, raw year, sex, latitude, source;
# wing missing in a third of the rows, mass measured in most of those. From multi_impute() to pool_mi().
library(pigauto, lib.loc = commandArgs(TRUE)[1]); set.seed(315); S <- 700
tree <- ape::rphylo(S, 1, 0); tree$tip.label <- paste0("sp", 1:S); R <- t(chol(stats::cov2cor(ape::vcv(tree)) + diag(1e-10, S)))
ni <- pmin(1 + rgeom(S, 1 / 18), 200); sp <- rep(1:S, ni); n <- length(sp); y0 <- runif(S, 1960, 1995); year <- round(pmin(y0[sp] + rexp(n, 1 / 12), 2020)); dec <- year / 10
sex <- sample(c("F", "M"), n, TRUE); lat <- rnorm(S, 45, 10)[sp] + rnorm(n, 0, 3); src <- sample(paste0("museum", 1:25), n, TRUE, prob = rexp(25)); g <- rnorm(25, 0, .02)[match(src, paste0("museum", 1:25))]
b <- -.010 + .010 * drop(R %*% rnorm(S)) + .010 * rnorm(S); lev <- 4.5 + .4 * drop(R %*% rnorm(S)) + .1 * rnorm(S); xc <- dec - mean(dec); e <- rnorm(n)
wing <- lev[sp] + b[sp] * xc + .02 * (sex == "M") + .0005 * (lat - 45) + g + .04 * e; mass <- 2 + 2.6 * (lev[sp] - 4.5) + .5 * b[sp] * xc + .1 * (.6 * e + .8 * rnorm(n))
d <- data.frame(species = tree$tip.label[sp], wing = exp(wing), mass = exp(mass)); full <- d; d$wing[runif(n) < .33] <- NA; d$mass[runif(n) < .12] <- NA
cov <- data.frame(species = d$species, decade = dec, sex, lat, src); t0 <- proc.time()[[3]]
mi <- multi_impute(d, tree, m = 20, species_col = "species", covariates = cov, species_slopes = "decade", slope_x = "raw", row_group = "src", seed = 1)
cat(sprintf("%d rows, %d species, %.0f s\n", n, S, proc.time()[[3]] - t0)); print(mi)
one <- function(d) lme4::lmer(log(wing) ~ decade + sex + lat + (1 + I(decade - 199) | species) + (1 | src), cbind(d["wing"], cov), control = lme4::lmerControl(calc.derivs = FALSE))
p <- pool_mi(with_imputations(mi, one)); print(p); s <- function(f) summary(f)$coefficients["decade", 1:2]; cat("full", s(one(full)), "\nmeasured", s(one(d)), "\ntrue root slope -0.010, mean of the species", mean(b), "\n")
gap <- is.na(d$wing); er <- log(mi$pooled_point$wing[gap]) - log(full$wing[gap]); cat("error of filled log wing", sqrt(mean(er^2)), "\n"); ok <- all(is.finite(p$estimate)) && !anyNA(mi$datasets[[1]]) && abs(p$estimate[p$term == "decade"] - s(one(full))[1]) < 3 * s(one(full))[2]
cat(if (ok) "E1 PASS\n" else "E1 FAIL\n"); if (!ok) quit(status = 1)
