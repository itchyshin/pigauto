# One simulated table, all methods. Usage: Rscript sim_one.R <cell> <rep> <outdir> [methods]
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
args <- commandArgs(TRUE); cell <- as.integer(args[1]); rep <- as.integer(args[2]); out <- args[3]
meth <- if (length(args) > 3) strsplit(args[4], ",")[[1]] else c("default", "gnn", "joint", "jointgnn", "lmer", "proto", "mcmc", "mi")
here <- Sys.getenv("RS_HOME", "."); .libPaths(c(file.path(here, "lib"), .libPaths()))
suppressMessages({library(pigauto); library(ape); library(lme4)}); source(file.path(here, "pmm_proto.R"))
if (any(grepl("gnn", meth))) { options(pigauto.device = "cpu"); torch::torch_set_num_threads(1L) }
grid <- rbind(
  expand.grid(S = c(50, 200), n = c(3, 8), vb = 0, type = "common", lam = c(.3, .8), stringsAsFactors = FALSE),
  expand.grid(S = c(50, 200), n = c(3, 8), vb = c(.05, .2), type = c("tree", "nontree"), lam = c(.3, .8), stringsAsFactors = FALSE))
if (identical(args[1], "grid")) { print(grid); quit() }
g <- grid[cell, ]; set.seed(1e4 * cell + rep)
S <- g$S; n <- g$n; beta <- c(w = .5, xb = -.3); s2 <- .5; rho <- .4
tree <- rphylo(S, 1, 0); tree$edge.length <- tree$edge.length / max(node.depth.edgelength(tree)); tree$tip.label <- sprintf("s%03d", 1:S)
R <- cov2cor(vcv(tree)); cR <- t(chol(R))
vP <- c(g$lam, if (g$type == "tree") g$vb else 0); vS <- c(1 - g$lam, if (g$type == "nontree") g$vb else 0)
mv <- function(v, L) { C <- diag(v); C[1, 2] <- C[2, 1] <- rho * sqrt(prod(v)); e <- eigen(C)
  L %*% matrix(rnorm(2 * S), S) %*% t(e$vectors %*% diag(sqrt(pmax(e$values, 0)))) }
U <- mv(vP, cR) + mv(vS, diag(S))
xb <- drop(cR %*% rnorm(S)) * sqrt(.5) + rnorm(S, 0, sqrt(.5))
sp <- rep(1:S, each = n); w0 <- rnorm(S * n); w0 <- w0 - ave(w0, sp); w0 <- w0 * sqrt(n / (n - 1))
# two probe rows per species, never measured, at its mean covariate -1 and +1
sp <- c(sp, rep(1:S, 2)); w <- c(w0, rep(c(-1, 1), each = S)); probe <- rep(c(FALSE, TRUE), c(S * n, 2 * S))
y0 <- beta["w"] * w + beta["xb"] * xb[sp] + U[sp, 1] + U[sp, 2] * w + rnorm(length(w), 0, sqrt(s2))
gone <- sample(S, round(.2 * S)); hid <- !probe & (sp %in% gone | runif(length(sp)) < .25)
for (i in setdiff(1:S, gone)) { r <- which(sp == i & !probe); if (all(hid[r])) hid[r[1]] <- FALSE }
y <- ifelse(hid | probe, NA, y0); d <- data.frame(y, w, xb = xb[sp], x = xb[sp] + w, sp = factor(sp, 1:S), species = tree$tip.label[sp])
X <- cbind(1, d$w, d$xb); new <- hid & sp %in% gone; old <- hid & !(sp %in% gone); far <- abs(w) > 1.25
tslope <- beta["w"] + U[, 2]
res <- list()
score <- function(m, fill, lo = NULL, hi = NULL, b = NA, se = NA, ci = NULL, vb = NA, vci = NULL, t0) {
  sl <- (fill[probe][S + 1:S] - fill[probe][1:S]) / 2; ms <- !(1:S %in% gone)
  rm <- function(k) sqrt(mean((fill[k] - y0[k])^2)); cv <- function(k) if (is.null(lo)) NA else mean(y0[k] >= lo[k] & y0[k] <= hi[k])
  if (is.null(ci)) ci <- b + c(-1.96, 1.96) * se
  data.frame(cell, rep, g, method = m, rmse_old = rm(old), rmse_new = rm(new), rmse_far = rm(old & far),
    cov_old = cv(old), cov_new = cv(new), cov_far = cv(old & far), width_old = if (is.null(lo)) NA else mean((hi - lo)[old]),
    fslope = mean(sl), fslope_sd = sd(sl), fslope_cor = if (sd(sl) > 1e-8 && g$vb > 0) cor(sl, tslope) else NA,
    fslope_rmse_old = sqrt(mean((sl - tslope)[ms]^2)), fslope_rmse_new = sqrt(mean((sl - tslope)[!ms]^2)),
    b = b, b_se = se, b_cov = ci[1] <= beta["w"] & beta["w"] <= ci[2], vb_hat = vb,
    vb_cov = if (is.null(vci)) NA else vci[1] <= g$vb & g$vb <= vci[2], secs = proc.time()[[3]] - t0, row.names = NULL)
}
try_m <- function(m, e) if (m %in% meth) { r <- tryCatch(suppressWarnings(suppressMessages(e())), error = function(err) { cat("FAIL", m, cell, rep, conditionMessage(err), "\n"); NULL }); if (!is.null(r)) res[[length(res) + 1]] <<- r }
pig <- function(name, gnn, joint) function() {
  t0 <- proc.time()[[3]]; options(pigauto.mar_shift = joint)
  f <- impute(d["species"] |> cbind(y = d$y), tree, species_col = "species", covariates = d["x"], log_transform = FALSE,
              gnn = gnn, seed = rep, verbose = FALSE)
  fill <- completed_data(f)$y; o <- f$data$input_row_order; pr <- f$prediction
  back <- function(v) { z <- rep(NA_real_, nrow(d)); z[o] <- v; z }
  se <- back(pr$se[, "y"]); lo <- hi <- NULL; b <- bse <- NA
  if (joint && !gnn && any(is.finite(se))) { lo <- fill - 1.96 * se; hi <- fill + 1.96 * se }
  else if (!is.null(pr$conformal_lower)) { lo <- back(pr$conformal_lower[, "y"]); hi <- back(pr$conformal_upper[, "y"]) }
  if (joint) { q <- pigauto:::.latent_rows(d$y, sp, S, dev = cbind(d$x - ave(d$x, sp)))    # the estimator the joint model uses
    b <- q$slope[1]; k <- which(!is.na(d$y)); z <- (d$x - ave(d$x, sp))[k]; z <- z - ave(z, sp[k]); bse <- sqrt(q$within / sum(z^2)) }
  r <- score(name, fill, lo, hi, b, bse, t0 = t0); r$gate <- if (gnn) as.numeric(f$fit$r_cal_gnn)[1] else NA; r
}
try_m("default", pig("default", FALSE, FALSE)); try_m("gnn", pig("gnn", TRUE, FALSE))
try_m("joint", pig("joint", FALSE, TRUE)); try_m("jointgnn", pig("jointgnn", TRUE, TRUE))
k <- !is.na(d$y); I0 <- list(P = c(P = FALSE, S = TRUE))
fits <- list()
pf <- function(name, slope, level) function() {
  t0 <- proc.time()[[3]]; m <- proto_fit(d$y, X, d$w, sp, R, slope, level); fits[[name]] <<- m; p <- proto_pred(m, X, d$w, sp)
  s <- 1.96 * sqrt(p$var); r <- score(name, p$mu, p$mu - s, p$mu + s, m$beta[2], sqrt(m$Vb[2, 2]), vb = m$GP[2, 2] + m$GS[2, 2], t0 = t0)
  r$vbP <- m$GP[2, 2]; r$vbS <- m$GS[2, 2]; r$gate <- NA; r
}
# ordinary mixed model with random slopes: lme4 for the estimate; the same model by the prototype gives the row variances
try_m("lmer", function() { t0 <- proc.time()[[3]]; f <- lmer(y ~ w + xb + (1 + w | sp), d); v <- VarCorr(f)$sp[2, 2]
  r <- pf("lmer", c(P = FALSE, S = TRUE), c(P = FALSE, S = TRUE))(); r$b <- fixef(f)[["w"]]; r$b_se <- sqrt(vcov(f)[2, 2]); r$b_cov <- abs(r$b - beta["w"]) <= 1.96 * r$b_se
  r$vb_hat <- v; r$vbS <- v; r$secs <- proc.time()[[3]] - t0; r })
try_m("proto", pf("proto", c(P = TRUE, S = TRUE), c(P = TRUE, S = TRUE)))
if ("mi" %in% meth) try_m("proto_int", { meth <- c(meth, "proto_int"); pf("proto_int", c(P = FALSE, S = FALSE), c(P = TRUE, S = TRUE)) })
try_m("mcmc", function() { t0 <- proc.time()[[3]]; suppressMessages(library(MCMCglmm)); d$animal <- d$species; d$spn <- d$species
  px <- function(k) list(V = diag(k), nu = k, alpha.mu = rep(0, k), alpha.V = diag(k) * 1)
  a <- MCMCglmm(y ~ w + xb, random = ~ us(1 + w):animal + us(1 + w):spn, data = d, ginverse = list(animal = inverseA(tree, scale = TRUE)$Ainv),
    prior = list(G = list(G1 = px(2), G2 = px(2)), R = list(V = 1, nu = .002)), nitt = 13000, burnin = 3000, thin = 10, pr = TRUE, verbose = FALSE)
  sol <- as.matrix(a$Sol); nm <- tree$tip.label; A <- function(t, s) sol[, sprintf("%s.%s.%s", t, s, nm)]
  sd2 <- sqrt(as.matrix(a$VCV)[, "units"]); lev <- A("(Intercept)", "animal") + A("(Intercept)", "spn"); slo <- A("w", "animal") + A("w", "spn")
  mu <- sol[, 1:3] %*% t(X) + lev[, sp] + slo[, sp] * rep(d$w, each = nrow(sol)); pp <- mu + rnorm(length(mu)) * sd2
  qq <- apply(pp, 2, quantile, c(.025, .975)); V <- as.matrix(a$VCV); vP <- V[, "w:w.animal"]; vS <- V[, "w:w.spn"]; q95 <- function(v) quantile(v, c(.025, .975))
  r <- score("mcmc", colMeans(mu), qq[1, ], qq[2, ], mean(sol[, "w"]), sd(sol[, "w"]), q95(sol[, "w"]), median(vP + vS), q95(vP + vS), t0)
  r$vbP <- median(vP); r$vbS <- median(vS); r$gate <- NA; r })
try_m("bace", function() { t0 <- proc.time()[[3]]; suppressMessages(library(BACE)); dd <- d[c("y", "w", "xb", "species")]; names(dd)[4] <- "Species"
  f <- bace("y ~ w + xb", "~ 1 | Species", phylo = tree, data = dd, species = TRUE, runs = 3, n_final = 20, nitt = 6000, burnin = 1000, thin = 5, skip_conv = TRUE, verbose = FALSE, plot = FALSE, seed = rep)
  L <- f$final_results$all_datasets; Y <- sapply(L, function(z) z$y); qq <- apply(Y, 1, function(v) mean(v) + c(-1, 1) * qt(.975, 19) * sd(v) * sqrt(1 + 1 / 20))
  r <- score("bace", rowMeans(Y), qq[1, ], qq[2, ], t0 = t0); r$gate <- NA; r })
# filled tables: impute with one common slope, or with random slopes, analyse with random slopes, pool (Rubin)
mi_one <- function(from, name) function() { t0 <- proc.time()[[3]]; m <- fits[[from]]; M <- 20; u <- !probe
  D <- proto_draw(m, X[hid, ], d$w[hid], sp[hid], M); e <- apply(D, 2, function(v) { z <- d[u, ]; z$y[hid[u]] <- v
    f <- lmer(y ~ w + xb + (1 + w | sp), z); c(fixef(f)[["w"]], vcov(f)[2, 2], VarCorr(f)$sp[2, 2]) })
  b <- mean(e[1, ]); Bv <- var(e[1, ]); Tv <- mean(e[2, ]) + (1 + 1 / M) * Bv; df <- (M - 1) * (1 + mean(e[2, ]) / ((1 + 1 / M) * Bv))^2
  r <- score(name, rep(NA_real_, nrow(d)), b = b, se = sqrt(Tv), ci = b + c(-1, 1) * qt(.975, df) * sqrt(Tv), vb = mean(e[3, ]), t0 = t0); r$gate <- NA; r }
if ("mi" %in% meth) { meth <- c(meth, "mi_slopes", "mi_common"); try_m("mi_slopes", mi_one("proto", "mi_slopes")); try_m("mi_common", mi_one("proto_int", "mi_common")) }
res <- lapply(res, function(r) { for (v in c("vbP", "vbS", "gate")) if (is.null(r[[v]])) r[[v]] <- NA; r[order(names(r))] })
dir.create(out, FALSE, TRUE); saveRDS(do.call(rbind, res), file.path(out, sprintf("c%02d_r%03d%s.rds", cell, rep, if (length(args) > 4) args[5] else "")))
